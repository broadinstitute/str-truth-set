"""This pipeline genotypes a repeat catalog with `trgt genotype` (https://github.com/PacificBiosciences/trgt), converts
the TRGT VCF to ExpansionHunter-style json, and combines the json into variants/alleles tables. create_trgt_step
builds these steps for other pipelines; main() runs them on one BAM or CRAM.
"""

import hailtop.fs as hfs
import logging
import os
import re

from step_pipeline import pipeline, Backend, Localize

# TRGT v5.0.0 image (the default used by create_trgt_step)
# Docker Hub, not Artifact Registry: str-analysis's build_docker_images.yml workflow pushes only the
# Docker Hub tag and commits the digest to <image>/sha256_dockerhub.txt, so that is the one CI keeps
# current. The Artifact Registry copy is only written by a local `make push` and had drifted months
# behind. Update this from docker_with_trgt/sha256_dockerhub.txt in the str-analysis repo.
DOCKER_IMAGE = "weisburd/str-analysis-with-trgt@sha256:fadc6fb6cedbf6e64036a4807786ec323834eed3d2f8ad0450b21729f628cdd2"
# TRGT v6.0.0-rc2 image (built from docker/trgt_v6 on top of DOCKER_IMAGE). Update this from
# docker/trgt_v6/sha256_artifact_registry.txt, which `make build` writes.
TRGT_V6_DOCKER_IMAGE = "us-central1-docker.pkg.dev/cmg-analysis/docker-repo/str-analysis-with-trgt-v6@sha256:e6013434949cadad4ccffe62f74b15653a1cc532f6163c51a4445b4f30ca8a3c"

REFERENCE_FASTA_PATH = "gs://str-truth-set/hg38/ref/hg38.fa"
REFERENCE_FASTA_FAI_PATH = "gs://str-truth-set/hg38/ref/hg38.fa.fai"

CHM1_CHM13_CRAM_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram"
CHM1_CHM13_CRAI_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram.crai"

TRGT_CATALOG_BED_POSITIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/trgt/positive_loci.TRGT_repeat_catalog.bed"
TRGT_CATALOG_BED_NEGATIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/trgt/negative_loci.TRGT_repeat_catalog.bed"

OUTPUT_BASE_DIR = "gs://str-truth-set/hg38/tool_results/trgt"


def main():
    bp = pipeline(backend=Backend.HAIL_BATCH_SERVICE, config_file_path="~/.step_pipeline")

    parser = bp.get_config_arg_parser()
    parser_group = parser.add_mutually_exclusive_group(required=True)
    parser_group.add_argument("--positive-loci", action="store_true", help="Genotype truth set loci")
    parser_group.add_argument("--negative-loci", action="store_true", help="Genotype negative (hom-ref) loci")
    parser_group.add_argument("--trgt-catalog-bed", help="Path of TRGT catalog bed file(s) to process")

    parser.add_argument("--reference-fasta", default=REFERENCE_FASTA_PATH)
    parser.add_argument("--reference-fasta-fai", default=REFERENCE_FASTA_FAI_PATH)
    parser.add_argument("--input-bam", default=CHM1_CHM13_CRAM_PATH)
    parser.add_argument("--input-bai", default=CHM1_CHM13_CRAI_PATH)
    parser.add_argument("--output-dir", default=OUTPUT_BASE_DIR)
    parser.add_argument("--cpu", type=int, default=16)
    parser.add_argument("-n", type=int, help="Only process the first n inputs. Useful for testing.")
    parser.add_argument("--genotyping-timeout-seconds", type=int, required=True,
                        help="Time limit of each TRGT genotyping job; set it to about 3x the expected runtime.")
    parser.add_argument("--combine-timeout-seconds", type=int, default=25 * 60,
                        help="Time limit of the step that combines the json. The default is about 3x the slowest "
                             "combine job measured (8.2 minutes, on a 578k-locus catalog).")
    args = bp.parse_known_args()

    if args.positive_loci:
        positive_or_negative_loci = "positive_loci"
        trgt_catalog_bed_paths = [x.path for x in hfs.ls(TRGT_CATALOG_BED_POSITIVE_LOCI)]
        if len(trgt_catalog_bed_paths) == 0:
            raise ValueError(f"No files found matching {TRGT_CATALOG_BED_POSITIVE_LOCI}")
    elif args.negative_loci:
        positive_or_negative_loci = "negative_loci"
        trgt_catalog_bed_paths = [x.path for x in hfs.ls(TRGT_CATALOG_BED_NEGATIVE_LOCI)]
        if len(trgt_catalog_bed_paths) == 0:
            raise ValueError(f"No files found matching {TRGT_CATALOG_BED_NEGATIVE_LOCI}")
    elif args.trgt_catalog_bed:
        positive_or_negative_loci = os.path.basename(args.trgt_catalog_bed).replace(".bed", "").replace(".gz", "")
        trgt_catalog_bed_paths = [x.path for x in hfs.ls(args.trgt_catalog_bed)]

    if args.n:
        trgt_catalog_bed_paths = trgt_catalog_bed_paths[:args.n]

    bam_path_ending = "/".join(args.input_bam.split("/")[-2:])
    bp.set_name(f"STR Truth Set: TRGT: {positive_or_negative_loci}: {bam_path_ending}")
    output_dir = os.path.join(args.output_dir, positive_or_negative_loci)
    if not args.force:
        vcf_paths = bp.precache_file_paths(os.path.join(output_dir, f"**/*.vcf.gz"))
        logging.info(f"Precached {len(vcf_paths)} vcf files")
        bam_paths = bp.precache_file_paths(os.path.join(output_dir, f"**/*.bam"))
        logging.info(f"Precached {len(bam_paths)} bam files")

    for trgt_catalog_bed_path in trgt_catalog_bed_paths:
        output_prefix = re.sub(".bed(.gz)?$", "", os.path.basename(trgt_catalog_bed_path))
        create_trgt_step(
            bp,
            reference_fasta=args.reference_fasta,
            input_bam=args.input_bam,
            input_bai=args.input_bai,
            trgt_catalog_bed_paths=[trgt_catalog_bed_path],
            output_dir=output_dir,
            output_prefix=output_prefix,
            reference_fasta_fai=args.reference_fasta_fai,
            cpu=args.cpu,
            genotyping_timeout_seconds=args.genotyping_timeout_seconds).timeout(args.combine_timeout_seconds)
    bp.run()


def create_trgt_step(bp, *, reference_fasta, input_bam, input_bai, trgt_catalog_bed_paths, output_dir, output_prefix,
                     reference_fasta_fai=None, male_or_female="female", parse_reference_region_from_locus_id=False, cpu=16,
                     docker_image=DOCKER_IMAGE, catalog_step=None, genotyping_timeout_seconds=None):
    # catalog_step: optional upstream Step that produces the input catalog; the genotyping step(s) depend on it so they never run before the catalog exists.
    # genotyping_timeout_seconds: time limit of the genotyping job. step_pipeline refuses to submit a Hail Batch pipeline
    # with a step that has no timeout, so Hail Batch callers must pass it, and must also call .timeout(..) on the
    # returned combine step.
    if len(trgt_catalog_bed_paths) > 1:
        raise ValueError("Only one TRGT catalog bed file is currently supported")
    if len(trgt_catalog_bed_paths) == 0:
        raise ValueError("No TRGT catalog bed file provided")
    trgt_catalog_bed_path = trgt_catalog_bed_paths[0]

    s1 = bp.new_step(f"Run TRGT on {os.path.basename(input_bam)}  {os.path.basename(trgt_catalog_bed_path)}",
                     arg_suffix=f"run-trgt-step",
                     step_number=1,
                     image=docker_image,
                     cpu=cpu,
                     storage="200Gi",
                     timeout=genotyping_timeout_seconds,
                     output_dir=output_dir)
    if catalog_step is not None:
        s1.depends_on(catalog_step)
    s1.command("set -ex")
    local_fasta = s1.input(reference_fasta, localize_by=Localize.COPY)
    if reference_fasta_fai:
        s1.input(reference_fasta_fai, localize_by=Localize.COPY)
    else:
        s1.input(f"{reference_fasta}.fai", localize_by=Localize.COPY)
    local_bam = s1.input(input_bam, localize_by=Localize.COPY)
    if input_bai:
        s1.input(input_bai, localize_by=Localize.COPY)
    local_trgt_catalog_bed = s1.input(trgt_catalog_bed_path)
    s1.command("df -kh")
    karyotype = "XX" if male_or_female == "female" else "XY"
    s1.command(f"echo Genotyping $(cat {local_trgt_catalog_bed} | wc -l) loci in {local_bam.filename}  karyotype={karyotype}")
    s1.command(f"""/usr/bin/time --verbose trgt genotype \
                                     --genome {local_fasta} \
                                     --reads {local_bam} \
                                     --karyotype {karyotype} \
                                     --repeats {local_trgt_catalog_bed} \
                                     --output-prefix {output_prefix} \
                                     --threads {cpu}                       
    """)
    s1.command("ls -lhrt")

    parse_reference_region_from_locus_id_arg = "--parse-reference-region-from-locus-id" if parse_reference_region_from_locus_id else ""
    s1.command(f"python3 -m str_analysis.convert_trgt_vcf_to_expansion_hunter_json "
               f"--parse-genotype-from-AL-field "
               f"{parse_reference_region_from_locus_id_arg} {output_prefix}.vcf.gz")
    
    s1.output(f"{output_prefix}.vcf.gz")
    s1.output(f"{output_prefix}.spanning.bam")
    s1.output(f"{output_prefix}.json")

    
    # step2: combine json file
    s2 = bp.new_step(name=f"Combine TRGT outputs for {os.path.basename(input_bam)}",
                     step_number=2,
                     arg_suffix=f"combine-trgt-step",
                     image=docker_image,
                     cpu=2,
                     memory="highmem",
                     storage="20Gi",
                     output_dir=output_dir)
    
    s2.depends_on(s1)

    s2.command("mkdir /io/run_dir; cd /io/run_dir")
    local_path = s2.input(os.path.join(output_dir, f"{output_prefix}.json"), localize_by=Localize.COPY)
    s2.command(f"ln -s {local_path}")

    s2.command("set -x")
    s2.command(f"python3 -m str_analysis.combine_str_json_to_tsv --include-extra-trgt-fields "
               f"--output-prefix {output_prefix}")

    # combine_str_json_to_tsv names its outputs after the number of input json files, which is 1 here
    s2.command(f"mv {output_prefix}.1_json_files.bed {output_prefix}.bed")
    s2.command(f"mv {output_prefix}.1_json_files.variants.tsv.gz {output_prefix}.variants.tsv.gz")
    s2.command(f"mv {output_prefix}.1_json_files.alleles.tsv.gz {output_prefix}.alleles.tsv.gz")

    s2.command(f"bgzip {output_prefix}.bed")
    s2.command(f"tabix {output_prefix}.bed.gz")
    s2.command("ls -lhrt")
    s2.output(f"{output_prefix}.variants.tsv.gz")
    s2.output(f"{output_prefix}.alleles.tsv.gz")
    s2.output(f"{output_prefix}.bed.gz")
    s2.output(f"{output_prefix}.bed.gz.tbi")

    return s2

if __name__ == "__main__":
    main()


