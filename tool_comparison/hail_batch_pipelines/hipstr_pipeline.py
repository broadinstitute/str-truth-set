import hailtop.fs as hfs
import logging
import os
import re

from step_pipeline import pipeline, Backend, Localize, Delocalize

# Docker Hub, not Artifact Registry: str-analysis's build_docker_images.yml workflow pushes only the
# Docker Hub tag and commits the digest to <image>/sha256_dockerhub.txt, so that is the one CI keeps
# current. The Artifact Registry copy is only written by a local `make push` and had drifted months
# behind. Update this from docker_with_hipstr/sha256_dockerhub.txt in the str-analysis repo.
DOCKER_IMAGE = "weisburd/str-analysis-with-hipstr@sha256:d1dcc1f5a254013e1a82395a5a6f9c2f7b4a791f393a31cd651459a2cff802f4"

REFERENCE_FASTA_PATH = "gs://str-truth-set/hg38/ref/hg38.fa"
REFERENCE_FASTA_FAI_PATH = "gs://str-truth-set/hg38/ref/hg38.fa.fai"

CHM1_CHM13_CRAM_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram"
CHM1_CHM13_CRAI_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram.crai"

REGIONS_BED_POSITIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/hipstr/positive_loci.*_of_015.bed"
REGIONS_BED_NEGATIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/hipstr/negative_loci.*_of_015.bed"

OUTPUT_BASE_DIR = "gs://str-truth-set/hg38/tool_results/hipstr"


def main():
    bp = pipeline(backend=Backend.HAIL_BATCH_SERVICE, config_file_path="~/.step_pipeline")

    parser = bp.get_config_arg_parser()
    parser_group = parser.add_mutually_exclusive_group(required=True)
    parser_group.add_argument("--positive-loci", action="store_true", help="Genotype truth set loci")
    parser_group.add_argument("--negative-loci", action="store_true", help="Genotype negative (hom-ref) loci")
    parser_group.add_argument("--regions-bed", help="Path of regions bed file(s) to process")

    parser.add_argument("--reference-fasta", default=REFERENCE_FASTA_PATH)
    parser.add_argument("--reference-fasta-fai", default=REFERENCE_FASTA_FAI_PATH)
    parser.add_argument("--input-bam", default=CHM1_CHM13_CRAM_PATH)
    parser.add_argument("--input-bai", default=CHM1_CHM13_CRAI_PATH)
    parser.add_argument("--output-dir", default=OUTPUT_BASE_DIR)
    parser.add_argument("-n", type=int, help="Only process the first n inputs. Useful for testing.")
    args = bp.parse_known_args()

    if args.positive_loci:
        positive_or_negative_loci = "positive_loci"
        regions_bed_file_paths = [x.path for x in hfs.ls(REGIONS_BED_POSITIVE_LOCI)]
        if len(regions_bed_file_paths) == 0:
            raise ValueError(f"No files found matching {REGIONS_BED_POSITIVE_LOCI}")
    elif args.negative_loci:
        positive_or_negative_loci = "negative_loci"
        regions_bed_file_paths = [x.path for x in hfs.ls(REGIONS_BED_NEGATIVE_LOCI)]
        if len(regions_bed_file_paths) == 0:
            raise ValueError(f"No files found matching {REGIONS_BED_NEGATIVE_LOCI}")
    elif args.regions_bed:
        positive_or_negative_loci = os.path.basename(args.regions_bed).replace(".bed", "").replace(".gz", "")
        regions_bed_file_paths = [x.path for x in hfs.ls(args.regions_bed)]
    else:
        parser.error("Must specify either --positive-loci or --negative-loci")

    if args.n:
        regions_bed_file_paths = regions_bed_file_paths[:args.n]

    bam_path_ending = "/".join(args.input_bam.split("/")[-2:])
    bp.set_name(f"STR Truth Set: HipSTR: {positive_or_negative_loci}: {bam_path_ending}")
    output_dir = os.path.join(args.output_dir, positive_or_negative_loci)
    if not args.force:
        json_paths = bp.precache_file_paths(os.path.join(output_dir, f"**/*.json"))
        logging.info(f"Precached {len(json_paths)} json files")

    create_hipstr_steps(
        bp,
        reference_fasta=args.reference_fasta,
        input_bam=args.input_bam,
        input_bai=args.input_bai,
        regions_bed_file_paths=regions_bed_file_paths,
        output_dir=output_dir,
        output_prefix=f"combined.{positive_or_negative_loci}",
        reference_fasta_fai=args.reference_fasta_fai,
        male_or_female="female")
    bp.run()

def create_hipstr_steps(bp, *, reference_fasta, input_bam, input_bai, regions_bed_file_paths, output_dir, output_prefix, reference_fasta_fai=None,
                        male_or_female="female", catalog_step=None, cpu=1, memory="standard", genotyping_timeout_seconds=None):
    # genotyping_timeout_seconds: time limit of each genotyping job. step_pipeline refuses to submit a Hail Batch
    # pipeline with a step that has no timeout, so Hail Batch callers must pass it, and must also call .timeout(..)
    # on the returned combine step.
    # catalog_step: optional upstream Step that produces the input catalog; the genotyping step(s) depend on it so they never run before the catalog exists.
    # cpu / memory: Hail Batch VM sizing for the genotyping step (defaults cpu=1 / memory="standard" preserve prior
    #         behavior, and are also what the resource benchmark itself passes -- see BENCHMARK_TOOL_CONFIG["HipSTR"]
    #         in run_genotyping_tools.py, whose catalog is filtered to loci small enough that HipSTR stays lightweight).
    step1s = []
    step1_output_paths = []

    hfs_ls_results = hfs.ls(input_bam)
    if len(hfs_ls_results) == 0:
        raise ValueError(f"No files found matching {input_bam}")
    input_bam_file_stats = hfs_ls_results[0]

    for repeat_spec_i, regions_bed_file_path in enumerate(regions_bed_file_paths):
        s1 = bp.new_step(f"Run HipSTR #{repeat_spec_i} on {os.path.basename(input_bam)} ({os.path.basename(regions_bed_file_path)})",
                         arg_suffix=f"run-hipstr-step",
                         step_number=1,
                         image=DOCKER_IMAGE,
                         cpu=cpu,
                         memory=memory,
                         localize_by=Localize.GSUTIL_COPY,
                         timeout=genotyping_timeout_seconds,
                         storage=f"{int(input_bam_file_stats.size/10**9) + 25}Gi",
                         output_dir=output_dir)
        step1s.append(s1)
        if catalog_step is not None:
            s1.depends_on(catalog_step)

        local_fasta = s1.input(reference_fasta)
        if reference_fasta_fai:
            s1.input(reference_fasta_fai)

        local_bam = s1.input(input_bam)
        if input_bai:
            s1.input(input_bai)

        local_regions_bed = s1.input(regions_bed_file_path)
        input_bam_filename_prefix = re.sub("(.bam|.cram)$", "", os.path.basename(local_bam.filename))
        # per-shard prefix for the step1 outputs; kept distinct from the function's output_prefix arg, which names
        # the combined step-2 outputs below (otherwise the loop would clobber it with the last shard's basename).
        shard_prefix = re.sub(".bed(.gz)?$", "", local_regions_bed.filename)
        s1.command(f"echo Genotyping $(cat {local_regions_bed} | wc -l) loci")
        s1.command("set -ex")
        s1.command(f"""/usr/bin/time --verbose HipSTR \
                --bams {local_bam} \
                --bam-samps {input_bam_filename_prefix} \
                --bam-libs {input_bam_filename_prefix} \
                --fasta {local_fasta} \
                --regions {local_regions_bed} \
                --def-stutter-model \
                --min-reads 5 \
                --max-str-len 1000000 \
                --log {shard_prefix}.log \
                --str-vcf {shard_prefix}.vcf.gz \
                --viz-out {shard_prefix}.viz.gz""")

        s1.command("ls -lhrt")

        s1.command(f"python3.9 -m str_analysis.convert_hipstr_vcf_to_expansion_hunter_json {shard_prefix}.vcf.gz")
        s1.command(f"gzip {shard_prefix}.log")

        s1.output(f"{shard_prefix}.vcf.gz", output_dir=os.path.join(output_dir, f"vcf"))
        s1.output(f"{shard_prefix}.log.gz", output_dir=os.path.join(output_dir, f"log"))
        s1.output(f"{shard_prefix}.viz.gz", output_dir=os.path.join(output_dir, f"viz"))
        s1.output(f"{shard_prefix}.json", output_dir=os.path.join(output_dir, f"json"))

        step1_output_paths.append(os.path.join(output_dir, f"json", f"{shard_prefix}.json"))

    # step2: combine json files
    s2 = bp.new_step(name=f"Combine HipSTR outputs for {os.path.basename(input_bam)}",
                     step_number=2,
                     arg_suffix=f"combine-hipstr-step",
                     image=DOCKER_IMAGE,
                     cpu=2,
                     memory="highmem",
                     storage="20Gi",
                     output_dir=output_dir)
    for step1 in step1s:
        s2.depends_on(step1)

    s2.command("mkdir /io/run_dir; cd /io/run_dir")
    for json_path in step1_output_paths:
        local_path = s2.input(json_path, localize_by=Localize.GSUTIL_COPY)
        s2.command(f"ln -s {local_path}")

    s2.command("set -x")
    s2.command(f"python3.9 -m str_analysis.combine_str_json_to_tsv --include-extra-hipstr-fields "
               f"--output-prefix {output_prefix}")

    s2.command(f"bgzip {output_prefix}.{len(step1_output_paths)}_json_files.bed")
    s2.command(f"tabix {output_prefix}.{len(step1_output_paths)}_json_files.bed.gz")
    s2.command("ls -lhrt")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.variants.tsv.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.alleles.tsv.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.bed.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.bed.gz.tbi")

    return s2

if __name__ == "__main__":
    main()


