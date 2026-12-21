import hailtop.fs as hfs
import logging
import os
import re

from step_pipeline import pipeline, Backend, Localize, Delocalize

# Docker Hub, not Artifact Registry: str-analysis's build_docker_images.yml workflow pushes only the
# Docker Hub tag and commits the digest to <image>/sha256_dockerhub.txt, so that is the one CI keeps
# current. The Artifact Registry copy is only written by a local `make push` and had drifted months
# behind. Update this from docker_with_gangstr/sha256_dockerhub.txt in the str-analysis repo.
DOCKER_IMAGE = "weisburd/str-analysis-with-gangstr@sha256:732beda54fde9dc02c5c3879eb2d7d2de5d98d848974f891691490e7dc36e35b"

REFERENCE_FASTA_PATH = "gs://str-truth-set/hg38/ref/hg38.fa"
REFERENCE_FASTA_FAI_PATH = "gs://str-truth-set/hg38/ref/hg38.fa.fai"

CHM1_CHM13_CRAM_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram"
CHM1_CHM13_CRAI_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram.crai"

REPEAT_SPECS_POSITIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/gangstr/positive_loci.GangSTR.*_of_015.bed"
REPEAT_SPECS_NEGATIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/gangstr/negative_loci.GangSTR.*_of_015.bed"

OUTPUT_BASE_DIR = "gs://str-truth-set/hg38/tool_results/gangstr"


def main():
    bp = pipeline(backend=Backend.HAIL_BATCH_SERVICE, config_file_path="~/.step_pipeline")

    parser = bp.get_config_arg_parser()
    parser_group = parser.add_mutually_exclusive_group(required=True)
    parser_group.add_argument("--positive-loci", action="store_true", help="Genotype truth set loci")
    parser_group.add_argument("--negative-loci", action="store_true", help="Genotype negative (hom-ref) loci")
    parser_group.add_argument("--repeat-specs", help="Path of repeat spec bed file(s) to process")

    parser.add_argument("--reference-fasta", default=REFERENCE_FASTA_PATH)
    parser.add_argument("--reference-fasta-fai", default=REFERENCE_FASTA_FAI_PATH)
    parser.add_argument("--input-bam", default=CHM1_CHM13_CRAM_PATH)
    parser.add_argument("--input-bai", default=CHM1_CHM13_CRAI_PATH)
    parser.add_argument("--output-dir", default=OUTPUT_BASE_DIR)
    parser.add_argument("-n", type=int, help="Only process the first n inputs. Useful for testing.")
    args = bp.parse_known_args()

    if args.positive_loci:
        positive_or_negative_loci = "positive_loci"
        repeat_spec_file_paths = [x.path for x in hfs.ls(REPEAT_SPECS_POSITIVE_LOCI)]        
        if len(repeat_spec_file_paths) == 0:
            raise ValueError(f"No files found matching {REPEAT_SPECS_POSITIVE_LOCI}")
    elif args.negative_loci:
        positive_or_negative_loci = "negative_loci"
        repeat_spec_file_paths = [x.path for x in hfs.ls(REPEAT_SPECS_NEGATIVE_LOCI)]        
        if len(repeat_spec_file_paths) == 0:
            raise ValueError(f"No files found matching {REPEAT_SPECS_NEGATIVE_LOCI}")
    elif args.repeat_specs:
        positive_or_negative_loci = os.path.basename(args.repeat_specs).replace(".bed", "").replace(".gz", "")
        repeat_spec_file_paths = [x.path for x in hfs.ls(args.repeat_specs)]        
    else:
        parser.error("Must specify either --positive-loci or --negative-loci")

    if args.n:
        repeat_spec_file_paths = repeat_spec_file_paths[:args.n]

    bam_path_ending = "/".join(args.input_bam.split("/")[-2:])
    bp.set_name(f"STR Truth Set: GangSTR: {positive_or_negative_loci}: {bam_path_ending}")
    output_dir = os.path.join(args.output_dir, positive_or_negative_loci)
    if not args.force:
        json_paths = bp.precache_file_paths(os.path.join(output_dir, f"**/*.json"))
        logging.info(f"Precached {len(json_paths)} json files")

    create_gangstr_steps(
        bp,
        reference_fasta=args.reference_fasta,
        input_bam=args.input_bam,
        input_bai=args.input_bai,
        repeat_spec_file_paths=repeat_spec_file_paths,
        output_dir=output_dir,
        output_prefix=f"combined.{positive_or_negative_loci}",
        reference_fasta_fai=args.reference_fasta_fai,
        male_or_female="female")
    bp.run()

def create_gangstr_steps(bp, *, reference_fasta, input_bam, input_bai, repeat_spec_file_paths, output_dir, output_prefix,
                         reference_fasta_fai=None, male_or_female="female", catalog_step=None, genotyping_timeout_seconds=None):
    # genotyping_timeout_seconds: time limit of each genotyping job. step_pipeline refuses to submit a Hail Batch
    # pipeline with a step that has no timeout, so Hail Batch callers must pass it, and must also call .timeout(..)
    # on the returned combine step.
    # catalog_step: optional upstream Step that produces the input catalog; the genotyping step(s) depend on it so they never run before the catalog exists.
    step1s = []
    step1_output_paths = []

    hfs_ls_results = hfs.ls(input_bam)
    if len(hfs_ls_results) == 0:
        raise ValueError(f"No files found matching {input_bam}")
    input_bam_file_stats = hfs_ls_results[0]
    
    for repeat_spec_i, repeat_spec_file_path in enumerate(repeat_spec_file_paths):
        s1 = bp.new_step(f"Run GangSTR #{repeat_spec_i} on {os.path.basename(input_bam)} ({os.path.basename(repeat_spec_file_path)})",
                         arg_suffix=f"run-gangstr-step",
                         step_number=1,
                         image=DOCKER_IMAGE,
                         cpu=1,
                         localize_by=Localize.COPY,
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

        local_repeat_spec = s1.input(repeat_spec_file_path)
        
        input_bam_filename_prefix = re.sub("(.bam|.cram)$", "", os.path.basename(local_bam.filename))
        # per-shard prefix for the step1 outputs; kept distinct from the function's output_prefix arg, which names
        # the combined step-2 outputs below (otherwise the loop would clobber it with the last shard's basename).
        shard_prefix = re.sub(".bed$", "", local_repeat_spec.filename)
        s1.command(f"echo Genotyping $(cat {local_repeat_spec} | wc -l) loci")
        s1.command("set -ex")
        s1.command(f"""/usr/bin/time --verbose GangSTR \
            --ref {local_fasta} \
            --bam {local_bam} \
            --bam-samps {input_bam_filename_prefix} \
            --samp-sex {male_or_female[0].upper()} \
            --regions {local_repeat_spec} \
            --verbose \
            --out {shard_prefix} |& tee {shard_prefix}.log""")

        s1.command("ls -lhrt")
        s1.command(f"python3.9 -m str_analysis.convert_gangstr_vcf_to_expansion_hunter_json {shard_prefix}.vcf")

        s1.command(f"gzip {shard_prefix}.vcf")
        s1.command(f"gzip {shard_prefix}.log")
        s1.output(f"{shard_prefix}.vcf.gz", output_dir=os.path.join(output_dir, f"vcf"))
        s1.output(f"{shard_prefix}.log.gz", output_dir=os.path.join(output_dir, f"log"))
        s1.output(f"{shard_prefix}.json", output_dir=os.path.join(output_dir, f"json"))

        step1_output_paths.append(os.path.join(output_dir, f"json", f"{shard_prefix}.json"))

    # step2: combine json files
    s2 = bp.new_step(name=f"Combine GangSTR outputs for {os.path.basename(input_bam)}",
                     step_number=2,
                     arg_suffix=f"combine-gangstr-step",
                     image=DOCKER_IMAGE,
                     cpu=1,
                     memory="highmem",
                     storage="20Gi",
                     output_dir=output_dir)
    for step1 in step1s:
        s2.depends_on(step1)

    s2.command("mkdir /io/run_dir; cd /io/run_dir")
    for json_path in step1_output_paths:
        local_path = s2.input(json_path, localize_by=Localize.COPY)
        s2.command(f"ln -s {local_path}")

    s2.command("set -x")
    s2.command(f"python3.9 -m str_analysis.combine_str_json_to_tsv --include-extra-gangstr-fields "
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


