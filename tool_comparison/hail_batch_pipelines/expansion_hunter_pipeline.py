import functools
import gzip
import hashlib
import hailtop.fs as hfs
import logging
import math
import os
import re
import subprocess

from step_pipeline import pipeline, Backend, Localize, Delocalize


@functools.lru_cache(maxsize=None)
def _count_catalog_loci(catalog_path):
    """Return the number of loci in an ExpansionHunter variant-catalog JSON (one "LocusId" key per locus).

    Used to split a single catalog into evenly sized index ranges for the bw2-fork --start-with/--n-loci shards.
    Reads the whole catalog into memory once -- via `gcloud storage cat` (which retries on transient errors) for
    gs:// paths, or directly off disk for local paths -- instead of hailtop's streaming reader, which times out on
    the ~100MB catalogs. Cached because every EHv5 run for a given sample reuses the same catalog.
    """
    if catalog_path.startswith("gs://"):
        data = subprocess.run(["gcloud", "storage", "cat", catalog_path], capture_output=True, check=True).stdout
    else:
        with open(catalog_path, "rb") as f:
            data = f.read()
    if catalog_path.endswith(".gz") or data[:2] == b"\x1f\x8b":
        # A gzipped catalog would otherwise be searched for "LocusId" in its compressed bytes, find
        # none, and report 0 loci, which silently turns a sharded run into no jobs at all.
        data = gzip.decompress(data)
    return data.count(b'"LocusId"')


@functools.lru_cache(maxsize=None)
def _get_catalog_size_and_modification_time(catalog_path):
    """Return the (size, modification time) of a variant catalog, as reported by hfs.stat.

    Cached because every sample in a run uses the same catalog, and looking it up in GCS once per sample is slow
    when there are thousands of samples.
    """
    catalog_stats = hfs.stat(catalog_path)
    return catalog_stats.size, catalog_stats.modification_time

# ExpansionHunter v7 (the Rust rewrite, bw2/ExpansionHunter 45421e3, whose --min-locus-coverage default is 4), built
# by docker/expansion_hunter_v7 on top of the previous image (C++ bw2/ExpansionHunter c1013dc with libcurl 8.14.1),
# whose str-analysis, samtools and IlluminaExpansionHunter it keeps
DOCKER_IMAGE = "us-central1-docker.pkg.dev/cmg-analysis/docker-repo/str-analysis-with-expansion-hunter-v7@sha256:d52c19db319b1715e1d12bd6dcde83bbb04e64b62b71646ff1188433dc7740f7"

# optimized-streaming genotypes per-locus single-threaded, but htslib decompresses the
# CRAM across up to 12 threads (HtsLowMemStreamingSampleAnalysis.cpp), so for an UNSHARDED run
# (EHV5_NUM_SHARDS=1) more cores parallelize the dominant full-file decompression scan instead of paying
# for N redundant single-threaded scans via sharding. Defaults (cpu=1/highmem) preserve the right-sizing
# used for the sharded HG002/CHM runs; override via env for a multi-threaded unsharded run.
EHV5_STREAMING_CPU = int(os.environ.get("EHV5_STREAMING_CPU", 1))
EHV5_STREAMING_MEMORY = os.environ.get("EHV5_STREAMING_MEMORY", "highmem")
# --threads is decoupled from cpu: optimized-streaming genotyping is single-threaded, so a small thread count
# (e.g. 2) can overlap htslib CRAM decompression with genotyping on a single cheap core. Defaults to the cpu count.
EHV5_STREAMING_THREADS = int(os.environ.get("EHV5_STREAMING_THREADS", EHV5_STREAMING_CPU))

REFERENCE_FASTA_PATH = "gs://str-truth-set/hg38/ref/hg38.fa"
REFERENCE_FASTA_FAI_PATH = "gs://str-truth-set/hg38/ref/hg38.fa.fai"

CHM1_CHM13_CRAM_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram"
CHM1_CHM13_CRAI_PATH = "gs://broad-public-datasets/CHM1_CHM13_WGS2/CHM1_CHM13_WGS2.cram.crai"
VARIANT_CATALOG_POSITIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/expansion_hunter/positive_loci.EHv5.*_of_293.json"
VARIANT_CATALOG_NEGATIVE_LOCI = "gs://str-truth-set/hg38/variant_catalogs/expansion_hunter/negative_loci.EHv5.*_of_291.json"

OUTPUT_BASE_DIR = "gs://str-truth-set/hg38/tool_results/expansion_hunter"


def main():
    bp = pipeline(backend=Backend.HAIL_BATCH_SERVICE, config_file_path="~/.step_pipeline")

    parser = bp.get_config_arg_parser()
    parser_group = parser.add_mutually_exclusive_group(required=True)
    parser_group.add_argument("--positive-loci", action="store_true", help="Genotype truth set loci")
    parser_group.add_argument("--negative-loci", action="store_true", help="Genotype negative (hom-ref) loci")
    parser_group.add_argument("--variant-catalog", help="Path of variant catalog json file(s) to process")

    parser.add_argument("--use-illumina-expansion-hunter", action="store_true", help="Go back to using the Illumina "
         "version of ExpansionHunter instead of the optimized version from https://github.com/bw2/ExpansionHunter.git")
    parser.add_argument("--loci-to-exclude", action="append", help="Path of a file containing locus ids (one per line) "
        "to exclude from the variant catalogs before running ExpansionHunter. This can be useful when running with the "
        "--use-illumina-expansion-hunter in order to first filter out the small number of loci that cause "
        "ExpansionHunter to exit with the error message 'Flanks can contain at most 5 characters N but found x Ns.'")
    parser.add_argument("--reference-fasta", default=REFERENCE_FASTA_PATH)
    parser.add_argument("--reference-fasta-fai", default=REFERENCE_FASTA_FAI_PATH)
    parser.add_argument("--analysis-mode", choices=["seeking", "streaming", "optimized-streaming"],
                        default="optimized-streaming", help="Run ExpansionHunter with this --analysis-mode.")
    parser.add_argument("--input-bam", default=CHM1_CHM13_CRAM_PATH)
    parser.add_argument("--input-bai", default=CHM1_CHM13_CRAI_PATH)
    parser.add_argument("--min-locus-coverage", type=int, help="Sets ExpansionHunter's --min-locus-coverage arg")
    parser.add_argument("--output-dir", default=OUTPUT_BASE_DIR)
    parser.add_argument("-n", type=int, help="Only process the first n inputs. Useful for testing.")
    parser.add_argument("--run-reviewer", action="store_true", help="Generate REViewer read visualizations for all loci")
    args = bp.parse_known_args()

    if args.positive_loci:
        positive_or_negative_loci = "positive_loci"
        variant_catalog_file_paths = [x.path for x in hfs.ls(VARIANT_CATALOG_POSITIVE_LOCI)]
        if len(variant_catalog_file_paths) == 0:
            raise ValueError(f"No files found matching {VARIANT_CATALOG_POSITIVE_LOCI}")
    elif args.negative_loci:
        positive_or_negative_loci = "negative_loci"
        variant_catalog_file_paths = [x.path for x in hfs.ls(VARIANT_CATALOG_NEGATIVE_LOCI)]
        if len(variant_catalog_file_paths) == 0:
            raise ValueError(f"No files found matching {VARIANT_CATALOG_NEGATIVE_LOCI}")
    elif args.variant_catalog:
        positive_or_negative_loci = os.path.basename(args.variant_catalog).replace(".json", "")
        variant_catalog_file_paths = [x.path for x in hfs.ls(args.variant_catalog)]
    else:
        parser.error("Must specify either --positive-loci or --negative-loci")

    if args.use_illumina_expansion_hunter:
        tool_exec = "IlluminaExpansionHunter"
        output_dir = os.path.join(args.output_dir, tool_exec, positive_or_negative_loci)
    else:
        tool_exec = "ExpansionHunter"
        output_dir = os.path.join(args.output_dir, positive_or_negative_loci)

    if args.n:
        variant_catalog_file_paths = variant_catalog_file_paths[:args.n]

    bam_path_ending = "/".join(args.input_bam.split("/")[-2:])
    bp.set_name(f"STR Truth Set: {tool_exec}: {positive_or_negative_loci}: {bam_path_ending}")
    if not args.force:
        existing_json_paths = bp.precache_file_paths(os.path.join(output_dir, f"**/*.json"))
        logging.info(f"Precached {len(existing_json_paths)} json files")

    create_expansion_hunter_steps(
        bp,
        reference_fasta=args.reference_fasta,
        input_bam=args.input_bam,
        input_bai=args.input_bai,
        male_or_female="female",
        variant_catalog_file_paths=variant_catalog_file_paths,
        output_dir=output_dir,
        output_prefix=f"combined.{positive_or_negative_loci}",
        reference_fasta_fai=args.reference_fasta_fai,
        analysis_mode=args.analysis_mode,
        loci_to_exclude=args.loci_to_exclude,
        min_locus_coverage=args.min_locus_coverage,
        use_illumina_expansion_hunter=args.use_illumina_expansion_hunter,
        run_reviewer=args.run_reviewer)
    bp.run()


def create_expansion_hunter_steps(bp, *, reference_fasta, input_bam, input_bai, variant_catalog_file_paths, output_dir, output_prefix, reference_fasta_fai=None, male_or_female="female",
                                  analysis_mode="seeking", loci_to_exclude=None, min_locus_coverage=None, use_illumina_expansion_hunter=False, run_reviewer=False, num_shards=1,
                                  catalog_prefilter_step=None, streaming_cpu=None, streaming_threads=None, streaming_memory=None, enable_consensus_sequences=False,
                                  resume_checkpoint_dir=None, checkpoint_interval_seconds=600, output_motif_composition=None,
                                  max_depth=None, switch_to_user_account=False, output_genotype_timing=True,
                                  input_bam_size_bytes=None, all_outputs_precached=False,
                                  extra_disk_gib_beyond_read_data_file=14, genotyping_timeout_seconds=None):
    """Adds the ExpansionHunter genotyping step(s) and the step that combines their JSON into TSV/BED.

    genotyping_timeout_seconds (optional int) is the time limit of each genotyping job. step_pipeline refuses to submit
    a Hail Batch pipeline with a step that has no timeout, so Hail Batch callers must pass it, and must also call
    .timeout(..) on the returned combine step.

    all_outputs_precached (bool) is passed to bp.new_step(..) for each step created here. Set it when the caller has
    already called bp.precache_file_paths(..) with a glob that matches these steps' outputs, so that deciding whether
    each step's outputs already exist only checks that cache, instead of looking up each output path in GCS one at a
    time (slow when there are thousands of samples).

    input_bam_size_bytes (optional int) is the size of input_bam, used to size the job's disk. If it's None, the
    size is looked up with hfs.ls, which needs permission to list the bucket. Terra Data Repository buckets
    (gs://datarepo-...) let users read files but not list them, so callers with files there must pass the size.

    extra_disk_gib_beyond_read_data_file (int) is the local disk each genotyping job gets beyond the size of
    input_bam: room for the reference, the catalog, EH's output and, in a checkpointed run (resume_checkpoint_dir),
    the per-contig temp files EH keeps for --resume plus the snapshot of them that the checkpoint uploader copies to
    GCS. What a checkpointed run needs grows with the catalog. In 102 GREGoR jobs (2026-10-13, genomes and exomes of
    0.5-242GB with a ~225k-locus catalog) the most it took was 5.4GB. A genome with the 5.65M-locus TRExplorer v2.1
    catalog needs about 29GB (12.3GB of temp files, as much again for their snapshot, the reference and the output),
    and 10GiB ran most jobs of batch 8450385 (2026-10-22) out of disk. Checkpointed jobs log their disk use every
    checkpoint_interval_seconds ("Checkpoint round disk usage"), so their logs show what a catalog needs. The default
    of 14 was never measured.

    output_genotype_timing (bool) passes --output-genotype-timing in optimized-streaming mode, which records each
    locus's genotyping time (GenotypingTimeMillis) in the output JSON.

    switch_to_user_account (bool) makes each genotyping job switch gcloud auth from the Batch service account to the
    user account from ~/.step_pipeline before copying its inputs, for read data in buckets (eg. Terra workspaces)
    that only the user account can read.

    output_motif_composition (optional: "all-loci", "loci-with-non-ref-motifs" or "loci-with-known-motifs") passes
    --output-motif-composition to the bw2-fork ExpansionHunter in optimized-streaming mode, adding a MotifComposition
    record to the output JSON. Turning it on also raises EH's default --max-depth from 150 to 500, which changes the
    calls at high-coverage loci, so pass max_depth=150 alongside it to keep the calls identical to a run without it.
    max_depth (optional int) passes --max-depth (optimized-streaming only); None leaves EH's default.

    resume_checkpoint_dir (gs:// dir, optional) makes each genotyping job restartable after preemption. Hail Batch
    reruns a preempted job from the start on a new VM, so EH's own --resume files (<prefix>.processed_loci.txt and
    the per-contig <prefix>.contig<N>.{json,vcf} temp files) would be lost with the old VM's disk. With this set,
    each job copies them to a per-job folder under resume_checkpoint_dir every checkpoint_interval_seconds, restores
    them at the start of a later attempt, and runs EH with --resume. optimized-streaming mode (bw2 fork) only.
    """
    if resume_checkpoint_dir and (use_illumina_expansion_hunter or analysis_mode != "optimized-streaming"):
        raise ValueError("resume_checkpoint_dir needs the bw2-fork ExpansionHunter in optimized-streaming mode, "
                         "which is the only mode with --resume")
    if (output_motif_composition or max_depth is not None) and (
            use_illumina_expansion_hunter or analysis_mode != "optimized-streaming"):
        raise ValueError("output_motif_composition and max_depth need the bw2-fork ExpansionHunter in "
                         "optimized-streaming mode")

    # cpu/threads/memory for the bw2-fork streaming modes (streaming, optimized-streaming). Default to the
    # EHV5_STREAMING_* module constants unless the caller passes explicit values -- e.g. an unsharded run passes
    # cpu=2/threads=4/highmem so the extra threads parallelize the htslib CRAM decompression scan (the dominant cost
    # when the whole catalog is genotyped in one job). Ignored for the official IlluminaEHv5 build (hardcoded 16/highmem).
    streaming_cpu = streaming_cpu if streaming_cpu is not None else EHV5_STREAMING_CPU
    streaming_threads = streaming_threads if streaming_threads is not None else EHV5_STREAMING_THREADS
    streaming_memory = streaming_memory if streaming_memory is not None else EHV5_STREAMING_MEMORY

    if use_illumina_expansion_hunter:
        tool_exec = "IlluminaExpansionHunter"
        # the official Illumina ExpansionHunter build only supports seeking/streaming; optimized-streaming is a
        # bw2-fork-only mode, so clamp to streaming to avoid a CLI error
        if analysis_mode not in ("seeking", "streaming"):
            analysis_mode = "streaming"
    else:
        tool_exec = "ExpansionHunter"

    min_locus_coverage_arg = ""
    if min_locus_coverage is not None:
        min_locus_coverage_arg = f"--min-locus-coverage {min_locus_coverage}"

    if loci_to_exclude:
        # loci_to_exclude is a list of file paths; read the locus ids out of each into a separate list (mutating the
        # list being iterated would loop forever and then try to open() a locus id as a file)
        locus_ids_to_exclude = []
        for loci_to_exclude_file_path in loci_to_exclude:
            with open(loci_to_exclude_file_path, "rt") as f:
                for line in f:
                    locus_ids_to_exclude.append(line.strip())
        loci_to_exclude = locus_ids_to_exclude
        print(f"Parsed {len(loci_to_exclude)} locus ids to exclude:", ", ".join(loci_to_exclude[:5]),
              "..." if len(loci_to_exclude) > 5 else "")

    step1s = []
    step1_output_paths = []

    if input_bam_size_bytes is None:
        hfs_ls_results = hfs.ls(input_bam)
        if len(hfs_ls_results) == 0:
            raise ValueError(f"No files found matching {input_bam}")
        input_bam_size_bytes = hfs_ls_results[0].size

    # Build the list of genotyping work units: (variant_catalog_path, start_with, n_loci, shard_suffix).
    # EHv5-bw2 optimized-streaming mode genotypes loci single-threaded, so when
    # num_shards>1 split the single catalog into num_shards index ranges run as parallel 1-cpu jobs via the bw2-fork
    # --start-with/--n-loci flags (start_with=None means "process the whole catalog", the unsharded behavior).
    if (not use_illumina_expansion_hunter) and analysis_mode == "optimized-streaming" \
            and num_shards > 1 and len(variant_catalog_file_paths) == 1:
        catalog_path = variant_catalog_file_paths[0]
        total_loci = _count_catalog_loci(catalog_path)
        loci_per_shard = math.ceil(total_loci / num_shards)
        work_units = []
        for i in range(num_shards):
            start = i * loci_per_shard
            if start >= total_loci:
                break
            work_units.append((catalog_path, start, loci_per_shard, f"shard{i:03d}_of_{num_shards:03d}"))
        print(f"EHv5 {analysis_mode}: sharding {total_loci:,} loci into {len(work_units)} parallel 1-cpu jobs of "
              f"{loci_per_shard:,} loci each for {os.path.basename(input_bam)}")
    else:
        work_units = [(p, None, None, None) for p in variant_catalog_file_paths]

    for catalog_i, (variant_catalog_path, start_with, n_loci, shard_suffix) in enumerate(work_units):
        s1 = bp.new_step(
            f"Run EHv5:{analysis_mode} #{catalog_i} on {os.path.basename(input_bam)} "
            f"({os.path.basename(variant_catalog_path)}{(' ' + shard_suffix) if shard_suffix else ''})",
            arg_suffix=f"run-expansion-hunter-step",
            step_number=1,
            image=DOCKER_IMAGE,
            # EHv5-bw2 optimized-streaming mode genotypes loci single-threaded
            # (measured ~1.1 cores, <=4.3GB RSS at 31x), so cpu=1/highmem (6.5GB > 4.3GB peak) right-sizes them
            # instead of the old 16/lowmem (which paid for 16 cores while using ~1); cpu=1 standard (3.75GB) would
            # OOM at high coverage. --threads only sped up the brief mate-caching. Only the official IlluminaEHv5
            # build (use_illumina_expansion_hunter, analysis_mode == "streaming") keeps the hardcoded 16/highmem;
            # the bw2 fork run with --analysis-mode streaming honors EHV5_STREAMING_* like the other streaming modes.
            cpu=(16 if analysis_mode == "streaming" and use_illumina_expansion_hunter
                 else streaming_cpu if "streaming" in analysis_mode
                 else 2),
            memory=("highmem" if analysis_mode == "streaming" and use_illumina_expansion_hunter
                    else streaming_memory if "streaming" in analysis_mode
                    else "standard"),
            localize_by=Localize.GSUTIL_COPY,
            storage=f"{int(input_bam_size_bytes/10**9) + extra_disk_gib_beyond_read_data_file}Gi",
            timeout=genotyping_timeout_seconds,
            output_dir=output_dir,
            all_outputs_precached=all_outputs_precached)

        step1s.append(s1)

        # must come before the s1.input(..) calls below, since each of them adds its copy command to the job right away
        if switch_to_user_account:
            s1.switch_gcloud_auth_to_user_account()

        # IlluminaEHv5 reads a catalog produced by an upstream prefilter step (drops loci with N-rich flanks), so the
        # genotyping job must wait for that step to write the filtered catalog.
        if catalog_prefilter_step is not None:
            s1.depends_on(catalog_prefilter_step)

        local_fasta = s1.input(reference_fasta)
        if reference_fasta_fai:
            s1.input(reference_fasta_fai)

        local_bam = s1.input(input_bam)
        if input_bai:
            local_bai = s1.input(input_bai)
            # ExpansionHunter looks for the index next to the read data file, but some buckets keep it elsewhere (eg.
            # Terra Data Repository buckets, which put every file in its own folder)
            expected_local_bai = f"{local_bam}{'.bai' if input_bam.endswith('.bam') else '.crai'}"
            s1.command(f"[ -e {expected_local_bai} ] || ln -s {local_bai} {expected_local_bai}")

        s1.command("set -ex")
        # Work under /io, where the requested storage is mounted, rather than on the container's small (5 GiB) root
        # filesystem: EH's output, its uncompressed per-contig temp files, and any --resume checkpoint files are all
        # written relative to the working directory.
        s1.command("mkdir -p /io/run_dir && cd /io/run_dir")

        local_variant_catalog = s1.input(variant_catalog_path)
        if loci_to_exclude:
            local_variant_catalog_path = f"filtered_{local_variant_catalog.filename}"

            # add command to filter out excluded loci from variant catalog
            jq_command = f"cat {local_variant_catalog} | "
            jq_command += "jq '.[] | " + " | ".join([f'select(.LocusId != "{i}")' for i in loci_to_exclude]) + "' | "
            jq_command += "jq -s '.' "  # reformat output into proper json
            jq_command += f" > {local_variant_catalog_path}"
            s1.command(jq_command)
        else:
            local_variant_catalog_path = str(local_variant_catalog)

        # per-catalog-chunk output prefix; kept distinct from the function's output_prefix arg, which names the
        # combined step-2 outputs below
        chunk_prefix = re.sub(".json$", "", local_variant_catalog.filename)
        if shard_suffix:
            chunk_prefix = f"{chunk_prefix}.{shard_suffix}"
        s1.command(f"echo Genotyping $(cat {local_variant_catalog_path} | grep LocusId | wc -l) loci")


        extra_args = ""
        # --cache-mates is a bw2-fork-only flag; the stock Illumina build rejects it
        if analysis_mode == "seeking" and not use_illumina_expansion_hunter:
            extra_args += "--cache-mates "
            # HtsSeekingSampleAnalysis.cpp genuinely parallelizes per-locus genotyping across --threads
            # (not just a streaming-mode decompression optimization) -- pass it through here too.
            extra_args += f"--threads {streaming_threads} "
        if analysis_mode == "streaming" and use_illumina_expansion_hunter: extra_args += "--threads 16 "       # IlluminaEHv5 build (cpu=16)
        elif "streaming" in analysis_mode: extra_args += f"--threads {streaming_threads} "   # EHv5-bw2 streaming modes (incl. plain streaming): threads parallelize htslib CRAM decompression
        # bw2-fork (f5d4963+) outputs consensus allele sequences by default; disabled by default here to keep the
        # regenerated truth-set JSON lean. The official Illumina build lacks this flag. Set
        # enable_consensus_sequences=True (e.g. for the sequence-accuracy benchmark) to keep them.
        if not use_illumina_expansion_hunter and not enable_consensus_sequences:
            extra_args += "--dont-output-consensus-sequences "
        # record per-locus thread-CPU genotyping time (GenotypingTimeMillis) in the json; bw2-fork optimized-streaming
        # mode only (the flag is not in the stock Illumina build). Makes the json non-deterministic (timing varies per run).
        if analysis_mode == "optimized-streaming" and output_genotype_timing: extra_args += "--output-genotype-timing "
        if output_motif_composition: extra_args += f"--output-motif-composition {output_motif_composition} "
        if max_depth is not None: extra_args += f"--max-depth {max_depth} "
        # always emit gzipped output (.json.gz / .vcf.gz). -z is a bw2-fork flag the stock Illumina build lacks,
        # so the output filename is .json.gz only for the bw2 fork; the combine step (step2) globs both forms.
        compress_output = not use_illumina_expansion_hunter
        if compress_output: extra_args += "--compress-output-files "
        json_filename = f"{chunk_prefix}.json.gz" if compress_output else f"{chunk_prefix}.json"
        # bw2-fork locus slice: this shard genotypes loci [start_with, start_with + n_loci) of the sorted catalog
        if start_with is not None: extra_args += f"--start-with {start_with} --n-loci {n_loci} "

        if resume_checkpoint_dir:
            # EH refuses to resume from a checkpoint whose run signature (EH build, reads, reference, catalog path and
            # size, sex, locus slice, and the genotyping options) differs from the current run, and it refuses the
            # same way on every attempt, so a stale checkpoint would fail the job until someone deleted it by hand.
            # Naming each checkpoint folder after a hash of everything here that feeds that signature means a changed
            # input starts a new checkpoint instead. The catalog's size and modification time stand in for its
            # contents, since an overwritten catalog keeps its path. --threads and --compress-output-files are left
            # out of the hash because EH leaves them out of its signature too, so a job rerun with a different thread
            # count still resumes.
            catalog_size, catalog_modification_time = _get_catalog_size_and_modification_time(variant_catalog_path)
            signature_args = re.sub(r"--threads \d+ |--compress-output-files ", "", extra_args)
            checkpoint_key = hashlib.sha256("\n".join(str(x) for x in [
                DOCKER_IMAGE, reference_fasta, input_bam, variant_catalog_path, catalog_size,
                catalog_modification_time, male_or_female, signature_args, min_locus_coverage_arg,
                ",".join(loci_to_exclude or []),
            ]).encode()).hexdigest()
            checkpoint_url = os.path.join(
                resume_checkpoint_dir, f"{os.path.basename(input_bam)}.{chunk_prefix}.{checkpoint_key[:12]}", "")
            processed_loci_filename = f"{chunk_prefix}.processed_loci.txt"

            # A pinned image without --resume would fail on an unrecognized argument after the CRAM was copied.
            # ExpansionHunter prints --help to stderr.
            s1.command(f"""if ! {tool_exec} --help 2>&1 | grep -q -- "--resume"; then
    echo "This image's ExpansionHunter has no --resume. Pin DOCKER_IMAGE to an image built from a commit that has it."
    exit 1
fi""")

            # Whether an earlier attempt left a checkpoint. "There is none" has to be told apart from "could not find
            # out": treating a failed lookup as "none" would genotype the whole catalog again and then let the
            # uploader overwrite a nearly finished checkpoint with an early one. So after 5 failed lookups this
            # attempt fails instead. Hail retries attempts lost to preemption, not ones whose script failed, so this
            # ends the job, which then has to be resubmitted, and resumes from the checkpoint it refused to overwrite.
            s1.command(f"""CHECKPOINT_LS=""
CHECKPOINT_FOUND=""
CHECKPOINT_WAIT=10
for try in 1 2 3 4 5; do
    if CHECKPOINT_LS=$(gcloud storage ls {checkpoint_url}{processed_loci_filename} 2>&1); then
        CHECKPOINT_FOUND=yes
        break
    fi
    case "$CHECKPOINT_LS" in
        *"matched no objects"*)
            CHECKPOINT_FOUND=no
            break ;;
    esac
    echo "Could not check for a checkpoint (try $try of 5): $CHECKPOINT_LS"
    if [ "$try" -lt 5 ]; then
        sleep $CHECKPOINT_WAIT
        CHECKPOINT_WAIT=$(( CHECKPOINT_WAIT * 2 ))
    fi
done
if [ "$CHECKPOINT_FOUND" = "yes" ]; then
    echo "Found a checkpoint from an earlier attempt, resuming: {checkpoint_url}"
    gcloud storage cp "{checkpoint_url}*" .
elif [ "$CHECKPOINT_FOUND" = "no" ]; then
    echo "No checkpoint for this job, ExpansionHunter will genotype the whole catalog"
else
    echo "Gave up checking whether a checkpoint exists: $CHECKPOINT_LS"
    echo "Failing this attempt rather than starting over, which would overwrite it"
    exit 1
fi""")

            # Keep copying EH's progress to the checkpoint while it runs. Each round first copies the processed-loci
            # list into a local snapshot folder and only then the per-contig temp files. EH only ever appends to these
            # files, so the snapshot's temp files always hold at least the bytes the snapshot's list records, and a
            # resumed run cuts each one back to its list entry. cp -pu re-copies only files that changed since the
            # last round, and keeps their modification times, so gcloud storage rsync skips the contigs that are
            # already finished. A round whose copies fail (e.g. EH deleting its temp files at the end) uploads
            # nothing.
            #
            # The upload keeps the same order: the temp files first, and the list only once all of them have
            # uploaded. An upload is not atomic, and a resumed run rewrites the bytes after its restored list entries
            # (record lengths differ between runs, e.g. from --output-genotype-timing). So a list that reached GCS
            # ahead of its temp files could later be restored next to an older attempt's temp file, and EH would cut
            # that file at offsets that fall inside a record. Uploading the list last means the list in GCS only ever
            # describes bytes that every temp file in GCS still holds.
            #
            # That only holds with one writer. The checkpoint folder is named after the run's inputs, so a second job
            # for the same sample (e.g. the launch command rerun while an earlier batch is still going) would use the
            # same folder, and the two uploaders could leave one job's list next to the other's temp files. So each
            # attempt writes its own owner token to the folder once it has restored from it, and its uploader checks
            # the token before each round's temp-file upload and again before its list upload, and stops uploading for
            # good once another attempt has taken the folder over. A takeover in the few seconds between that second
            # check and the list upload is not caught; closing it would need a conditional write in GCS. The job's own
            # output is unaffected, since EH writes it locally; only the checkpoint is at stake.
            s1.command(f"""CHECKPOINT_OWNER="${{HAIL_BATCH_ID:-batch}}.${{HAIL_JOB_ID:-job}}.$(date +%s).$RANDOM"
echo "$CHECKPOINT_OWNER" > checkpoint_owner.txt
for try in 1 2 3; do
    gcloud storage cp checkpoint_owner.txt {checkpoint_url}checkpoint_owner.txt && break
    echo "Could not write the checkpoint owner (try $try of 3)"
    sleep 10
done
mkdir -p checkpoint_snapshot/contig_files
(
    set +ex
    while sleep {checkpoint_interval_seconds}; do
        # A failed read is not proof that another attempt took over, so it only skips this round.
        if ! CURRENT_OWNER=$(gcloud storage cat {checkpoint_url}checkpoint_owner.txt 2> /dev/null); then
            echo "Could not read the checkpoint owner, skipping this round"
            continue
        fi
        if [ "$CURRENT_OWNER" != "$CHECKPOINT_OWNER" ]; then
            echo "Checkpoint folder now belongs to $CURRENT_OWNER, not this attempt ($CHECKPOINT_OWNER); no more uploads"
            break
        fi
        if [ -s {processed_loci_filename} ] \\
                && cp -p {processed_loci_filename} checkpoint_snapshot/ \\
                && cp -pu {chunk_prefix}.contig*.json {chunk_prefix}.contig*.vcf checkpoint_snapshot/contig_files/; then
            # The owner is checked again right before the list goes up, since another attempt may have taken the
            # folder over while the temp files were uploading.
            gcloud storage rsync checkpoint_snapshot/contig_files {checkpoint_url} \\
                && [ "$(gcloud storage cat {checkpoint_url}checkpoint_owner.txt 2> /dev/null)" = "$CHECKPOINT_OWNER" ] \\
                && gcloud storage cp checkpoint_snapshot/{processed_loci_filename} {checkpoint_url}{processed_loci_filename} \\
                || echo "Checkpoint upload failed or the folder changed owner, will check again next round"
        fi
        # Disk use of the working directory, to size extra_disk_gib_beyond_read_data_file from the job logs.
        echo "Checkpoint round disk usage: $(df -h . | tail -1)"
    done
) &
CHECKPOINT_UPLOADER_PID=$!
echo "Checkpoint uploader running as $CHECKPOINT_UPLOADER_PID, every {checkpoint_interval_seconds}s, to {checkpoint_url}" """)

            # Passed whether or not a checkpoint was restored: with nothing to resume from, EH starts from the
            # beginning and keeps the checkpoint files up to date as it goes.
            extra_args += "--resume "

        s1.command(f"""/usr/bin/time --verbose {tool_exec} {extra_args} {min_locus_coverage_arg} \
            --reference {local_fasta} \
            --reads {local_bam} \
            --analysis-mode {analysis_mode} \
            --sex {male_or_female} \
            --variant-catalog {local_variant_catalog_path} \
            --output-prefix {chunk_prefix}""")

        if resume_checkpoint_dir:
            # EH has finished, so stop uploading. The checkpoint folder is left in place: step_pipeline copies the
            # outputs to GCS only after every command in this step has run, so deleting it here would send the next
            # attempt back to the beginning if that copy failed. Delete checkpoints for jobs whose JSON exists as a
            # separate cleanup step.
            s1.command("kill $CHECKPOINT_UPLOADER_PID 2> /dev/null || true")

        s1.command("ls -lhrt")

        s1.output(json_filename, output_dir=os.path.join(output_dir, f"json"))

        step1_output_paths.append(os.path.join(output_dir, f"json", json_filename))

        if run_reviewer:
            reviewer_remote_output_dir = os.path.join(output_dir, f"svg")
            reviewer_output_prefix = re.sub("(.bam|.cram)$", "", local_bam.filename)
            s1.command(f"samtools sort {chunk_prefix}_realigned.bam -o {chunk_prefix}_realigned.sorted.bam")
            s1.command(f"samtools index {chunk_prefix}_realigned.sorted.bam")
            # with --compress-output-files EH wrote {chunk_prefix}.vcf.gz; REViewer needs the uncompressed vcf
            if compress_output: s1.command(f"gunzip -k {chunk_prefix}.vcf.gz")
            s1.command(f"""/usr/bin/time --verbose REViewer \
                --reference {local_fasta}  \
                --catalog {local_variant_catalog_path} \
                --reads {chunk_prefix}_realigned.sorted.bam \
                --vcf {chunk_prefix}.vcf \
                --output-prefix {reviewer_output_prefix}
            """)

            done_file = f"done_generating_reviewer_images_for_{chunk_prefix}"
            s1.command(f"touch {done_file}")

            s1.output("*.svg", output_dir=reviewer_remote_output_dir, delocalize_by=Delocalize.GSUTIL_COPY)
            s1.output(done_file, output_dir=reviewer_remote_output_dir)

    # step2: combine json files
    # combine_str_json_to_tsv loads the whole genotyping json into pandas; for the 1.6M-locus combined
    # catalog (161MB json.gz/sample) cpu=1/highmem (6.5GB) OOM-kills, so use cpu=4/highmem (26GB).
    s2 = bp.new_step(name=f"Combine EHv5 outputs for {os.path.basename(input_bam)}",
                     step_number=2,
                     arg_suffix=f"combine-expansion-hunter-step",
                     image=DOCKER_IMAGE,
                     cpu=4,
                     memory="highmem",
                     storage="20Gi",
                     localize_by=Localize.GSUTIL_COPY,
                     output_dir=output_dir,
                     all_outputs_precached=all_outputs_precached)

    for step1 in step1s:
        s2.depends_on(step1)

    s2.command("mkdir /io/run_dir; cd /io/run_dir")
    for json_path in step1_output_paths:
        local_path = s2.input(json_path)
        s2.command(f"ln -s {local_path}")

    s2.command("set -x")
    s2.command(f"python3 -m str_analysis.combine_str_json_to_tsv --include-extra-expansion-hunter-fields "
               f"--output-prefix {output_prefix}")
    s2.command(f"bgzip {output_prefix}.{len(step1_output_paths)}_json_files.bed")
    s2.command(f"tabix {output_prefix}.{len(step1_output_paths)}_json_files.bed.gz")
    s2.command("ls -lhrt")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.variants.tsv.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.alleles.tsv.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.bed.gz")
    s2.output(f"{output_prefix}.{len(step1_output_paths)}_json_files.bed.gz.tbi")

    return s2, step1_output_paths


if __name__ == "__main__":
    main()


