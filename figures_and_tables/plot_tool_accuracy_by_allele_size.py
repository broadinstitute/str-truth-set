import argparse
import matplotlib.pyplot as plt
import numpy as np
import os
import pandas as pd
import seaborn as sns


sns.set_context(font_scale=1.1)
# set_context ignores rc keys that aren't part of seaborn's plotting context, so set these directly
plt.rcParams.update({
    "font.family": "sans-serif",
    "svg.fonttype": "none",  # add text as text rather than curves
})

GREEN_COLOR = "#50AA44"
LIGHT_GREEN_COLOR = "#B5DDAE"

# ExpansionHunter v5 variants, which carry a per-allele "Q: Allele: {tool}" quality column (other tools use "Q: {tool}").
EH_TOOLS = ("IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized")

# Tools plotted by default when --tool is not given; each is included only if its
# "DiffRepeats: Allele: {tool} - Truth" column is present in the input table.
DEFAULT_TOOLS = ["IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized", "GangSTR",
                 "HipSTR", "constrain", "TRGTv5", "TRGTv6", "LongTR", "inquiSTR"]

# Per-allele repeat purity column (fraction of the truth allele's bases that match a perfect repeat of the motif) and
# the bins used to stratify the accuracy plots by purity.
PURITY_COLUMN = "RepeatPurity: Allele: Truth"
PURITY_BINS = [
    ("0_to_0.65", 0.0, 0.65),
    ("0.65_to_0.75", 0.65, 0.75),
    ("0.75_to_0.85", 0.75, 0.85),
    ("0.85_to_0.95", 0.85, 0.95),
    ("0.95_to_1.00", 0.95, 1.0001),
]

# Chromosome-class stratification: autosomes (chr1-22), chrX, chrY, plus the unstratified "all".
CHROM_CLASSES = ["all", "autosomes", "chrX", "chrY"]

# The motif-size bins plotted by default: (min motif size, max motif size, filename token, title text). The first
# (None, None) bin includes all motif sizes.
DEFAULT_MOTIF_BINS = [
    (None, None, "all_motifs", "2bp to 50bp motifs"),
    (2, 2, "2bp_motifs", "2bp motifs"),
    (3, 6, "3to6bp_motifs", "3bp to 6bp motifs"),
    (7, 24, "7to24bp_motifs", "7bp to 24bp motifs"),
    (25, 50, "25to50bp_motifs", "25bp to 50bp motifs"),
]


def chrom_class_of_locus_id(locus_id):
    """Classify a LocusId (e.g. "1-591733-591751-A" or "chrX-...") as autosomes / chrX / chrY / other."""
    chrom = str(locus_id).split("-", 1)[0]
    if chrom.lower().startswith("chr"):
        chrom = chrom[3:]
    if chrom == "X":
        return "chrX"
    if chrom == "Y":
        return "chrY"
    if chrom.isdigit() and 1 <= int(chrom) <= 22:
        return "autosomes"
    return "other"


def select_scored_alleles(df):
    """Returns the allele rows that get scored: those with a truth repeat count, at positive loci found in the reference.

    A table without the IsFoundInReference or PositiveOrNegative column is treated as all found / all positive.
    """
    before = len(df)
    df = df[~df["DiffFromRefRepeats: Allele: Truth"].isna()]
    print(f"Filtered out {before - len(df)} out of {before} ({(before - len(df))/max(before, 1):0.1%}) rows with no NumRepeats")
    if "IsFoundInReference" in df.columns:
        df = df[df["IsFoundInReference"]]
    else:
        print("WARNING: IsFoundInReference column not found in input file. Assuming all loci are found in reference...")
    if "PositiveOrNegative" in df.columns:
        df = df[df["PositiveOrNegative"] == "positive"]
    else:
        print("WARNING: PositiveOrNegative column not found in input file. Assuming all loci are positive...")
        df = df.assign(PositiveOrNegative="positive")
    return df


def iter_chrom_and_purity_subsets(df):
    """Yields (chrom_class, purity_name, rows of df) for each CHROM_CLASSES x purity bin combination.

    The unstratified ("all", None, None) purity bin (no ".purity_*" filename token) comes first, so the viewer's default
    "Purity: all" selection resolves to a file, followed by PURITY_BINS. A table without PURITY_COLUMN only gets "all".
    """
    if PURITY_COLUMN in df.columns:
        df = df.assign(**{PURITY_COLUMN: pd.to_numeric(df[PURITY_COLUMN], errors="coerce")})
        purity_bins = [("all", None, None)] + PURITY_BINS
    else:
        print(f"WARNING: '{PURITY_COLUMN}' column not found in input file. Skipping purity stratification...")
        purity_bins = [("all", None, None)]
    chrom_classes = df["LocusId"].apply(chrom_class_of_locus_id)
    for chrom_class in CHROM_CLASSES:
        df_chrom = df if chrom_class == "all" else df[chrom_classes == chrom_class]
        for purity_name, purity_low, purity_high in purity_bins:
            if purity_low is None:
                yield chrom_class, purity_name, df_chrom
            else:
                yield chrom_class, purity_name, df_chrom[
                    (df_chrom[PURITY_COLUMN] >= purity_low) & (df_chrom[PURITY_COLUMN] < purity_high)]


NO_CALL_LABEL = "No Call"
FILTERED_CALL_LABEL = "Filtered"
HOM_REF_LABEL = "Called Hom Ref"
HET_REF_LABEL = "Called Het Ref"
WRONG_DIRECTION_LABEL = "Wrong Direction"
NO_DIFFERENCE_LABEL = "Same"
WITHIN_TOLERANCE_LABEL = "Within ±1"  # not exact, but close enough to count as right in the ±1 repeat score

# The genotype subset (and filename token) of the loci where the sample matches the reference.
HOM_REF_GENOTYPE = "HOMREF"

# Display labels for the plot title and legend (mirror the viewer's TOOL_LABELS in docs/tool_comparison_viewer.html so
# they match the selected tool). Only tools listed here are renamed; others keep their raw name.
TITLE_TOOL_LABELS = {
    "IlluminaEHv5": "Illumina/EHv5 (streaming)",
    "EHv5-bw2-optimized": "bw2/EHv7 (optimized-streaming)",
    "TRGTv5": "TRGT v5",
    "TRGTv6": "TRGT v6 (6.0.0-rc2)",
    "EnsembleTR-EH+HipSTR": "EnsembleTR (EH+HipSTR)",
    "EnsembleTR-EH+HipSTR+GangSTR": "EnsembleTR (EH+HipSTR+GangSTR)",
}

# sequencing_data_type key -> human-readable label for the plot title (mirrors DATA_TYPES in
# docs/tool_comparison_viewer.html). The title appends " data" after the label, so labels omit it to avoid
# "... data data". Falls back to "genome" when --sequencing-data-type isn't passed (backward compatible).
SEQUENCING_DATA_TYPE_LABELS = {
    "illumina": "Illumina Genome",
    "illumina_exome": "Illumina Exome",
    "element": "Element",
    "illumina_rnaseq": "Illumina RNA-seq",
    "pacbio": "PacBio (Sequel II)",
    "pacbio_sprq": "PacBio (SPRQ)",
    "pacbio_sprq_nx": "PacBio (SPRQ-Nx)",
    "ONT": "ONT",
    "pacbio_isoseq": "PacBio Iso-Seq",
    "ultima": "Ultima",
}


def select_motif_sizes(df, min_motif_size, max_motif_size):
    """Returns the rows whose MotifSize is within [min_motif_size, max_motif_size].

    Both bounds None selects the unstratified "all_motifs" bin, which covers 2bp to 50bp motifs (homopolymers and
    motifs over 50bp are left out of it). Otherwise a None bound is not applied.
    """
    if min_motif_size is None and max_motif_size is None:
        min_motif_size, max_motif_size = 2, 50
    if min_motif_size is not None:
        df = df[min_motif_size <= df["MotifSize"]]
    if max_motif_size is not None:
        df = df[df["MotifSize"] <= max_motif_size]
    return df


def select_genotype_subset(df, genotype_subset):
    """Returns the rows in genotype_subset ("all", "HET" or "HOM"), read from the truth genotype in SummaryString.

    "HET" covers both heterozygous kinds: ref/alt (HET) and alt/alt with two different alt alleles (MULTI).
    HOM_REF_GENOTYPE selects the loci where the sample matches the reference. They're only in the tables of
    run_genotyping_tools.py --hom-ref-loci runs, since the other tables contain only variant loci.
    """
    if genotype_subset == "all":
        return df
    if genotype_subset == HOM_REF_GENOTYPE:
        return df[df["IsHomRef: Truth"]]
    if genotype_subset == "HET":
        return df[df["SummaryString"].str.contains(":HET|:MULTI")]
    if genotype_subset == "HOM":
        return df[df["SummaryString"].str.contains(":HOM")]
    raise ValueError(f"Unexpected genotype_subset value: {genotype_subset}")


def hipstr_skips_motif_bin(min_motif_size, max_motif_size):
    """Returns True if a motif size bin lies entirely above 9bp, the largest motif HipSTR supports.

    Both bounds None means the unstratified all_motifs bin (not "no lower limit"), which includes HipSTR's 2-9bp calls.
    """
    return min_motif_size is not None and min_motif_size > 9 and (max_motif_size is None or max_motif_size > 9)

def bin_num_repeats_in_reference(num_repeats):
    """Converts a locus's number of repeats in the reference to its x bin in the HOM_REF_GENOTYPE plots."""
    if num_repeats > 50:
        return "51 or more"
    start = 2 * (max(int(num_repeats) - 1, 0) // 2) + 1
    return f"{start} to {start + 1}"


def bin_num_repeats_wrapper(bin_size=1):
    """Create a function that converts the integer number of STR repeats to a histogram bin"""

    def bin_num_repeats(row):
        num_repeats = row["DiffFromRefRepeats: Allele: Truth"]
        if num_repeats == 0:
            return "0"

        sign = "-" if num_repeats < 0 else "+"
        num_repeats = abs(num_repeats)
        if row["Coverage"] == "exome":
            if 13 <= num_repeats:
                return f"{sign}13 or more"
        else:
            if 21 <= num_repeats <= 25:
                return f"{sign}21 to {sign}25"
            if 26 <= num_repeats <= 30:
                return f"{sign}26 to {sign}30"
            if 31 <= num_repeats:
                return f"{sign}31 or more"

        if bin_size == 1:
            return f"{sign}{int(num_repeats)}"

        start = int((num_repeats - 1)/bin_size) * bin_size
        end = start + bin_size
        return f"{sign}{int(start + 1)} to {sign}{int(end)}"

    return bin_num_repeats


def bin_repeats_vs_truth_wrapper(tool):
    """Create a function that converts the difference between a tool's output allele size (number of STR repeats) and
    the true number of repeats to a histogram bin"""

    def bin_repeats_vs_truth(row):
        num_repeats_diff = row[f"DiffRepeats: Allele: {tool} - Truth"]
        if pd.isna(num_repeats_diff):
            return NO_CALL_LABEL

        num_repeats = int(row[f"NumRepeats: Allele: {tool}"])
        sign = "-" if num_repeats_diff < -1 else ""
        num_repeats_diff = abs(num_repeats_diff)
        if num_repeats_diff == 0:
            return NO_DIFFERENCE_LABEL
        elif (num_repeats_diff <= 1) or (num_repeats > 120 and num_repeats_diff <= 2) or (num_repeats > 240 and num_repeats_diff <= 3) or (num_repeats > 360 and num_repeats_diff <= 4):
            return WITHIN_TOLERANCE_LABEL
        elif num_repeats_diff == 2:
            return f"{sign}{int(num_repeats_diff)}"
        elif 3 <= num_repeats_diff <= 4:
            return f"{sign}3 to {sign}4"
        elif 5 <= num_repeats_diff <= 7:
            return f"{sign}5 to {sign}7"
        elif 8 <= num_repeats_diff <= 20:
            return f"{sign}8 to {sign}20"
        elif num_repeats_diff >= 21:
            return f"{sign}21" + " or more"
        else:
            raise ValueError(f"Unexpected num_repeats_diff: {num_repeats_diff}")

    return bin_repeats_vs_truth


def define_hue_column(df, tool):
    """Adds a new column to the input table which is used to color the plots"""
    df.loc[:, f"DiffRepeats: Allele: {tool} - Truth (bin)"] = df.apply(bin_repeats_vs_truth_wrapper(tool), axis=1)

    df.loc[:, f"DiffRepeats: Allele: {tool} - Truth (bin)"] = np.where(
        (df["DiffFromRefRepeats: Allele: Truth"] != 0) &
        ~df[f"DiffFromRefRepeats: Allele: Truth"].isna() &
        ~df[f"DiffFromRefRepeats: Allele: {tool}"].isna() & (
        df[f"DiffFromRefRepeats: Allele: {tool}"] != 0) & (
            np.sign(df[f"DiffFromRefRepeats: Allele: Truth"]) != np.sign(df[f"DiffFromRefRepeats: Allele: {tool}"])
        ),
        WRONG_DIRECTION_LABEL,
        df[f"DiffRepeats: Allele: {tool} - Truth (bin)"])

    # A reference call paired with a non-reference true allele is a missed variant. Both alleles are compared at the
    # same resolution: in base pairs where the tool allele's exact length is known from the sequence comparison, and
    # by repeat count otherwise, since a size derived from the tool's repeat count can't show a partial-repeat
    # difference from the reference. Only called alleles use the exact length: a genotype the converter dropped (e.g.
    # a TRGT 0/0) can still have an extracted sequence, but stays a No Call here.
    truth_is_non_ref = df["DiffFromRefRepeats: Allele: Truth"] != 0
    tool_is_ref = df[f"IsRef: Allele: {tool}"].eq(True)
    size_diff_column = f"SequenceSizeDiff (bp): Allele: {tool}"
    if size_diff_column in df.columns:
        exact_size_known = df[size_diff_column].notna() & df[f"NumRepeats: Allele: {tool}"].notna()
        truth_size = df["RepeatSize (bp): Allele: Truth"]
        truth_is_non_ref = truth_is_non_ref.where(~exact_size_known, truth_size != df["ReferenceLocusSize (bp)"])
        tool_is_ref = tool_is_ref.where(
            ~exact_size_known, truth_size + df[size_diff_column] == df["ReferenceLocusSize (bp)"])

    df.loc[:, f"DiffRepeats: Allele: {tool} - Truth (bin)"] = np.where(
        truth_is_non_ref & tool_is_ref,
        HET_REF_LABEL,
        df[f"DiffRepeats: Allele: {tool} - Truth (bin)"])

    df.loc[:, f"DiffRepeats: Allele: {tool} - Truth (bin)"] = np.where(
        truth_is_non_ref & tool_is_ref & df[f"IsHomRef: {tool}"].eq(True),
        HOM_REF_LABEL,
        df[f"DiffRepeats: Allele: {tool} - Truth (bin)"])


def format_x_bins(ax, n_lookup=None, heading=None):
    """Rotate the axis' x tick labels and, if n_lookup is given, write each x bin's count above the plot.

    Args:
        ax: the matplotlib axis.
        n_lookup (dict): maps each x tick label to its count.
        heading (str): the label written above the counts.
    """
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, horizontalalignment="right", rotation_mode="anchor",
                       fontsize=11)
    ax.set_yticklabels(ax.get_yticklabels(), fontsize=12)
    if n_lookup is None:
        return
    for xtick, text in zip(ax.get_xticks(), ax.get_xticklabels()):
        n_for_bin = n_lookup.get(text.get_text())
        if n_for_bin:
            ax.text(xtick, 1.018, f"{n_for_bin:,d}", ha="left", va="bottom", color="#777777", fontsize=12,
                    rotation=45, transform=ax.get_xaxis_transform())
    ax.text(0, 1.15, heading, ha="left", va="bottom", color="#777777", fontsize=12, transform=ax.transAxes)


def plot_empty_image(figure_title, message, width, height):
    fig, ax = plt.subplots(1, 1, figsize=(width, height))
    fig.suptitle(figure_title, fontsize=17)
    ax.axis('off')
    ax.text(0.5, 0.5, message, ha='center', va='center', fontsize=17,
            bbox={"facecolor": "none", "edgecolor": "black", "linestyle": "dashed"})


def plot_accuracy_by_allele_size(
    df,
    args,
    x_column,
    x_label,
    hue_column,
    hue_order=None,
    tool_name=None,
    palette=None,
    figure_title=None,
):

    fig, axes = plt.subplots(1, 2, figsize=(args.width, args.height))

    if figure_title:
        fig.suptitle(figure_title, fontsize=17)

    for i, ax in enumerate(axes):
        ax.xaxis.labelpad = ax.yaxis.labelpad = 15

        ax.set_xlabel(x_label, fontsize=14)
        if i == 0:
            ax.spines.right.set_visible(False)
            ax.spines.top.set_visible(False)
            ax.set_ylabel("Number of Alleles", fontsize=14)
        else:
            ax.set_ylabel("Fraction of Alleles", fontsize=14)

        sns.histplot(
            df,
            x=x_column,
            hue=hue_column,
            hue_order=hue_order,
            binwidth=1,
            palette=palette,
            multiple="stack" if i == 0 else "fill",
            stat="count" if i == 0 else "proportion",
            discrete=True,
            legend=i == 0,
            ax=axes[i])

        fig.tight_layout()
        if i == 1:
            format_x_bins(ax, dict(df.groupby(x_column).size()), "Alleles Per Bin")
        else:
            format_x_bins(ax)

    if tool_name:
        l = axes[0].get_legend()
        l.set_title(f"{tool_name} Call\nvs\nTrue Allele Size\n")
        axes[0].get_legend().get_title().set_horizontalalignment('center')
        axes[0].get_legend().set_frame_on(False)
    else:
        axes[0].get_legend().set_title(f"")

    fig.tight_layout()


def hue_sorter(value):
    """Defines the sort order of colors in the plot_distribution_by_allele_size plot"""
    if value == FILTERED_CALL_LABEL:
        return -2500
    elif value == NO_CALL_LABEL:
        return -2000
    elif value == HOM_REF_LABEL:
        return -1500
    elif value == HET_REF_LABEL:
        return -1000
    elif value == WRONG_DIRECTION_LABEL:
        return -500
    elif value == NO_DIFFERENCE_LABEL:
        return 0
    elif value == WITHIN_TOLERANCE_LABEL:
        return 1
    else:
        return int(float(value.split(" ")[0]))


def generate_all_plots(df, args, plot_counter=0):
    start_with_plot_i = args.start_with_plot_i
    if start_with_plot_i is None or start_with_plot_i < 0:
        start_with_plot_i = 0

    max_plots = args.n
    if max_plots is None:
        max_plots = 10**9

    # only plot tools whose per-allele diff column is present, so a default (no --tool) run doesn't KeyError on a
    # table that lacks some tools' columns (the --only-print path runs on an empty df and never touches the columns,
    # so it counts the full default list)
    if args.tool:
        tools_to_plot = [args.tool]
    elif args.only_print_total_number_of_plots:
        tools_to_plot = DEFAULT_TOOLS
    else:
        tools_to_plot = [t for t in DEFAULT_TOOLS if f"DiffRepeats: Allele: {t} - Truth (bin)" in df.columns]
    for tool in tools_to_plot:
        for q_threshold in [0, 0.1, 0.5, 0.9] if args.q_threshold is None else [args.q_threshold]:
            if q_threshold > 0 and not args.only_print_total_number_of_plots and tool != "constrain":
                df2 = df.copy()
                q_column = f"Q: Allele: {tool}" if tool in EH_TOOLS else f"Q: {tool}"
                df2.loc[df2[q_column] < q_threshold, f"DiffRepeats: Allele: {tool} - Truth (bin)"] = FILTERED_CALL_LABEL
            else:
                df2 = df

            for coverage in ["40x", "30x", "20x", "10x", "exome"] if not args.coverage else [args.coverage]:
                if not args.only_print_total_number_of_plots:
                    df3 = df2[(df2["Coverage"] == coverage)]
                else:
                    df3 = df2

                if coverage == "exome" and not args.only_print_total_number_of_plots:
                    if "GeneRegionFromGencode_V42" in df3.columns:
                        df3 = df3[~df3["GeneRegionFromGencode_V42"].isin({"intergenic", "intron", "promoter"})]
                    else:
                        print("WARNING: GeneRegionFromGencode_V42 column not found in input file. Skipping the exome "
                              "gene-region filter...")

                if args.min_motif_size is None and args.max_motif_size is None:
                    motif_bins = DEFAULT_MOTIF_BINS[:1] if args.all_motifs_only else DEFAULT_MOTIF_BINS
                else:
                    motif_bins = [(args.min_motif_size, args.max_motif_size,
                                   f"{args.min_motif_size}to{args.max_motif_size}bp_motifs",
                                   f"{args.min_motif_size}bp to {args.max_motif_size}bp motifs")]
                for min_motif_size, max_motif_size, motif_filename_token, motif_description in motif_bins:
                    if not args.only_print_total_number_of_plots:
                        df4 = select_motif_sizes(df3, min_motif_size, max_motif_size)
                    else:
                        df4 = df3

                    for genotype_subset in ["all", "HET", "HOM"] if not args.genotype else [args.genotype]:
                        if not args.only_print_total_number_of_plots:
                            df5 = select_genotype_subset(df4, genotype_subset)
                        else:
                            df5 = df4

                        if args.hide_no_call_loci:
                            no_call_variants = [True]
                        elif args.show_no_call_loci:
                            no_call_variants = [False]
                        else:
                            no_call_variants = [False, True]
                        for only_loci_with_calls_by_this_tool in no_call_variants:
                            if only_loci_with_calls_by_this_tool and not args.only_print_total_number_of_plots:
                                df7 = df5[df5[f"DiffRepeats: Allele: {tool} - Truth (bin)"] != NO_CALL_LABEL]
                            else:
                                df7 = df5

                            for exclude_filtered_loci in [False, True] if q_threshold > 0 else [False]:
                                if exclude_filtered_loci and not args.only_print_total_number_of_plots:
                                    df_plot = df7[df7[f"DiffRepeats: Allele: {tool} - Truth (bin)"] != FILTERED_CALL_LABEL]
                                else:
                                    df_plot = df7

                                if plot_counter < start_with_plot_i or args.only_print_total_number_of_plots:
                                    plot_counter += 1
                                    continue

                                print("-"*100)

                                figure_title_line1 = ""
                                figure_title_line2 = ""

                                filter_description = [motif_description]
                                output_image_filename = f"tool_accuracy_by_true_allele_size.{motif_filename_token}"

                                if genotype_subset == "all":
                                    output_image_filename += ".all_genotypes"
                                elif genotype_subset == "HET":
                                    filter_description.append("HET")
                                    output_image_filename += ".HET"
                                elif genotype_subset == "HOM":
                                    filter_description.append(f"HOM")
                                    output_image_filename += ".HOM"
                                elif genotype_subset == HOM_REF_GENOTYPE:
                                    filter_description.append("homozygous reference")
                                    output_image_filename += f".{HOM_REF_GENOTYPE}"
                                else:
                                    raise ValueError(f"Unexpected genotype_subset value: {genotype_subset}")

                                output_image_filename += f".{coverage}"

                                purity_name = getattr(args, "purity_name", "all")
                                if purity_name and purity_name != "all":
                                    filter_description.append(f"purity {purity_name.replace('_', ' ')}")
                                    output_image_filename += f".purity_{purity_name}"

                                chrom_class_name = getattr(args, "chrom_class_name", "all")
                                if chrom_class_name and chrom_class_name != "all":
                                    filter_description.append(chrom_class_name)
                                    output_image_filename += f".{chrom_class_name}"

                                if only_loci_with_calls_by_this_tool:
                                    filter_description.append(f"exclude no-call loci")
                                    output_image_filename += f".exclude_no_call_loci"

                                if exclude_filtered_loci:
                                    filter_description.append(f"exclude filtered loci")
                                    output_image_filename += f".exclude_filtered_loci"

                                if q_threshold > 0:
                                    filter_description.append(f"Q ≥ {q_threshold}")
                                    output_image_filename += f".Q{int(100*q_threshold)}"

                                output_image_filename += f".{tool}"

                                data_type_label = SEQUENCING_DATA_TYPE_LABELS.get(
                                    getattr(args, "sequencing_data_type", None), "genome")
                                coverage_label = f"exome data" if coverage == "exome" else f"{coverage} {data_type_label} data"

                                # skip_condition1: HipSTR doesn't support motifs larger than 9bp
                                skip_condition1 = tool == "HipSTR" and hipstr_skips_motif_bin(min_motif_size, max_motif_size)
                                # skip_condition2: not enough alleles to draw a histogram
                                skip_condition2 = len(df_plot) < 10

                                n_locus_ids = len(set(df_plot.LocusId))
                                if skip_condition1 or skip_condition2:
                                    if skip_condition1:
                                        message = "HipSTR doesn't support motif sizes larger than 9bp"
                                    elif skip_condition2:
                                        message = "Not enough alleles to create plot"

                                    figure_title_line1 += f"{tool} {coverage_label}"
                                    figure_title_line2 += f"{n_locus_ids:,d} loci ("+", ".join(filter_description)+")"
                                    print(figure_title_line1)
                                    print(figure_title_line2)
                                    print(f"Skipping..  {message}")
                                    plot_empty_image(figure_title_line1 + "\n\n" + figure_title_line2, message, args.width, args.height)
                                else:
                                    print(f"Generating plot #{plot_counter}")
                                    # the two green bins: NO_DIFFERENCE_LABEL counts alleles with exactly the true
                                    # repeat count, and WITHIN_TOLERANCE_LABEL those within 1 repeat of it (within 2
                                    # to 4 repeats for alleles over 120 repeats, see bin_repeats_vs_truth). Reference
                                    # calls paired with a non-reference true allele are in neither, since
                                    # define_hue_column labels them Called Het Ref / Called Hom Ref instead
                                    hue_column = f"DiffRepeats: Allele: {tool} - Truth (bin)"
                                    num_exact = sum(df_plot[hue_column] == NO_DIFFERENCE_LABEL)
                                    num_alleles_within_1_repeat = num_exact + sum(df_plot[hue_column] == WITHIN_TOLERANCE_LABEL)
                                    hue_values = set(df_plot[hue_column])

                                    figure_title_line1 += (
                                        f"{TITLE_TOOL_LABELS.get(tool, tool)} got {num_exact:,d} out of {len(df_plot):,d} alleles "
                                        f"({100*num_exact/len(df_plot):0.1f}%) exactly right and {num_alleles_within_1_repeat:,d} "
                                        f"({100*num_alleles_within_1_repeat/len(df_plot):0.1f}%) within ±1 repeat of the truth in {coverage_label}")
                                    figure_title_line2 += f"Showing results for {n_locus_ids:,d} loci (" + ", ".join(filter_description) + ")"
                                    if genotype_subset == HOM_REF_GENOTYPE:
                                        # per locus, since a false HET call gets one of its two alleles right
                                        df_called = df_plot[df_plot[hue_column] != NO_CALL_LABEL]
                                        num_called_loci = df_called["LocusId"].nunique()
                                        num_false_calls = df_called.loc[df_called[hue_column] != NO_DIFFERENCE_LABEL, "LocusId"].nunique()
                                        if num_called_loci > 0:
                                            figure_title_line2 += (
                                                f". False calls: {num_false_calls:,d} out of {num_called_loci:,d} called loci "
                                                f"({100*num_false_calls/num_called_loci:0.2f}%)")

                                    print(figure_title_line1)
                                    print(figure_title_line2)
                                    print(f"Plotting {len(df_plot):,d} out of {len(df):,d} rows")
                                    print("Hue values:", sorted(hue_values, key=hue_sorter))

                                    palette = []
                                    if FILTERED_CALL_LABEL in hue_values:
                                        palette.append("#f5f5f5")
                                    if NO_CALL_LABEL in hue_values:
                                        palette.append("#c5c5c5")
                                    if HOM_REF_LABEL in hue_values:
                                        palette.append("#C9342A")
                                    if HET_REF_LABEL in hue_values:
                                        palette.append("#734B4B")
                                    if WRONG_DIRECTION_LABEL in hue_values:
                                        palette.append("#99FFEF")

                                    n_blue_colors = sum(1 for h in hue_values if h.startswith("-"))
                                    if n_blue_colors > 0:
                                        palette += list(sns.color_palette("Blues_r", n_colors=n_blue_colors))
                                    if NO_DIFFERENCE_LABEL in hue_values:
                                        palette += [GREEN_COLOR]
                                    if WITHIN_TOLERANCE_LABEL in hue_values:
                                        palette += [LIGHT_GREEN_COLOR]
                                    n_orange_colors = len(hue_values) - len(palette)
                                    if n_orange_colors > 0:
                                        palette += list(sns.color_palette("Oranges_r", n_colors=n_orange_colors)[::-1])

                                    plot_accuracy_by_allele_size(
                                        df_plot,
                                        args,
                                        # every true allele at a hom-ref locus is 0 repeats from the reference
                                        x_column="NumRepeatsInReference (bin)" if genotype_subset == HOM_REF_GENOTYPE
                                            else "DiffFromRefRepeats: Allele: Truth (bin)",
                                        x_label="Number of Repeats in Reference Genome" if genotype_subset == HOM_REF_GENOTYPE
                                            else "True Allele Size Minus Number of Repeats in Reference Genome",
                                        hue_column=hue_column,
                                        hue_order=sorted(hue_values, key=hue_sorter),
                                        tool_name=TITLE_TOOL_LABELS.get(tool, tool),
                                        palette=palette,
                                        figure_title=figure_title_line1 + "\n\n" + figure_title_line2 if args.show_title else None
                                    )

                                # a placeholder image also consumes a plot index, as the --only-print path counts it at
                                # the top of the loop; otherwise real runs and the count path disagree and parallel
                                # --start-with-plot-i shards overlap.
                                output_path = os.path.join(args.output_dir, f"{output_image_filename}.{args.image_type}")
                                # tight, so a long title line (many filters) widens the image instead of being clipped
                                plt.savefig(output_path, dpi=300, bbox_inches="tight")
                                print(f"Saved plot #{plot_counter}: {output_path}")
                                plt.close()

                                plot_counter += 1
                                if plot_counter >= start_with_plot_i + max_plots:
                                    print(f"Exiting after generating {plot_counter-start_with_plot_i} plot(s)")
                                    return plot_counter

    if args.only_print_total_number_of_plots:
        print(f"Plots per purity bin: {plot_counter:,d}")

    return plot_counter


def count_plots_per_purity_bin(q_threshold=None):
    """Number of plots generate_all_plots emits for a single purity bin.

    Counts every (tool x q-threshold x coverage x motif-size x genotype x ...) combination over all DEFAULT_TOOLS,
    matching the --only-print-total-number-of-plots logic. figures_pipeline.py uses this (x (len(PURITY_BINS) + 1) x
    len(CHROM_CLASSES), for the unstratified purity bin and the chromosome classes) to size
    its shard range so the range scales with DEFAULT_TOOLS instead of a hard-coded literal. Pass the same q_threshold
    the real run uses so the counts match (q_threshold=None counts the default [0, 0.1, 0.5, 0.9] set).

    Args:
        q_threshold (float): the --q-threshold value the real run uses, or None for the default set.

    Returns:
        int: plots per purity bin (an upper bound, since the real run skips tools absent from the input table).
    """
    args = argparse.Namespace(
        start_with_plot_i=None, n=None, tool=None, q_threshold=q_threshold, coverage=None,
        min_motif_size=None, max_motif_size=None, genotype=None, hide_no_call_loci=False, show_no_call_loci=False,
        all_motifs_only=False, only_print_total_number_of_plots=True, purity_name="all")
    return generate_all_plots(pd.DataFrame(), args)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--start-with-plot-i", type=int, help="If specified, start with this plot number")
    p.add_argument("-n", type=int, help="If specified, only generate this many plots")
    p.add_argument("--width", default=20, type=float)
    p.add_argument("--height", default=9, type=float)
    p.add_argument("--image-type", default="svg", choices=["svg", "png"], help="Image type to generate")
    p.add_argument("--show-title", action="store_true", help="Show plot title")

    p.add_argument("--output-dir", default=".")
    p.add_argument("--verbose", action="store_true", help="Print additional info")
    p.add_argument("--only-print-total-number-of-plots", action="store_true", help="Don't generate any plots. Only "
                   "print the total number of plots that would be generated.")

    g = p.add_argument_group("Filters")
    g.add_argument("--tool", choices={
        "IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized", "GangSTR", "HipSTR",
        "constrain", "TRGTv5", "TRGTv6", "LongTR", "inquiSTR", "vamos", "ATaRVa",
        "EnsembleTR-EH+HipSTR", "EnsembleTR-EH+HipSTR+GangSTR"},
        help="Plot only this tool")
    g.add_argument("--q-threshold", type=float, help="Plot only this Q threshold")
    g.add_argument("--coverage", help="Plot only this coverage (example: \"20x\" or \"exome\")")
    p.add_argument("--sequencing-data-type", choices=sorted(SEQUENCING_DATA_TYPE_LABELS),
                   help="Sequencing data type, used to label the plot title (example: \"illumina\" -> "
                   "\"Illumina Genome\"). Defaults to \"genome\" in the title when not given.")
    g.add_argument("--min-motif-size", type=int, help="Min motif size")
    g.add_argument("--max-motif-size", type=int, help="Max motif size")
    g.add_argument("--all-motifs-only", action="store_true", help="In default mode (no --min/--max-motif-size), "
                   "generate only the all_motifs plot and skip the 2bp/3-6bp/7-24bp/25+bp coarse-motif bins (whose "
                   "filename tokens the v2 tool comparison viewer doesn't use)")
    g.add_argument("--only-pure-repeats", action="store_true",
                   help="Plot only loci that are pure repeats (IsPureRepeat == True)")
    g.add_argument("--genotype", choices=["all", "HET", "HOM", HOM_REF_GENOTYPE], help="Plot only this genotype. "
                   f"{HOM_REF_GENOTYPE} plots the loci where the sample matches the reference, by reference allele size.")
    g2 = g.add_mutually_exclusive_group()
    g2.add_argument("--show-no-call-loci", action="store_true", help="Show loci with no call")
    g2.add_argument("--hide-no-call-loci", action="store_true", help="Hide loci with no call")

    p.add_argument("combined_tool_results_tsv", nargs="?", default="../tool_comparison/combined.results.alleles.tsv.gz")
    args = p.parse_args()

    # print command line args from argparse
    print("Command line args:")
    for arg in vars(args):
        print(f"{arg}: {getattr(args, arg)}")

    if args.only_print_total_number_of_plots:
        # an actual run regenerates the full plot set once per purity bin (see the purity loop below), so the
        # real total is the per-bin count x num_purity_bins. The empty df can't reveal whether the input has a
        # purity column, so this assumes purity stratification is on (the v2 default): the unstratified "all" bin
        # plus the explicit PURITY_BINS.
        num_purity_bins = len(PURITY_BINS) + 1
        df = pd.DataFrame()
        plots_per_purity_bin = generate_all_plots(df, args)
        print(f"Total: {plots_per_purity_bin * num_purity_bins * len(CHROM_CLASSES):,d} plots "
              f"({plots_per_purity_bin:,d} per purity bin x {num_purity_bins} purity bins x {len(CHROM_CLASSES)} "
              f"chrom classes)")
        return

    print(f"Loading {args.combined_tool_results_tsv}")
    df = select_scored_alleles(pd.read_table(args.combined_tool_results_tsv))

    if args.only_pure_repeats:
        if "IsPureRepeat" in df.columns:
            before = len(df)
            df = df[df["IsPureRepeat"]]
            print(f"Filtered to {len(df):,d} of {before:,d} pure-repeat allele rows")
        else:
            print("WARNING: --only-pure-repeats set but IsPureRepeat column not found; skipping pure-repeat filter")

    if "Coverage" not in df.columns:
        df["Coverage"] = args.coverage
    if f"Q: {args.tool}" not in df.columns:
        df[f"Q: {args.tool}"] = 1

    if args.verbose:
        print("Num loci:")
        print(df.groupby(["PositiveOrNegative", "Coverage", "IsPureRepeat"]).count().LocusId/2)

    print("Computing additional columns...")
    df.loc[:, "DiffFromRefRepeats: Allele: Truth (bin)"] = df.apply(bin_num_repeats_wrapper(bin_size=2), axis=1)
    # only process tools whose per-allele diff column is present (a default no-tool run on a table missing some
    # tools' columns would otherwise KeyError)
    tools_to_process = [args.tool] if args.tool else [
        t for t in DEFAULT_TOOLS if f"DiffRepeats: Allele: {t} - Truth" in df.columns]
    for tool in tools_to_process:
        define_hue_column(df, tool)

    # the plots order their x bins by first appearance
    if args.genotype == HOM_REF_GENOTYPE:
        df["NumRepeatsInReference (bin)"] = df["NumRepeatsInReference"].apply(bin_num_repeats_in_reference)
        df = df.sort_values("NumRepeatsInReference")
    else:
        df = df.sort_values("DiffFromRefRepeats: Allele: Truth")

    print(f"Generating {str(args.n) + ' ' if args.n else ''}plots",
          f"starting with plot #{args.start_with_plot_i}" if args.start_with_plot_i else "")
    # thread plot_counter across purity bins so --start-with-plot-i / -n shard over all bins combined (one global plot
    # index), rather than restarting the count for every bin
    start_i = args.start_with_plot_i if args.start_with_plot_i and args.start_with_plot_i > 0 else 0
    plot_limit = start_i + (args.n if args.n is not None else 10**9)
    plot_counter = 0
    for chrom_class, purity_name, df_purity in iter_chrom_and_purity_subsets(df):
        if plot_counter >= plot_limit:
            break
        args.chrom_class_name = chrom_class
        args.purity_name = purity_name
        print(f"Chrom '{chrom_class}', purity bin '{purity_name}': {len(df_purity):,d} of {len(df):,d} allele rows")
        plot_counter = generate_all_plots(df_purity, args, plot_counter=plot_counter)

    print(f"Done")


if __name__ == "__main__":
    main()
