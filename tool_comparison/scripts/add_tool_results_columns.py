import argparse
import os
import pandas as pd
from pprint import pprint
import re

TOOL_DF_COLUMNS_TO_KEEP = [
    "LocusId",
    "Coverage",
    "Motif",
    "MotifSize",
    "Genotype",
    "GenotypeConfidenceInterval",

    "IsHomRef",
    "IsRef: Allele 1",
    "IsRef: Allele 2",

    "NumRepeats: Allele 1",
    "RepeatSize (bp): Allele 1",
    "CI start: Allele 1",
    "CI end: Allele 1",
    "CI size: Allele 1",
    "NumRepeats: Allele 2",
    "RepeatSize (bp): Allele 2",
    "CI start: Allele 2",
    "CI end: Allele 2",
    "CI size: Allele 2",

    "DiffFromRefRepeats: Allele 1",
    "DiffFromRefRepeats: Allele 2",
    "DiffFromRefSize (bp): Allele 1",
    "DiffFromRefSize (bp): Allele 2",
]

EH_AND_GANGSTR_COLUMNS = [
    "NumReadsTotal",
    "NumSpanningReads",
    "NumFlankingReads",
    "NumInrepeatReads",
    "FractionOfReadsThatSupportsGenotype: Allele 1",
    "FractionOfReadsThatSupportsGenotype: Allele 2",
    "NumReadsTotalThatSupportGenotype: Allele 1",
    "NumReadsTotalThatSupportGenotype: Allele 2",
    "NumSpanningReadsThatSupportGenotype: Allele 1",
    "NumSpanningReadsThatSupportGenotype: Allele 2",
]

MERGE_KEY_COLUMNS = ["LocusId", "Motif", "MotifSize"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--verbose", action="store_true",
                   help="Whether to print additional info about input and output columns.")
    p.add_argument("--tool", choices={
        "IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized", "GangSTR", "HipSTR",
        "constrain", "TRGTv5", "TRGTv6", "LongTR", "inquiSTR", "vamos", "ATaRVa",
        "EnsembleTR-EH+HipSTR", "EnsembleTR-EH+HipSTR+GangSTR"}, required=True,
        help="Which tool's results are in the input tsv file")
    p.add_argument("--output-tsv", help="Output path of combined tsv file")
    p.add_argument("tool_results_tsv", help="Path of the tool results combined tsv file.")
    p.add_argument("truth_set_or_negative_loci_tsv", help="Path of the truth set or negative_loci tsv")

    args = p.parse_args()
    
    for path in args.tool_results_tsv, args.truth_set_or_negative_loci_tsv:
        if path and not os.path.isfile(path):
            p.error(f"{path} not found")

    return args


def main():
    args = parse_args()

    tool_df_columns_to_keep = list(TOOL_DF_COLUMNS_TO_KEEP)
    if args.tool in ("IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized"):
        tool_df_columns_to_keep += EH_AND_GANGSTR_COLUMNS
        tool_df_columns_to_keep += ["Q: Allele 1", "Q: Allele 2", "NumAllelesSupportedTotal"]
    elif args.tool == "GangSTR":
        tool_df_columns_to_keep += EH_AND_GANGSTR_COLUMNS
        tool_df_columns_to_keep += ["Q"]
    elif args.tool in ("EnsembleTR-EH+HipSTR", "EnsembleTR-EH+HipSTR+GangSTR"):
        # EnsembleTR json (from convert_ensembletr_vcf_to_expansion_hunter_json) carries only the consensus genotype
        # plus a single per-locus SCORE surfaced as Q by combine_str_json_to_tsv --include-extra-ensembletr-fields; it
        # has no per-read or per-allele-Q columns, so keep only Q.
        tool_df_columns_to_keep += ["Q"]
    elif args.tool == "HipSTR":
        tool_df_columns_to_keep += ["Q", "DP", "AB", "FS", "DFLANKINDEL", "DSTUTTER"]
    elif args.tool == "constrain":
        tool_df_columns_to_keep += []
    elif args.tool == "LongTR":
        tool_df_columns_to_keep += ["Q", "DP", "DFLANKINDEL"]
    elif args.tool in ("TRGTv5", "TRGTv6"):
        tool_df_columns_to_keep += []
    elif args.tool == "inquiSTR":
        tool_df_columns_to_keep += []
    elif args.tool == "vamos":
        tool_df_columns_to_keep += []
    elif args.tool == "ATaRVa":
        tool_df_columns_to_keep += []
    else:
        raise ValueError(f"Unexpected tool: {args.tool}")
    
    truth_set_df = pd.read_table(args.truth_set_or_negative_loci_tsv)
    print(f"Read {len(truth_set_df):,d} rows from {args.truth_set_or_negative_loci_tsv} with {len(truth_set_df.columns):,d} columns:")
    print(", ".join(truth_set_df.columns))
    try:
        tool_df = pd.read_table(args.tool_results_tsv)
    except pd.errors.EmptyDataError:
        # The tool genotyped nothing (e.g. HipSTR/EH on single-end ultima reads, or LongTR on ONT before
        # the --min-mean-qual fix), so the combined variants table is empty. Treat it as zero tool calls.
        tool_df = pd.DataFrame()
    print(f"Read {len(tool_df):,d} rows from {args.tool_results_tsv} with {len(tool_df.columns):,d} columns:")
    print(", ".join(tool_df.columns))

    if len(tool_df) > 0:
        tool_df.rename(columns={
            "RepeatUnit": "Motif",
            "RepeatUnitLength": "MotifSize",
            "Repeat Size (bp): Allele 1": "RepeatSize (bp): Allele 1",
            "Repeat Size (bp): Allele 2": "RepeatSize (bp): Allele 2",
            "Num Repeats: Allele 1": "NumRepeats: Allele 1",
            "Num Repeats: Allele 2": "NumRepeats: Allele 2",
        }, inplace=True)

        if "Locus" in tool_df.columns:
            tool_df.rename(columns={
                "Locus": "ReferenceRegion",
                "NumRepeatsShortAllele": "NumRepeats: Allele 1",
                "NumRepeatsLongAllele": "NumRepeats: Allele 2",
                "RepeatSizeShortAllele (bp)": "RepeatSize (bp): Allele 1",
                "RepeatSizeLongAllele (bp)": "RepeatSize (bp): Allele 2",
            }, inplace=True)

        tool_df.loc[:, "ReferenceRegion"] = tool_df["ReferenceRegion"].str.replace("^chr", "", regex=True)
        tool_df.loc[:, "LocusId"] = tool_df["LocusId"].str.replace("^chr", "", regex=True)
        def split_reference_region(row):
            result = re.split("[:-]", row["ReferenceRegion"])
            if len(result) != 3:
                raise ValueError(f"Unexpected ReferenceRegion: " + str(row["ReferenceRegion"]))
            return result

        tool_df[["Chrom", "Start0Based", "End1Based"]] = tool_df.apply(split_reference_region, axis=1, result_type="expand")
        tool_df.loc[:, "Start0Based"] = tool_df["Start0Based"].astype(int)
        tool_df.loc[:, "End1Based"] = tool_df["End1Based"].astype(int)

        tool_df.loc[:, "LocusSize (bp)"] = tool_df["End1Based"] - tool_df["Start0Based"]
        tool_df.loc[:, "NumRepeatsInReference"] = (tool_df["LocusSize (bp)"]/tool_df["MotifSize"]).astype(int)

        # Haploid calls (male chrX/chrY outside the PAR) have only Allele 1 set and Allele 2 == NaN. The truth set
        # represents these HEMI loci as a duplicated diploid genotype (short allele == long allele), so mirror that here by
        # copying Allele 1 into the missing Allele 2 at the loci the truth set classifies as HEMI (the v1 truth set
        # format has no HEMI class). Elsewhere a single-allele call (e.g. inquiSTR when one haplotype has no usable
        # reads) is a partial diploid call, and its missing Allele 2 stays a no-call.
        hemi_locus_ids = set(truth_set_df.loc[truth_set_df["HET_or_HOM_or_HEMI_or_MULTI"] == "HEMI", "LocusId"]) \
            if "HET_or_HOM_or_HEMI_or_MULTI" in truth_set_df.columns else set()
        haploid_mask = (tool_df["LocusId"].isin(hemi_locus_ids)
                        & tool_df["NumRepeats: Allele 1"].notna() & tool_df["NumRepeats: Allele 2"].isna())
        for allele_1_column in ("NumRepeats: Allele 1", "RepeatSize (bp): Allele 1",
                                "CI start: Allele 1", "CI end: Allele 1", "CI size: Allele 1"):
            allele_2_column = allele_1_column.replace("Allele 1", "Allele 2")
            if allele_1_column in tool_df.columns and allele_2_column in tool_df.columns:
                tool_df.loc[haploid_mask, allele_2_column] = tool_df.loc[haploid_mask, allele_1_column]

        tool_df.loc[:, "DiffFromRefRepeats: Allele 1"] = tool_df["NumRepeats: Allele 1"] - tool_df["NumRepeatsInReference"]
        tool_df.loc[:, "DiffFromRefRepeats: Allele 2"] = tool_df["NumRepeats: Allele 2"] - tool_df["NumRepeatsInReference"]
        tool_df.loc[:, "DiffFromRefSize (bp): Allele 1"] = tool_df["DiffFromRefRepeats: Allele 1"] * tool_df["MotifSize"]
        tool_df.loc[:, "DiffFromRefSize (bp): Allele 2"] = tool_df["DiffFromRefRepeats: Allele 2"] * tool_df["MotifSize"]
        # Use the tool/truth-set-reported base-pair size when present (it can be a non-integer multiple of the motif for
        # partial-repeat VNTRs); only derive it from NumRepeats * MotifSize where the reported size is missing, then fall
        # back to the reference size for fully-missing alleles. Overwriting unconditionally would force every size to an
        # integer motif multiple.
        for allele in ("Allele 1", "Allele 2"):
            if f"RepeatSize (bp): {allele}" not in tool_df.columns:
                tool_df[f"RepeatSize (bp): {allele}"] = float("nan")
            # A size derived from the repeat count is always a whole number of motifs, so it never equals the size of a
            # partial-repeat reference. Those alleles are compared to the reference by repeat count instead (both are
            # whole repeats), and reported sizes by base pairs, without truncating to int. A missing allele is never
            # a reference call, even though its size is filled with the reference size.
            size_is_reported = tool_df[f"RepeatSize (bp): {allele}"].notna()
            size_is_derived = ~size_is_reported & tool_df[f"NumRepeats: {allele}"].notna()
            tool_df[f"RepeatSize (bp): {allele}"] = tool_df[f"RepeatSize (bp): {allele}"].fillna(
                tool_df[f"NumRepeats: {allele}"] * tool_df["MotifSize"])
            tool_df[f"RepeatSize (bp): {allele}"] = tool_df[f"RepeatSize (bp): {allele}"].fillna(
                tool_df["NumRepeatsInReference"] * tool_df["MotifSize"])
            tool_df.loc[:, f"IsRef: {allele}"] = (
                (size_is_derived & (tool_df[f"NumRepeats: {allele}"] == tool_df["NumRepeatsInReference"]))
                | (size_is_reported & (tool_df["LocusSize (bp)"] == tool_df[f"RepeatSize (bp): {allele}"])))
        tool_df.loc[:, "IsHomRef"] = tool_df["IsRef: Allele 1"] & tool_df["IsRef: Allele 2"]

        if args.verbose:
            print("="*100)
            for column in sorted(tool_df.columns):
                is_nan_count = sum(pd.isna(tool_df[column]))
                print(f"\t{is_nan_count:7,d} of {len(tool_df):,d} ({100*is_nan_count/len(tool_df):5.1f}%) NaN values in {column}")

            print("="*100)
            print("set(truth_set_df.columns) & set(tool_df.columns)")
            pprint(sorted(set(truth_set_df.columns) & set(tool_df.columns)))
            print("="*100)
            print("set(truth_set_df.columns) - set(tool_df.columns)")
            pprint(sorted(set(truth_set_df.columns) - set(tool_df.columns)))
            print("="*100)
            print("set(tool_df.columns) - set(truth_set_df.columns)")
            pprint(sorted(set(tool_df.columns) - set(truth_set_df.columns)))
            print("="*100)
            print("set(tool_df.columns) - set(columns to keep)")
            pprint(sorted(set(tool_df.columns) - set(tool_df_columns_to_keep)))
    else:
        print(f"{args.tool} produced 0 genotyped loci; marking every truth-set locus as a No Call.")
        tool_df = pd.DataFrame(columns=tool_df_columns_to_keep)

    tool_df = tool_df[tool_df_columns_to_keep]
    for tool_column in set(tool_df.columns) - set(truth_set_df.columns):
        tool_df.rename(columns={tool_column: f"{tool_column}: {args.tool}"}, inplace=True)

    df_merged = pd.merge(
        truth_set_df,
        tool_df,
        how="left",
        on=MERGE_KEY_COLUMNS,
        suffixes=(f": Truth", f": {args.tool}"))

    # RepeatPurity columns only exist in the truth set, so the merge above doesn't add a ": Truth" suffix to them.
    # Rename them here so that write_alleles_table() melts them into "RepeatPurity: Allele: Truth".
    df_merged.rename(columns={
        "RepeatPurity: Allele 1": "RepeatPurity: Allele 1: Truth",
        "RepeatPurity: Allele 2": "RepeatPurity: Allele 2: Truth",
    }, inplace=True)

    if len(df_merged) > len(truth_set_df):
        raise ValueError(f"Merged table has {len(df_merged) - len(truth_set_df):,d} more rows than the truth set, which has {len(truth_set_df)} rows after merging on {MERGE_KEY_COLUMNS}.")
    elif len(df_merged) == len(truth_set_df):
        print(f"Merged table has the same number of rows ({len(truth_set_df):,d}) as the truth set.")
    else:
        raise ValueError("Merged table has fewer rows than the results table.")

    # A partial diploid call has a single allele with no short/long order, so move it to the slot of the truth allele
    # it's closest to (keeping Allele 1 on a tie) by swapping the tool's two sets of per-allele columns.
    tool_allele_1 = df_merged[f"NumRepeats: Allele 1: {args.tool}"]
    move_to_allele_2 = (
        tool_allele_1.notna() & df_merged[f"NumRepeats: Allele 2: {args.tool}"].isna()
        & ((tool_allele_1 - df_merged["NumRepeats: Allele 2: Truth"]).abs()
           < (tool_allele_1 - df_merged["NumRepeats: Allele 1: Truth"]).abs()))
    for allele_1_column in [c for c in df_merged.columns if c.endswith(f": Allele 1: {args.tool}")]:
        allele_2_column = allele_1_column.replace(": Allele 1: ", ": Allele 2: ")
        df_merged.loc[move_to_allele_2, [allele_1_column, allele_2_column]] = \
            df_merged.loc[move_to_allele_2, [allele_2_column, allele_1_column]].to_numpy()

    if not args.output_tsv:
        args.output_tsv = args.truth_set_or_negative_loci_tsv.replace(".tsv", f".with_{args.tool}_results.tsv")

    df_merged.to_csv(args.output_tsv, index=False, header=True, sep="\t")

    print("Output columns:")
    for column in sorted(df_merged.columns):
        is_nan_count = sum(pd.isna(df_merged[column]))
        print(f"\t{is_nan_count:7,d} of {len(df_merged):,d} ({100*is_nan_count/len(df_merged):5.1f}%) NaN values in {column}")
        if is_nan_count > 0 and column == f"RepeatSize (bp): Allele 1: {args.tool}":
            print("\t\tExamples:")
            for _, row in df_merged[pd.isna(df_merged[column])][["LocusId", "SummaryString"]].iloc[:30].iterrows():
                print("\t\t\t", row.to_dict())

    print(f"Wrote {len(df_merged):,d} rows to {args.output_tsv}")


if __name__ == "__main__":
    main()
