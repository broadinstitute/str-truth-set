import argparse
import os
import pandas as pd

#CONCORDANCE_PAIRS = [
    #("ExpansionHunter", "Truth"),
    #("GangSTR", "Truth"),
    #("ExpansionHunter", "GangSTR"),
    #("HipSTR", "Truth"),
    #("constrain", "Truth"),
    #("TRGT", "Truth"),
#]

WARNING_COUNTER = 0


def compute_concordance_label_func_wrapper(column_suffix1="ExpansionHunter", column_suffix2="GangSTR"):
    """Creates function for adding concordance columns"""

    def compute_concordance_between_calls(row):
        global WARNING_COUNTER

        label1 = column_suffix1
        label2 = column_suffix2
        concordance_labels = []

        label_map = {
            0: "Discordant",
            1: "OverlappingCIs",
            2: "ExactlyTheSame",
        }

        for allele_number in 1, 2:
            if pd.isna(row[f"NumRepeats: Allele {allele_number}: {label1}"]) and pd.isna(row[f"NumRepeats: Allele {allele_number}: {label2}"]):
                #raise ValueError("Both tools have NumRepeats == NaN")
                WARNING_COUNTER += 1
                if not row[f"IsHomRef: {label1}"] and not row[f"IsHomRef: {label2}"]:
                    print(f"WARNING {WARNING_COUNTER:3d}: Both {label1} and {label2} have NumRepeats: Allele {allele_number}: {label1} and Allele {allele_number}: {label2} == NaN")
                continue

            elif pd.isna(row[f"NumRepeats: Allele {allele_number}: {label1}"]):
                if row[f"IsHomRef: {label2}"]:
                    concordance_labels.append(2)
                else:
                    concordance_labels.append(0)
            elif pd.isna(row[f"NumRepeats: Allele {allele_number}: {label2}"]):
                if row[f"IsHomRef: {label1}"]:
                    concordance_labels.append(2)
                else:
                    concordance_labels.append(0)
            elif row[f"NumRepeats: Allele {allele_number}: {label1}"] == row[f"NumRepeats: Allele {allele_number}: {label2}"]:
                concordance_labels.append(2)
            elif all(c in row for c in (
                f"CI start: Allele {allele_number}: {label1}", f"CI end: Allele {allele_number}: {label1}",
                f"CI start: Allele {allele_number}: {label2}", f"CI end: Allele {allele_number}: {label2}",
            )) and row[f"CI end: Allele {allele_number}: {label1}"] >= row[f"CI start: Allele {allele_number}: {label2}"] and \
                row[f"CI start: Allele {allele_number}: {label1}"] <= row[f"CI end: Allele {allele_number}: {label2}"]:
                # |--i1---|
                #     |----i2---| i2_end
                concordance_labels.append(1)
            else:
                concordance_labels.append(0)

        if len(concordance_labels) == 0:
            return label_map[2], label_map[2], label_map[2]

        concordance_label = min(concordance_labels)

        # return short allele concordance, long allele concordance, and combined concordance
        return label_map[concordance_labels[0]], label_map[concordance_labels[-1]], label_map[concordance_label]

    return compute_concordance_between_calls


# function for adding concordance column
def compute_distance_func_wrapper(column_suffix1="ExpansionHunter", column_suffix2="GangSTR"):
    """Creates function for computing distance between two genotypes"""

    def compute_distance_between_calls(row):
        # each allele independently, so a partial call (one allele missing) keeps the distance of its called allele
        diffs = []
        for allele_number in 1, 2:
            num_repeats1 = row[f"NumRepeats: Allele {allele_number}: {column_suffix1}"]
            num_repeats2 = row[f"NumRepeats: Allele {allele_number}: {column_suffix2}"]
            diffs.append(None if pd.isna(num_repeats1) or pd.isna(num_repeats2) else int(num_repeats1) - int(num_repeats2))

        return diffs[0], diffs[1], *(None if diff is None else diff * row.MotifSize for diff in diffs)

    return compute_distance_between_calls


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--output-tsv", help="Output path of combined tsv file")
    p.add_argument("--tool", help="Which tool to compare to the true genotype. If not specified, concordance columns "
        "are added for all tools found in the input tsv.",
        choices={"IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized", "GangSTR", "HipSTR", "constrain", "TRGTv5", "TRGTv6", "LongTR", "inquiSTR", "vamos", "ATaRVa", "EnsembleTR-EH+HipSTR", "EnsembleTR-EH+HipSTR+GangSTR"})
    p.add_argument("--compare-to", help="Which tool to compare to the true genotype", default="Truth",
        choices={"Truth", "IlluminaEHv5", "ExpansionHunter", "EHv5-bw2-optimized", "GangSTR", "HipSTR", "constrain", "LongTR", "TRGTv5", "TRGTv6", "inquiSTR"})
    p.add_argument("combined_tsv", help="Path of the combined tsv containing GangSTR, EH and other results.")
    
    args = p.parse_args()

    if not os.path.isfile(args.combined_tsv):
        p.error(f"{args.combined_tsv} not found")

    return args


def main():
    args = parse_args()

    df = pd.read_table(args.combined_tsv)

    df.rename(columns={
        "LocusSize (bp)": "ReferenceLocusSize (bp)",
    }, inplace=True)

    label2 = args.compare_to
    if args.tool:
        tools = [args.tool]
    else:
        tools = sorted({
            column[len("NumRepeats: Allele 1: "):]
            for column in df.columns if column.startswith("NumRepeats: Allele 1: ")
        } - {label2})
        print(f"Adding concordance columns for all {len(tools)} tools found in {args.combined_tsv}: {', '.join(tools)}")

    for label1 in tools:
        print(f"Adding concordance columns for {label1} vs {label2}...")
        concordance_column_name = f"Concordance: {label1} vs {label2}"

        df[[f"Allele 1: {concordance_column_name}", f"Allele 2: {concordance_column_name}", f"Variant: {concordance_column_name}"]] = \
            df.apply(compute_concordance_label_func_wrapper(label1, label2), axis=1, result_type="expand")

        concordance_column_name = f"Variant: {concordance_column_name}"
        print(f"Computed {concordance_column_name} column. {sum(df[concordance_column_name].isna())} of {len(df)} values are NA")

        print("Adding max diff columns...")
        #max_diff_column_name = f"Max Diff: {label1} - {label2}"
        diff_repeats1_column_name = f"DiffRepeats: Allele 1: {label1} - {label2}"
        diff_repeats2_column_name = f"DiffRepeats: Allele 2: {label1} - {label2}"
        diff_size1_column_name = f"DiffSize (bp): Allele 1: {label1} - {label2}"
        diff_size2_column_name = f"DiffSize (bp): Allele 2: {label1} - {label2}"
        df[[diff_repeats1_column_name, diff_repeats2_column_name, diff_size1_column_name, diff_size2_column_name]] = \
            df.apply(compute_distance_func_wrapper(label1, label2), axis=1, result_type="expand")

        for column_name in diff_repeats1_column_name, diff_repeats2_column_name, diff_size1_column_name, diff_size2_column_name:
            print(f"Computed {column_name} column. {sum(df[column_name].isna())} of {len(df)} values are NA")

    if not args.output_tsv:
        args.output_tsv = args.combined_tsv.replace(".tsv", ".with_concordance.tsv")

    print("Output columns:")
    for column in sorted(df.columns):
        is_nan_count = sum(pd.isna(df[column]))
        print(f"\t{is_nan_count:7,d} of {len(df):,d} ({100*is_nan_count/len(df):5.1f}%) NaN values in {column}")

    df = df.astype(str).replace(r"\.0$", "", regex=True).replace(r"^nan$", "", regex=True).replace(r"^None$", "", regex=True)
    df.to_csv(args.output_tsv, index=False, header=True, sep="\t")

    print(f"Wrote {len(df):,d} rows to {args.output_tsv}")

    write_alleles_table(df, args.output_tsv.replace(".tsv", ".alleles.tsv"))


def write_alleles_table(df, output_tsv_path):
    """Writes df with one row per allele: each variant's Allele 1 row followed by its Allele 2 row.

    Allele-specific columns ("... Allele 1: ..." and "... Allele 2: ...") become one "... Allele: ..." column, and
    every other column is repeated in both rows. Values are written as they are, so pass df already converted to
    strings with missing values blanked (as main() does).

    Args:
        df (pd.DataFrame): one row per variant.
        output_tsv_path (str): path of the output table.
    """
    for key in df.columns:
        for allele in (1, 2):
            if f"Allele {allele}" in key and f"Allele {allele}: " not in key:
                # assuming that all allele-specific columns include substring "Allele n: "
                raise ValueError(f"Unexpected column name: {key}")

    allele_dfs = []
    for allele, other_allele in (1, 2), (2, 1):
        allele_df = df[[key for key in df.columns if f"Allele {other_allele}: " not in key]]
        allele_df = allele_df.rename(columns=lambda key: key.replace(f"Allele {allele}: ", "Allele: "))
        # Allele 1 rows get even positions and Allele 2 rows odd ones, so sorting by position interleaves them
        allele_df.index = range(allele - 1, 2 * len(df), 2)
        allele_dfs.append(allele_df)
    if set(allele_dfs[0].columns) != set(allele_dfs[1].columns):
        raise ValueError(f"The Allele 1 and Allele 2 columns don't match: {sorted(set(allele_dfs[0].columns) ^ set(allele_dfs[1].columns))}")

    alleles_df = pd.concat(allele_dfs).sort_index()[allele_dfs[0].columns]
    alleles_df.to_csv(output_tsv_path, index=False, header=True, sep="\t")

    print(f"Wrote {len(alleles_df):,d} rows to {output_tsv_path}")


if __name__ == "__main__":
    main()
