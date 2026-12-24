import os
import sys
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from plot_tool_accuracy_by_allele_size import (
    HET_REF_LABEL, HOM_REF_GENOTYPE, HOM_REF_LABEL, NO_CALL_LABEL, NO_DIFFERENCE_LABEL, WITHIN_TOLERANCE_LABEL,
    bin_num_repeats_in_reference, define_hue_column, hue_sorter, select_genotype_subset)

TOOL = "TRGTv6"


def make_allele(reference_size, motif_size, truth_size, tool_repeats, tool_is_ref, tool_is_hom_ref, sequence_size_diff):
    """One alleles-table row: a truth allele and the tool allele paired with it."""
    reference_repeats = reference_size // motif_size
    truth_repeats = truth_size // motif_size
    return {
        "ReferenceLocusSize (bp)": reference_size,
        "RepeatSize (bp): Allele: Truth": truth_size,
        "DiffFromRefRepeats: Allele: Truth": truth_repeats - reference_repeats,
        f"NumRepeats: Allele: {TOOL}": tool_repeats,
        f"DiffRepeats: Allele: {TOOL} - Truth": tool_repeats - truth_repeats,
        f"DiffFromRefRepeats: Allele: {TOOL}": tool_repeats - reference_repeats,
        f"IsRef: Allele: {TOOL}": tool_is_ref,
        f"IsHomRef: {TOOL}": tool_is_hom_ref,
        f"SequenceSizeDiff (bp): Allele: {TOOL}": sequence_size_diff,
    }


class DefineHueColumnTests(unittest.TestCase):

    def labels(self, *alleles):
        df = pd.DataFrame(list(alleles))
        define_hue_column(df, TOOL)
        return list(df[f"DiffRepeats: Allele: {TOOL} - Truth (bin)"])

    def test_exact_call_of_partial_repeat_allele_is_not_a_reference_call(self):
        # 15bp TTTCT reference, 16bp truth allele, which the tool reproduced exactly although its repeat count (3)
        # equals the reference's
        self.assertEqual(self.labels(make_allele(15, 5, 16, 3, True, False, 0)), [NO_DIFFERENCE_LABEL])

    def test_reference_call_against_partial_repeat_allele(self):
        # 40bp GT reference, 41bp truth allele, and a tool allele 1bp shorter than the truth, i.e. the reference
        self.assertEqual(self.labels(make_allele(40, 2, 41, 20, True, False, -1)), [HET_REF_LABEL])
        self.assertEqual(self.labels(make_allele(40, 2, 41, 20, True, True, -1)), [HOM_REF_LABEL])

    def test_dropped_genotype_with_extracted_sequence_stays_a_no_call(self):
        # the converter dropped the tool's 0/0 genotype, but its reference-length sequence was still extracted
        allele = make_allele(40, 2, 44, 20, float("nan"), float("nan"), -4)
        allele.update({f"NumRepeats: Allele: {TOOL}": float("nan"), f"DiffRepeats: Allele: {TOOL} - Truth": float("nan"),
                       f"DiffFromRefRepeats: Allele: {TOOL}": float("nan")})
        self.assertEqual(self.labels(allele), [NO_CALL_LABEL])

    def test_count_only_tool_is_compared_by_repeat_count(self):
        # without an exact tool allele length, a truth allele with the reference repeat count isn't a variant here
        self.assertEqual(self.labels(make_allele(40, 2, 41, 20, True, False, float("nan"))), [NO_DIFFERENCE_LABEL])
        self.assertEqual(self.labels(make_allele(40, 2, 44, 20, True, False, float("nan"))), [HET_REF_LABEL])

    def test_exact_calls_are_separate_from_calls_within_1_repeat(self):
        # 20-repeat reference, 24-repeat truth allele, and tool alleles 0, 1 and 2 repeats away from it
        self.assertEqual(self.labels(*[make_allele(40, 2, 48, n, False, False, 2*(n - 24)) for n in (24, 23, 25, 22, 26)]),
                         [NO_DIFFERENCE_LABEL, WITHIN_TOLERANCE_LABEL, WITHIN_TOLERANCE_LABEL, "-2", "2"])

    def test_tolerance_is_wider_for_long_alleles(self):
        self.assertEqual(self.labels(make_allele(40, 2, 400, 202, False, False, 4)), [WITHIN_TOLERANCE_LABEL])

    def test_reference_call_1_repeat_from_the_truth_is_not_within_tolerance(self):
        self.assertEqual(self.labels(make_allele(40, 2, 42, 20, True, True, -2)), [HOM_REF_LABEL])

    def test_calls_at_hom_ref_loci(self):
        self.assertEqual(self.labels(*[make_allele(40, 2, 40, n, n == 20, False, 2*(n - 20)) for n in (20, 21, 17)]),
                         [NO_DIFFERENCE_LABEL, WITHIN_TOLERANCE_LABEL, "-3 to -4"])

    def test_green_bins_are_next_to_each_other(self):
        labels = ["2", WITHIN_TOLERANCE_LABEL, "-2", NO_DIFFERENCE_LABEL, NO_CALL_LABEL]
        self.assertEqual(sorted(labels, key=hue_sorter),
                         [NO_CALL_LABEL, "-2", NO_DIFFERENCE_LABEL, WITHIN_TOLERANCE_LABEL, "2"])


class HomRefGenotypeTests(unittest.TestCase):

    def test_select_genotype_subset(self):
        df = pd.DataFrame({"SummaryString": ["RU2:AC:HOM:5/5", "RU2:AC:HEMI:5/5", "RU2:AC:HOM:6/6"],
                           "IsHomRef: Truth": [True, True, False]})
        self.assertEqual(list(select_genotype_subset(df, HOM_REF_GENOTYPE).index), [0, 1])

    def test_bin_num_repeats_in_reference(self):
        self.assertEqual([bin_num_repeats_in_reference(n) for n in (0, 1, 2, 3, 50, 51, 400)],
                         ["1 to 2", "1 to 2", "1 to 2", "3 to 4", "49 to 50", "51 or more", "51 or more"])


if __name__ == "__main__":
    unittest.main()
