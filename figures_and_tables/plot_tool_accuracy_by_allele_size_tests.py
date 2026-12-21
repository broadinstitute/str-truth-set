import os
import sys
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from plot_tool_accuracy_by_allele_size import (
    HET_REF_LABEL, HOM_REF_LABEL, NO_CALL_LABEL, NO_DIFFERENCE_LABEL, define_hue_column)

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


if __name__ == "__main__":
    unittest.main()
