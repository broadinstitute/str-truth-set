import os
import sys
import unittest

import pandas as pd

sys.path.append(os.path.dirname(os.path.abspath(__file__)))

from add_concordance_columns import compute_distance_func_wrapper


def make_row(tool_allele_1, tool_allele_2, truth_allele_1, truth_allele_2, motif_size=2):
    """A comparison-table row holding the repeat counts compute_distance_between_calls reads."""
    return pd.Series({
        "NumRepeats: Allele 1: inquiSTR": tool_allele_1,
        "NumRepeats: Allele 2: inquiSTR": tool_allele_2,
        "NumRepeats: Allele 1: Truth": truth_allele_1,
        "NumRepeats: Allele 2: Truth": truth_allele_2,
        "MotifSize": motif_size,
    })


class ComputeDistanceBetweenCallsTests(unittest.TestCase):

    def setUp(self):
        self.compute_distance = compute_distance_func_wrapper("inquiSTR", "Truth")

    def test_both_alleles_called(self):
        self.assertEqual(self.compute_distance(make_row(9, 12, 9, 10)), (0, 2, 0, 4))

    def test_partial_call_keeps_the_called_allele(self):
        # a single-allele call (9) against a 9/9 truth genotype: Allele 1 is exactly right, Allele 2 is a no-call
        self.assertEqual(self.compute_distance(make_row(9, float("nan"), 9, 9)), (0, None, 0, None))

    def test_no_call(self):
        self.assertEqual(self.compute_distance(make_row(float("nan"), float("nan"), 9, 9)), (None, None, None, None))


if __name__ == "__main__":
    unittest.main()
