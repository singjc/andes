import unittest

import pandas as pd

from paired_quant import matched_frames


def frame(observations):
    return pd.DataFrame([
        {"filename": run, "peptide": peptide, "charge": 2, "species": "HUMAN",
         "quantity_normalized": value}
        for peptide, run, value in observations
    ])


class MatchedQuantTest(unittest.TestCase):
    def setUp(self):
        self.left = frame([("P", r, 10.0) for r in ["x_A_1", "x_A_2", "x_B_1", "x_B_2"]])
        self.right = self.left.copy()
        self.right.loc[self.right.filename == "x_A_2", "quantity_normalized"] = None

    def test_shared_precursors_retain_each_arms_observed_rows(self):
        left, right, _ = matched_frames(self.left, self.right, "precursors")
        self.assertEqual((len(left), len(right)), (4, 3))

    def test_shared_rows_have_the_same_observation_mask(self):
        left, right, _ = matched_frames(self.left, self.right, "rows")
        self.assertEqual(list(left.filename), list(right.filename))
        self.assertEqual(len(left), 3)

    def test_two_common_rows_do_not_pass_the_existing_metric(self):
        self.right.loc[self.right.filename == "x_B_2", "quantity_normalized"] = None
        left, right, _ = matched_frames(self.left, self.right, "rows")
        self.assertTrue(left.empty and right.empty)

    def test_duplicate_rows_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            matched_frames(pd.concat([self.left, self.left]), self.right, "rows")

    def test_different_run_sets_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "Run sets"):
            matched_frames(self.left.iloc[:-1], self.right, "rows")


if __name__ == "__main__":
    unittest.main()
