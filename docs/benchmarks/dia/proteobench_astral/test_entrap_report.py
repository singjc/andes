"""Guard the final-report denominator, evidence classes and missing-quantity audit."""
import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from entrap_report import evaluate, evaluate_table, protein_category


class EntrapmentReportTests(unittest.TestCase):
    def frame(self):
        return pd.DataFrame({
            "filename": ["run"] * 4, "peptide": ["A", "B", "C", "D"], "charge": 2,
            "proteins": ["real", "a_p_target;b_p_target", "a_p_target;real", "other"],
            "evidence_type": ["identified", "transfer", "identified", "identified"],
            "q_value": [0.01, 0.001, 0.005, 0.02],
            "quantity": [10, np.nan, 20, 40], "quantity_ms1": [np.nan, 2, 3, 4],
        })

    def run_table(self, table=None, **overrides):
        kwargs = dict(ratio=1, cutoff=0.01, tag="_p_target", arm="control", seed=42)
        kwargs.update(overrides)
        return evaluate_table(self.frame() if table is None else table, **kwargs)

    def test_actual_q_and_missing_quantity_stay_in_denominator(self):
        pooled, own, transfer = self.run_table()[:3]
        self.assertEqual((pooled["N"], pooled["E"], pooled["FDP_c"]), (3, 1, 2 / 3))
        self.assertEqual((own["N"], transfer["N"]), (2, 1))
        self.assertEqual(own["missing_quantity_by_column"]["quantity"], 0)
        self.assertEqual(own["missing_quantity_by_column"]["quantity_ms1"], 1)
        self.assertEqual(transfer["missing_quantity_by_column"]["quantity"], 1)
        self.assertIsNone(pooled["missing_quantity_by_column"]["quantity_frag"])

    def test_ratio_cutoff_and_tag_guards(self):
        for ratio in [0, -1, np.nan, np.inf]:
            with self.subTest(ratio=ratio), self.assertRaisesRegex(ValueError, "ratio"):
                self.run_table(ratio=ratio)
        for cutoff in [-0.01, 1.01, np.nan, np.inf]:
            with self.subTest(cutoff=cutoff), self.assertRaisesRegex(ValueError, "cutoff"):
                self.run_table(cutoff=cutoff)
        with self.assertRaisesRegex(ValueError, "tag"):
            self.run_table(tag="")
        self.assertEqual(self.run_table(ratio=2)[0]["FDP_c"], 0.5)

    def test_rejects_duplicate_keys_even_across_classes(self):
        table = self.frame()
        table.loc[1, "peptide"] = "A"
        with self.assertRaisesRegex(ValueError, "duplicate"):
            self.run_table(table)

    def test_rejects_unknown_or_null_evidence_and_invalid_q(self):
        for column, value in [("evidence_type", "other"), ("evidence_type", None),
                              ("q_value", np.nan), ("q_value", np.inf),
                              ("q_value", -0.1), ("q_value", 1.1),
                              ("filename", ""), ("peptide", None),
                              ("charge", 0), ("charge", 1.5)]:
            table = self.frame().astype({"charge": float})
            table.loc[0, column] = value
            with self.subTest(column=column, value=value), self.assertRaises(ValueError):
                self.run_table(table)

    def test_categories_require_all_proteins_to_be_entrapment(self):
        for proteins, expected in [("a_p_target; b_p_target", "entrapment"),
                                   ("a_p_target,real", "mixed_ambiguous"),
                                   ("Cont_keratin", "contaminant"), ("CON__K", "contaminant"),
                                   ("sp|CON_K", "contaminant"), ("", "unassigned"),
                                   ("real", "real")]:
            self.assertEqual(protein_category(proteins, "_p_target"), expected)

    def test_empty_classes_have_no_claimed_zero_fdp(self):
        records = self.run_table(cutoff=0)
        self.assertEqual(len(records), 6)
        self.assertEqual({r["scope"] for r in records}, {"pooled", "run"})
        self.assertTrue(all(r["N"] == 0 and r["FDP_c"] is None for r in records))

    def test_parquet_round_trip(self):
        with tempfile.TemporaryDirectory() as directory:
            path = os.path.join(directory, "study.parquet")
            self.frame().to_parquet(path, index=False)
            records = evaluate(path, ratio=1, cutoff=0.01, tag="_p_target", arm="arm", seed=2)
        self.assertEqual(records[0]["N"], 3)
        self.assertEqual(records[0]["seed"], 2)


if __name__ == "__main__":
    unittest.main()
