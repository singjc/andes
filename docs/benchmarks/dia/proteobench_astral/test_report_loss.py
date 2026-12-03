"""Tests of the reporting-q replay and its final-table acceptance check."""
import os
import tempfile
import unittest

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from report_loss import precursor_q, replay_run


class ReportingQTests(unittest.TestCase):
    def frame(self, score, decoy, peptide=None):
        return pd.DataFrame({"score": score, "decoy": decoy,
                             "peptide": peptide or [f"P{i}" for i in range(len(score))], "charge": 2})

    def test_best_precursor_then_low_score_projection(self):
        rows = self.frame([5, 4, 3, 1], [False, False, True, False], ["A", "B", "D", "A"])
        np.testing.assert_allclose(precursor_q(rows), [0.5, 0.5, 1, 1])

    def test_score_tie_is_counted_as_one_group(self):
        rows = self.frame([5, 4, 4], [False, False, True])
        np.testing.assert_allclose(precursor_q(rows), [1, 1, 1])

    def test_add_one_and_unscored_rows(self):
        rows = self.frame(list(range(100, 0, -1)) + [np.nan], [False] * 101)
        got = precursor_q(rows)
        np.testing.assert_allclose(got.iloc[:100], 0.01)
        self.assertTrue(np.isnan(got.iloc[-1]))

    def test_full_replay_keeps_no_quantity_rows_and_variable_proteins(self):
        n = 102
        c = pd.DataFrame({"spec_id": [f"id{i}" for i in range(n)], "decoy": [False] * 100 + [True] * 2,
                          "peptide": [f"K.PEPTIDE{i}.R" for i in range(n)], "charge": 2,
                          "xfer": [0] * 100 + [1] * 2, "p2_rtstar": 2.0, "p2_logI": 1,
                          "p2_n6": 2, "p2_cor": 0.3, "p2_ms1_log": 0, "p2_ms1_corr": 0,
                          "quant_frag": np.nan, "quant_ms1": np.nan,
                          "quant_rt_lo": 1.0, "quant_rt_hi": 3.0})
        final = c.iloc[:100][["peptide", "charge"]].copy()
        final["filename"] = "run"
        with tempfile.TemporaryDirectory() as folder:
            path = os.path.join(folder, "pass2.parquet")
            pq.write_table(pa.Table.from_pandas(c), path)
            for label, ids in [("target", range(100)), ("decoy", range(100, 102))]:
                name = os.path.join(folder, f"base.run.percolator.{label}.psms.txt")
                with open(name, "w") as out:
                    out.write("PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tpeptide\tproteinIds\n")
                    for i in ids:
                        out.write(f"id{i}\trun\t{200-i}\t0.001\t0.001\tPEPTIDE\tproteinA\tproteinB\n")
            target, cycle = replay_run(path, folder, "base", "run", final)
            self.assertTrue(target.reported.all())
            self.assertTrue(target.quant_frag.isna().all())
            self.assertEqual(cycle, 0.5)
            with self.assertRaisesRegex(ValueError, "does not reproduce"):
                replay_run(path, folder, "base", "run", final.iloc[:-1])


if __name__ == "__main__":
    unittest.main()
