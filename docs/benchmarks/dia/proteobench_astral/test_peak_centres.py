"""Focused tests for diagnostic RT-centre replay and paired-arm guards."""
import unittest

import numpy as np
import pandas as pd

from peak_centres import centres, design, joint_apices, remap, ridge


class CentreReplayTests(unittest.TestCase):
    def test_receiver_isotonic_clamps_and_preserves_missing_fallback(self):
        meta = {b"andes.dia.rt_calibration": b"isotonic 0 2 2 6"}
        got = remap(np.array([-1, 1, 3, np.nan]), np.array([9, 9, 9, 8]), meta)
        np.testing.assert_allclose(got, [2, 4, 6, 8])

    def test_receiver_linear_and_absent_map(self):
        raw = np.array([1, 2, np.nan])
        fallback = np.array([7, 8, 9])
        np.testing.assert_allclose(remap(raw, fallback, {}), fallback)
        meta = {b"andes.dia.rt_calibration": b"linear 2 3"}
        np.testing.assert_allclose(remap(raw, fallback, meta), [5, 7, 9])

    def test_ridge_reproduces_known_calibration_ignoring_decoys(self):
        rng = np.random.default_rng(42)
        n = 240
        sequences = ["".join(a * int(k) for a, k in zip("ACDEFGHIKLMNPQRSTVWY", rng.integers(0, 6, 20))) for _ in range(n)]
        own = pd.DataFrame({"pred_rt": rng.uniform(1, 15, n), "seq": sequences,
                            "decoy": False, "dia_llr": 20, "rt_missing": False})
        x = design(own)
        truth = np.zeros(24)
        truth[:4] = [2, 1.2, -0.02, 0.001]
        truth[12] = 0.03
        own["apex_rt"] = x @ truth
        decoys = own.copy()
        decoys["decoy"] = True
        decoys["apex_rt"] = 1000
        beta, sigma, nfit = ridge(pd.concat([own, decoys], ignore_index=True))
        self.assertEqual(nfit, n)
        np.testing.assert_allclose(x @ beta, own.apex_rt, atol=1e-3)
        self.assertLess(sigma, 1e-3)

    def test_joint_argmax_uses_receiver_cycle_grid(self):
        c = pd.DataFrame({"quant_window": [0, 0, 0], "rt_cal": [2.2, 2.2, 2.2],
                          "p2_rtstar": [1, 3, 5], "quant_rt_lo": [0, 2, 4],
                          "quant_rt_hi": [2, 4, 6], "dia_jf_t_off": [-1, 0, 2]})
        np.testing.assert_allclose(joint_apices(c, 36), [2, 3, 5])
        c["quant_window"] = np.nan
        self.assertTrue(joint_apices(c, 36).isna().all())

    def test_joint_argmax_rejects_incomplete_grid(self):
        c = pd.DataFrame({"quant_window": [0, 0], "rt_cal": [2.2, 2.2],
                          "p2_rtstar": [1, 6], "quant_rt_lo": [0, 5],
                          "quant_rt_hi": [2, 7], "dia_jf_t_off": [0, 0]})
        self.assertTrue(joint_apices(c, 36).isna().all())

    def test_joint_argmax_ignores_unrelated_edge_gap(self):
        c = pd.DataFrame({"quant_window": [0, 0, 0], "rt_cal": [5.2, 5.2, 5.2],
                          "p2_rtstar": [1, 6, 8], "quant_rt_lo": [0, 5, 7],
                          "quant_rt_hi": [2, 7, 9], "dia_jf_t_off": [0, 1, 2]})
        np.testing.assert_allclose(joint_apices(c, 36), [6, 7, 8])

    def test_exact_own_and_transfer_centres_and_validation(self):
        own = pd.DataFrame({"spec_id": ["own1"], "pred_rt": [1.0], "seq": ["ACD"],
                            "decoy": [False], "dia_llr": [20], "rt_missing": [False], "apex_rt": [1.0]})
        source = pd.DataFrame({"spec_id": ["other1"], "pred_rt": [5.0], "raw_pred_rt": [2.0], "seq": ["PEPTIDE"]}).set_index("spec_id")
        candidates = pd.DataFrame({"spec_id": ["own1", "xfer_source_other1"],
                                   "p2_rtstar": [1.5, 1.3], "p2_rterr": [0.5, 0.2]})
        meta = {b"andes.dia.rt_calibration": b"linear 0.5 0.1"}
        got = centres(candidates, own, {"source": source}, meta)
        np.testing.assert_allclose(got.rt_cal, [1.0, 1.1])
        self.assertEqual(got.source.tolist(), ["own", "xfer"])
        candidates.loc[1, "p2_rterr"] = 0.9
        with self.assertRaisesRegex(ValueError, "does not match"):
            centres(candidates, own, {"source": source}, meta)


if __name__ == "__main__":
    unittest.main()
