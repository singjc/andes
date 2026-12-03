"""Tests of the trace-dump replay of pass-2 apex rules."""
import unittest

import numpy as np

from peak_diag import CYCLES, coelution, first_argmax, rules, unpack


def gaussian(centre, height, width=1.5):
    k = np.arange(CYCLES)
    return height * np.exp(-0.5 * ((k - centre) / width) ** 2)


class PeakDiagTests(unittest.TestCase):
    def test_unpack_splits_ions_llr_and_rt(self):
        x = np.arange(3 * CYCLES, dtype=float)
        ions, lc, rt = unpack(x, np.linspace(10, 11, CYCLES))
        self.assertEqual(ions.shape, (2, CYCLES))
        np.testing.assert_array_equal(lc, x[2 * CYCLES:])
        with self.assertRaises(ValueError):
            unpack(np.zeros(CYCLES + 1), np.zeros(CYCLES))
        with self.assertRaises(ValueError):
            unpack(np.zeros(CYCLES), np.zeros(CYCLES))

    def test_first_argmax_takes_the_earliest_tie_like_pass2(self):
        v = np.full(CYCLES, -5.0)
        v[[10, 40]] = 3.0
        v[0] = np.nan
        self.assertEqual(first_argmax(v), 10)

    def test_tie_broken_by_intensity_moves_to_the_real_peak(self):
        x = np.zeros((4, CYCLES))
        x[:, 10] = 1.0
        x += gaussian(40, 1000.0)[None, :] * (gaussian(40, 1.0) > 0.3)[None, :]
        lc = np.where((x > 0).sum(axis=0) == 4, 4.0, -1.0)
        apex, s = rules(x, lc)
        self.assertEqual(apex["presence_llr"], 10)
        self.assertEqual(apex["llr_ties_by_intensity"], 40)
        self.assertEqual(apex["intensity"], 40)
        self.assertEqual(int(np.argmax(s)), 40)

    def test_invalid_cycles_never_selected(self):
        x = np.ones((3, CYCLES))
        lc = np.full(CYCLES, np.nan)
        lc[30:35] = [0, 1, 2, 1, 0]
        apex, _ = rules(x, lc)
        for v in apex.values():
            self.assertTrue(30 <= v < 35)

    def test_coelution_high_for_shared_shape_low_for_noise(self):
        rng = np.random.default_rng(1)
        shape = gaussian(30, 100.0)
        x = np.vstack([shape * s for s in (1.0, 0.5, 0.3)])
        self.assertGreater(coelution(x, 30), 0.95)
        noise = rng.random((3, CYCLES))
        self.assertLess(coelution(noise, 30), coelution(x, 30))
        self.assertTrue(np.isnan(coelution(np.zeros((3, CYCLES)), 30)))


if __name__ == "__main__":
    unittest.main()
