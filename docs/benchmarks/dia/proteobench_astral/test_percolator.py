import tempfile
import unittest
from pathlib import Path

from percolator import read_leading_columns


class PercolatorReaderTest(unittest.TestCase):
    def test_extra_protein_fields_do_not_shift_psmid(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "target.tsv"
            path.write_text(
                "PSMId\tfilename\tscore\tq-value\tposterior_error_prob\tprotein\n"
                "42\trun\t3.5\t0.004\t0.01\tP1\tP2\n"
                "007\trun\t2.0\t0.02\t0.03\tP3\n"
            )
            self.assertEqual(
                read_leading_columns(path, ["PSMId", "score", "q-value"]),
                [
                    ("42", "3.5", "0.004"),
                    ("007", "2.0", "0.02"),
                ],
            )


if __name__ == "__main__":
    unittest.main()
