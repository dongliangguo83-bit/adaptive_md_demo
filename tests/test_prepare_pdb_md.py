import tempfile
import unittest
from pathlib import Path

from prepare_pdb_md import inspect_pdb, normalize_pdb


class PDBPreparationTests(unittest.TestCase):
    def test_model_zero_is_treated_as_first_model(self):
        text = (
            "MODEL        0\n"
            "ATOM      1  CA  ALA A   1       0.000   0.000   0.000"
            "  1.00  0.00           C  \n"
            "ENDMDL\n"
            "MODEL        1\n"
            "ATOM      2  CA  ALA A   1       1.000   0.000   0.000"
            "  1.00  0.00           C  \n"
            "ENDMDL\nEND\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.pdb"
            source.write_text(text)
            info = inspect_pdb(source)
            self.assertEqual(info["model_count"], 2)
            self.assertEqual(info["atom_count_first_model"], 1)

    def test_normalize_drops_extra_model_altloc_and_hetero(self):
        atom_a = (
            "ATOM      1  CA AALA A   1       0.000   0.000   0.000"
            "  1.00  0.00           C  \n"
        )
        atom_blank = (
            "ATOM      1  CA  ALA A   1       0.100   0.000   0.000"
            "  1.00  0.00           C  \n"
        )
        text = ("MODEL        0\n" + atom_a + atom_blank +
                "HETATM    2  O   HOH A   2       0.000   0.000   0.000"
                "  1.00  0.00           O  \nENDMDL\n" +
                "MODEL        1\n" + atom_a + "ENDMDL\nEND\n")
        with tempfile.TemporaryDirectory() as directory:
            source = Path(directory) / "source.pdb"
            target = Path(directory) / "normalized.pdb"
            source.write_text(text)
            result = normalize_pdb(source, target, keep_heterogens=True)
            self.assertEqual(result["kept_atom_count"], 2)
            self.assertEqual(result["dropped_records"]["extra_model_atom"], 1)
            self.assertNotIn(" AALA", target.read_text())
            self.assertIn("ATOM", target.read_text())


if __name__ == "__main__":
    unittest.main()
