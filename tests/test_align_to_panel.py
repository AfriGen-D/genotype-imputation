import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "align_to_panel.awk"


class AlignToPanelTest(unittest.TestCase):
    def align(self, ref, alt, panel=("A", "G"), pos=100, gts=("0/0", "0|1", "./.")):
        record = ["21", str(pos), ".", ref, alt, ".", ".", "AC=1;AN=4;AF=0.25", "GT", *gts]
        with tempfile.TemporaryDirectory() as tmp:
            panel_file = Path(tmp) / "panel.tsv"
            panel_file.write_text("21\t100\t%s\t%s\n" % panel)
            vcf = Path(tmp) / "target.vcf"
            vcf.write_text("##fileformat=VCFv4.2\n" + "\t".join(record) + "\n")
            out = subprocess.run(
                [str(SCRIPT), str(panel_file), str(vcf)],
                capture_output=True, text=True, check=True,
            ).stdout
        rows = [line.split("\t") for line in out.splitlines() if not line.startswith("#")]
        return rows[0] if rows else None

    def test_matching_record_is_unchanged(self):
        self.assertEqual(self.align("A", "G")[3:5], ["A", "G"])

    def test_strand_flip_is_corrected_and_genotypes_kept(self):
        row = self.align("T", "C")
        self.assertEqual(row[3:5], ["A", "G"])
        self.assertEqual(row[9:], ["0/0", "0|1", "./."])

    def test_swapped_alleles_are_recoded(self):
        for ref, alt in (("G", "A"), ("C", "T")):
            with self.subTest(ref=ref, alt=alt):
                row = self.align(ref, alt)
                self.assertEqual(row[3:5], ["A", "G"])
                self.assertEqual(row[9:], ["1/1", "1|0", "./."])
                self.assertEqual(row[7], "AC=3;AN=4")

    def test_record_that_cannot_match_is_removed(self):
        self.assertIsNone(self.align("A", "C"))

    def test_swapped_palindromic_snp_is_removed(self):
        self.assertIsNone(self.align("T", "A", panel=("A", "T")))

    def test_position_absent_from_panel_is_kept(self):
        self.assertEqual(self.align("T", "C", pos=500)[3:5], ["T", "C"])

    def test_one_of_several_panel_alleles_matches(self):
        self.assertEqual(self.align("A", "T", panel=("A", "G,T"))[3:5], ["A", "T"])


if __name__ == "__main__":
    unittest.main()
