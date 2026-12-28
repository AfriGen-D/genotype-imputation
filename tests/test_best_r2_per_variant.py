import subprocess
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "bin" / "best_r2_per_variant.awk"
HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def record(pos, info, ref="A", alt="G", gt="0|1"):
    return "\t".join(["21", str(pos), ".", ref, alt, ".", ".", info, "GT:DS", gt + ":1"]) + "\n"


class BestR2PerVariantTest(unittest.TestCase):
    def run_script(self, body, *args):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "in.vcf"
            vcf.write_text(HEADER + body)
            out = subprocess.run(
                [str(SCRIPT), *args, str(vcf)], capture_output=True, text=True, check=True
            )
        rows = [line.split("\t") for line in out.stdout.splitlines() if not line.startswith("#")]
        return rows, out

    def pick(self, body):
        rows, out = self.run_script(body, "-v", "order=one,two")
        return [(row[1], row[3], row[4], row[7]) for row in rows], out.stderr

    def test_highest_r2_wins_whichever_comes_first(self):
        rows, counts = self.pick(
            record(100, "R2=0.2;PANEL=one") + record(100, "R2=0.9;PANEL=two")
            + record(200, "R2=0.8;PANEL=two") + record(200, "R2=0.3;PANEL=one")
        )
        self.assertEqual([row[3] for row in rows], ["R2=0.9;PANEL=two", "R2=0.8;PANEL=two"])
        self.assertEqual(counts, "one\t0\ntwo\t2\n")

    def test_tie_goes_to_the_panel_listed_first(self):
        rows, _ = self.pick(record(100, "R2=0.5;PANEL=two") + record(100, "R2=0.5;PANEL=one"))
        self.assertEqual(rows[0][3], "R2=0.5;PANEL=one")

    def test_variants_in_one_panel_only_are_all_kept(self):
        rows, _ = self.pick(record(100, "R2=0.1;PANEL=one") + record(200, "R2=0.1;PANEL=two"))
        self.assertEqual([row[0] for row in rows], ["100", "200"])

    def test_different_alleles_at_one_position_are_different_variants(self):
        rows, _ = self.pick(
            record(100, "R2=0.9;PANEL=one") + record(100, "R2=0.1;PANEL=two", alt="T")
        )
        self.assertEqual([row[2] for row in rows], ["G", "T"])

    def test_missing_r2_loses_and_er2_is_not_read_as_r2(self):
        rows, _ = self.pick(record(100, "ER2=0.99;PANEL=one") + record(100, "R2=0.01;PANEL=two"))
        self.assertEqual(rows[0][3], "R2=0.01;PANEL=two")

    def test_header_warns_against_haplotype_analysis(self):
        out = subprocess.run(
            [str(SCRIPT), "-v", "order=a", "-"], input=HEADER, capture_output=True, text=True, check=True,
        )
        self.assertIn("Not suitable for haplotype analysis", out.stdout)

    def test_genotypes_are_unphased(self):
        rows, _ = self.run_script(record(100, "R2=0.5;PANEL=one"), "-v", "order=one,two")
        self.assertEqual(rows[0][9], "0/1:1")

    def test_tag_adds_the_panel_and_keeps_phase(self):
        rows, out = self.run_script(record(100, "R2=0.5"), "-v", "tag=two")
        self.assertEqual(rows[0][7], "R2=0.5;PANEL=two")
        self.assertEqual(rows[0][9], "0|1:1")
        self.assertIn("##INFO=<ID=PANEL,", out.stdout)


if __name__ == "__main__":
    unittest.main()
