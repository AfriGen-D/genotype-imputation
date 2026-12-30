"""Run with: python3 -m unittest discover -s tests"""
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin"

SITES = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
22\t100\t.\tA\tG\t.\tPASS\tAF=0.5;MAF=0.5;AVG_CS=0.99;R2=0.9;IMPUTED
22\t200\t.\tC\tT\t.\tPASS\tAF=0.02;MAF=0.02;AVG_CS=0.98;R2=0.1;IMPUTED
22\t300\t.\tG\tA\t.\tPASS\tAF=0.2;MAF=0.2;AVG_CS=1;R2=0.8;ER2=0.7;TYPED
22\t400\t.\tT\tC\t.\tPASS\tTYPED_ONLY
"""


def run(cwd, script, *args):
    return subprocess.run([sys.executable, str(BIN / script), *args], cwd=cwd,
                          capture_output=True, text=True)


def rows(path):
    return [line.split("\t") for line in path.read_text().splitlines()]


class ReportChain(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        (self.dir / "sites.vcf").write_text(SITES)
        self.assertEqual(run(self.dir, "vcf_to_info.py", "sites.vcf", "s.info").returncode, 0)

    def filter(self, name="s.info"):
        return run(self.dir, "filter_info_by_target_vcf.py", "--input-file", name,
                   "--output-prefix", "s", "--ref-name", "P", "--r2-threshold", "0.3")

    def test_converted_info_is_not_filtered_to_nothing(self):
        self.assertEqual(self.filter().returncode, 0)
        acc = rows(self.dir / "s_P.acc.info")
        self.assertEqual(acc[0], ["SNP", "REF", "ALT", "MAF", "AvgCall", "Rsq", "Genotyped"])
        self.assertEqual([(r[3], float(r[5]), r[6]) for r in acc[1:]],
                         [("0.5", 0.9, "Imputed"), ("0.02", 0.1, "Imputed"), ("0.2", 0.8, "Genotyped")])
        self.assertEqual(len(rows(self.dir / "s_P.filtered.info")) - 1, 2)

    def test_unexpected_format_fails_instead_of_writing_empty_reports(self):
        (self.dir / "bad.info").write_text("chrom\tpos\n22\t1\n")
        self.assertNotEqual(self.filter("bad.info").returncode, 0)

    def test_maf_of_one_half_is_counted(self):
        self.filter()
        for script, flag, source in (("report_accuracy.py", "--acc-info-file", "s_P.acc.info"),
                                     ("report_well_imputed.py", "--well-info-file", "s_P.filtered.info")):
            done = run(self.dir, script, flag, source, "--output-prefix", "s",
                       "--ref-name", "P", "--sample-id", "s")
            self.assertEqual(done.returncode, 0, done.stderr)
        acc = {r[0]: int(r[1]) for r in rows(self.dir / "s_P.accuracy.tsv")[1:]}
        self.assertEqual(acc["0.40-0.50"], 1)
        self.assertEqual(sum(acc.values()), 3)
        well = {r[0]: int(r[1]) for r in rows(self.dir / "s_P.well_imputed.txt")[1:]}
        self.assertEqual(sum(well.values()), 2)


if __name__ == "__main__":
    unittest.main()
