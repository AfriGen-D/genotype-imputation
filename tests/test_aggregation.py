"""Needs numpy, matplotlib and seaborn; skipped without them."""
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / "bin"
HAVE = all(importlib.util.find_spec(m) for m in ("numpy", "matplotlib", "seaborn"))
HEADER = "SNP\tREF\tALT\tMAF\tAvgCall\tRsq\tGenotyped\n"


@unittest.skipUnless(HAVE, "numpy, matplotlib and seaborn not installed")
class Aggregation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)

    def chunk(self, name, maf_rsq):
        info = self.dir / f"{name}.acc.info"
        info.write_text(HEADER + "".join(
            f"s\tA\tG\t{maf}\t1\t{rsq}\tImputed\n" for maf, rsq in maf_rsq))
        report = self.dir / f"{name}.json"
        mean = sum(r for _, r in maf_rsq) / len(maf_rsq)
        report.write_text(json.dumps({
            "total_variants": len(maf_rsq), "mean_r2": mean,
            "maf_distribution": {"0.20-0.30": len(maf_rsq), "0.40-0.50": 0},
            "r2_by_maf": {"0.20-0.30": mean, "0.40-0.50": 0.0}}))
        return str(report), str(info)

    def run_script(self, script, *args):
        done = subprocess.run([sys.executable, str(BIN / script), *args],
                              cwd=self.dir, capture_output=True, text=True)
        self.assertEqual(done.returncode, 0, done.stderr)

    def genome(self):
        big = self.chunk("big", [(0.25, 0.9)] * 1000)
        small = self.chunk("small", [(0.25, 0.1)])
        self.run_script("aggregate_to_chromosome.py",
                        "--chunk-reports", big[0], small[0], "--chunk-info", big[1], small[1],
                        "--output-prefix", "c", "--ref-name", "P", "--dataset", "d", "--chromosome", "chr22")
        self.run_script("aggregate_to_genome.py", "--chr-summaries", "c_P.chr_summary.json",
                        "--output-prefix", "g", "--ref-name", "P", "--dataset", "d")
        return (json.loads((self.dir / "c_P.chr_summary.json").read_text()),
                json.loads((self.dir / "g_P.genome_summary.json").read_text()))

    def test_r2_by_maf_is_weighted_by_variants_and_skips_empty_bins(self):
        chromosome, genome = self.genome()
        for summary, count in ((chromosome, "n"), (genome, "n_variants")):
            self.assertEqual(list(summary["mean_r2_by_maf"]), ["0.20-0.30"])
            stats = summary["mean_r2_by_maf"]["0.20-0.30"]
            self.assertAlmostEqual(stats["mean"], (900 + 0.1) / 1001)
            self.assertEqual(stats[count], 1001)

    def test_genome_keeps_the_real_r2_histogram(self):
        _, genome = self.genome()
        histogram = genome["r2_histogram"]
        self.assertEqual((len(histogram), histogram[10], histogram[90], sum(histogram)),
                         (100, 1, 1000, 1001))

    def test_plots_do_not_invent_data(self):
        for script in ("plot_genome_r2_distribution.py", "plot_chr_maf_analysis.py"):
            self.assertNotIn("np.random", (BIN / script).read_text(), script)
        self.genome()
        self.run_script("plot_genome_r2_distribution.py", "--genome-summary", "g_P.genome_summary.json",
                        "--output-prefix", "g", "--ref-name", "P", "--dataset", "d")
        self.run_script("plot_chr_maf_analysis.py", "--chr-summary", "c_P.chr_summary.json",
                        "--output-prefix", "c", "--ref-name", "P", "--dataset", "d", "--chromosome", "chr22")


if __name__ == "__main__":
    unittest.main()
