import os
import tempfile
import unittest
from pathlib import Path

from helpers import ROOT


def load_counts_helpers():
    """Execute the pure-Python counts_inputs helpers from common.smk."""
    text = (ROOT / "workflow" / "rules" / "common.smk").read_text(encoding="utf-8")
    start = text.index("def merge_samples_separator():")
    end = text.index("def rscript(")
    ns = {"os": os}
    exec(text[start:end], ns)  # noqa: S102
    return ns


class CountsInputsTests(unittest.TestCase):
    def setUp(self):
        self.ns = load_counts_helpers()
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.counts_dir = self.root / "counts_data"
        self.counts_dir.mkdir()
        self.ns["ROOT"] = str(self.root)
        self.ns["config"] = {"counts": {"dir": "counts_data", "suffix": ".txt", "table": None}}
        self.ns["sample_names"] = lambda: []

    def tearDown(self):
        self.tmp.cleanup()

    def touch(self, name):
        (self.counts_dir / name).write_text("G1\t1\n", encoding="utf-8")

    def files(self, samples, sep=None):
        cfg = self.ns["config"]
        cfg.pop("merge_samples_separator", None)
        if sep is not None:
            cfg["merge_samples_separator"] = sep
        self.ns["sample_names"] = lambda: list(samples)
        return self.ns["counts_inputs"]()

    def test_default_separator_requires_parts_without_direct_file(self):
        files = self.files(["A,B", "C"])
        self.assertEqual(
            [Path(f).name for f in files],
            ["A.txt", "B.txt", "C.txt"],
        )
        self.assertTrue(all(Path(f).is_absolute() for f in files))

    def test_custom_separator_split(self):
        files = self.files(["X|Y", "C"], sep="|")
        self.assertEqual([Path(f).name for f in files], ["C.txt", "X.txt", "Y.txt"])

    def test_disabled_separator_requires_direct_composite_file(self):
        self.touch("A,B.txt")
        self.touch("A.txt")
        self.touch("B.txt")
        files = self.files(["A,B"], sep="")
        self.assertEqual([Path(f).name for f in files], ["A,B.txt"])
        self.touch("A,C.txt")
        files = self.files(["A,C"], sep="")
        self.assertEqual([Path(f).name for f in files], ["A,C.txt"])

    def test_null_separator_disables_splitting(self):
        self.touch("A.txt")
        self.touch("B.txt")
        # without a direct composite file, default "," requests parts,
        # while explicit null requires the direct file instead
        files_default = self.files(["A,B"], sep=None)
        self.assertEqual([Path(f).name for f in files_default], ["A.txt", "B.txt"])
        cfg = self.ns["config"]
        cfg["merge_samples_separator"] = None
        self.ns["sample_names"] = lambda: ["A,B"]
        files_null = self.ns["counts_inputs"]()
        self.assertEqual([Path(f).name for f in files_null], ["A,B.txt"])

    def test_direct_file_coexisting_with_parts_takes_precedence(self):
        self.touch("A,B.txt")
        self.touch("A.txt")
        self.touch("B.txt")
        files = self.files(["A,B"], sep=",")
        self.assertEqual([Path(f).name for f in files], ["A,B.txt"])

    def test_missing_parts_still_requested_from_dag(self):
        files = self.files(["A,Z"], sep=",")
        self.assertEqual([Path(f).name for f in files], ["A.txt", "Z.txt"])
        self.assertFalse((self.counts_dir / "Z.txt").exists())

    def test_counts_table_is_single_input(self):
        cfg = self.ns["config"]
        cfg["counts"]["table"] = "table/counts.tsv"
        files = self.ns["counts_inputs"]()
        self.assertEqual(files, [os.path.join(str(self.root), "table/counts.tsv")])

    def test_counts_cache_mode_default_and_overrides(self):
        cfg = self.ns["config"]
        self.assertEqual(self.ns["counts_cache_mode"](), "auto")
        cfg["counts"]["cache"] = "on"
        self.assertEqual(self.ns["counts_cache_mode"](), "on")
        cfg["counts"]["cache"] = "OFF"
        self.assertEqual(self.ns["counts_cache_mode"](), "off")
        cfg["counts"]["cache"] = None
        self.assertEqual(self.ns["counts_cache_mode"](), "auto")
        cfg["counts"]["cache"] = ""
        self.assertEqual(self.ns["counts_cache_mode"](), "auto")


if __name__ == "__main__":
    unittest.main()
