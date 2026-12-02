"""Regression checks on the public event payloads and the installed command."""
import csv
import hashlib
from importlib.resources import files
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from fcsparser import parse
import pandas as pd


def command(*args):
    return subprocess.run([sys.executable, "-m", "fun_cytometry", *map(str, args)],
                          capture_output=True, text=True)


class Example(unittest.TestCase):
    def test_event_payloads(self):
        data = files("fun_cytometry").joinpath("demo_data")
        with data.joinpath("event_checksums.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 13)
        self.assertEqual(sum(int(row["events"]) for row in rows), 295771)
        for row in rows:
            fcs = data.joinpath(row["file"])
            source = fcs.read_bytes()
            payload = source[int(source[26:34]):int(source[34:42]) + 1]
            self.assertEqual(hashlib.sha256(payload).hexdigest(), row["data_sha256"])
            meta = parse(str(fcs), meta_data_only=True)
            self.assertEqual(int(meta["$TOT"]), int(row["events"]))
            self.assertTrue({"$OP", "$INST", "GUID", "EXPORT USER NAME", "CYTNUM"}.isdisjoint(meta))

    def test_minimal_commands(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            result = command("demo", root, "--no-plots")
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            data = pd.read_csv(root / "results/tables/marker_statistics.csv")
            self.assertEqual(data["sample"].nunique(), 8)
            ref = data[(data["sample"] == "C1") & (data["marker"] == "CD34")].iloc[0]
            self.assertEqual((ref.n_total_singlets, ref.n_positive), (27449, 26905))
            self.assertAlmostEqual(ref.positive_percent_total_singlets, 98.0181427374, places=7)
            inventory = command("inspect", root / "input")
            self.assertEqual(inventory.returncode, 0, inventory.stderr)
            self.assertTrue((root / "input/inspection/channel_inventory.csv").is_file())
            validated = command("run", root / "input", "-o", root / "assignments", "--metadata-only")
            self.assertEqual(validated.returncode, 0, validated.stdout + validated.stderr)
            verified = json.loads((root / "assignments/manifest.txt").read_text())
            self.assertEqual(len(verified["files"]), 13)

    def test_user_edits_preserved(self):
        from fun_cytometry.cli import demo_inputs
        with tempfile.TemporaryDirectory() as temp:
            data = demo_inputs(Path(temp))
            manifest = data / "manifest.json"
            manifest.write_text("my revision")
            with self.assertRaisesRegex(ValueError, "Example input differs"):
                demo_inputs(Path(temp))
            self.assertEqual(manifest.read_text(), "my revision")


if __name__ == "__main__":
    unittest.main()
