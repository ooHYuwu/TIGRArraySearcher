"""Run from the repository root with python -m unittest discover -s test -v."""

import csv
import gzip
import importlib.util
import json
import os
from collections import Counter
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


TEST = Path(__file__).resolve().parent
ROOT = TEST.parent
MODULE = "tigrarraysearcher"
HAS_NUMPY = importlib.util.find_spec("numpy") is not None
HAS_STEM = all(importlib.util.find_spec(module) is not None for module in ("RNA", "pyrodigal"))


def run_cli(fasta, output, *options, root=ROOT, env=None):
    return subprocess.run(
        [sys.executable, "-m", MODULE, "--fasta", str(fasta), "--out", str(output), *options],
        cwd=root, env=env, capture_output=True, text=True, errors="replace",
    )


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class CommandLineTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.work = Path(temp.name)
        self.out = self.work / "calls"

    @unittest.skipUnless(HAS_NUMPY and HAS_STEM, "ten-window test requires NumPy, ViennaRNA and pyrodigal")
    def test_example_windows(self):
        result = run_cli(TEST / "test.fa", self.out, "--workers", "2")
        self.assertEqual(result.returncode, 0, result.stderr)
        columns = ("fasta_id", "array_count", "unit_count")
        expected = read_tsv(TEST / "expected.tsv")
        observed = read_tsv(self.out / "records.tsv")
        self.assertCountEqual(
            [tuple(row[c] for c in columns) for row in observed],
            [tuple(row[c] for c in columns) for row in expected],
        )
        architectures = Counter(row["architecture"] for row in read_tsv(self.out / "arrays.tsv"))
        self.assertEqual(architectures, {"dual": 6, "stem": 7})

    def test_architecture_dependencies(self):
        # sitecustomize also applies to the CLI's spawned scanner workers.
        (self.work / "sitecustomize.py").write_text(
            "import sys\nfor name in ('RNA', 'pyrodigal', 'Bio', 'scipy'):\n    sys.modules[name] = None\n",
            encoding="utf-8",
        )
        env = os.environ.copy()
        env["PYTHONPATH"] = os.pathsep.join(filter(None, (str(self.work), env.get("PYTHONPATH"))))
        fasta = self.work / "tiny.fa.gz"
        with gzip.open(fasta, "wt", encoding="utf-8-sig") as handle:
            handle.write(">window description\nacgu\nrysn\n")
        for mode in ("stem", "both"):
            with self.subTest(mode=mode):
                result = run_cli(fasta, self.out, "--architecture", mode, env=env)
                self.assertEqual(result.returncode, 2, result.stderr)
                for word in ("ViennaRNA", "pyrodigal", "requirements.txt"):
                    self.assertIn(word, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertFalse(self.out.exists())
        if HAS_NUMPY:
            result = run_cli(fasta, self.out, "--architecture", "dual", env=env)
            self.assertEqual(result.returncode, 0, result.stderr)
            record, = read_tsv(self.out / "records.tsv")
            self.assertEqual((record["fasta_id"], record["length_nt"]), ("window", "8"))

    @unittest.skipUnless(HAS_NUMPY, "requires NumPy")
    def test_backend_and_resume(self):
        package = self.work / MODULE
        shutil.copytree(ROOT / MODULE, package, ignore=shutil.ignore_patterns("__pycache__", "*.so", "*.pyd"))
        (package / "_native.cpython-000-test.so").write_bytes(b"incompatible extension fixture")
        fasta = self.work / "tiny.fa"
        fasta.write_text(">window\nACGT\n", encoding="ascii")
        env = os.environ.copy()
        env.pop("TIGR_AS_DISABLE_NATIVE", None)
        result = run_cli(fasta, self.out, "--architecture", "dual", root=self.work, env=env)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Python kernels", result.stderr)
        run = json.loads((self.out / "run.json").read_bytes())
        self.assertEqual(run["native_backend"]["status"], "incompatible")
        resumed = run_cli(fasta, self.out, "--architecture", "dual", "--resume", root=self.work, env=env)
        self.assertEqual(resumed.returncode, 0, resumed.stderr)
        run = json.loads((self.out / "run.json").read_bytes())
        self.assertEqual(run["resumed_records"], 1)
        env["TIGR_AS_DISABLE_NATIVE"] = "1"
        changed = run_cli(fasta, self.out, "--architecture", "dual", "--resume", root=self.work, env=env)
        self.assertEqual(changed.returncode, 2, changed.stderr)
        self.assertIn("Resume rejected", changed.stderr)


if __name__ == "__main__":
    unittest.main()
