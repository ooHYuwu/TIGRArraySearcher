"""Check the standalone reports against the scanner's annotated output format."""
import csv
import importlib.util
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from xml.etree import ElementTree

from tigrarraysearcher.annotations import Candidate, export_annotations


ROOT = Path(__file__).resolve().parents[1]
DNA_COMPLEMENT = str.maketrans("ACGT", "TGCA")
HAS_EXCEL = importlib.util.find_spec("openpyxl") is not None
HAS_WEBLOGO = importlib.util.find_spec("weblogo") is not None


def make_unit(start, strand, geometry, spacer):
    ends = ("left_edge", "", "connection2", "right_edge", "G") if geometry == "dual" else (
        "left_arm", "TT", "internal", "right_arm", "AA")
    left, left_dna, middle, right, right_dna = ends
    roles = [(left, left_dna), ("C1", "AC"), ("spacer1", spacer), ("D1", "G"), (middle, "T"),
             ("C2", "GA"), ("spacer2", "TT"), ("D2", "C"), (right, right_dna)]
    sequence = "".join(bases for _, bases in roles)
    end = start + len(sequence)
    segments = {}
    cursor = start if strand == "+" else end
    for role, bases in roles:
        next_pos = cursor + len(bases) if strand == "+" else cursor - len(bases)
        segments[role] = dict(start=min(cursor, next_pos), end=max(cursor, next_pos), sequence=bases)
        cursor = next_pos
    return dict(start=start, end=end, geometry_architecture=geometry, sequence=sequence, segments=segments)


def write_results(folder, *, empty=False):
    record = "=1+1"
    calls = []
    if not empty:
        for index, (architecture, strand, geometries) in enumerate([
            ("dual", "+", ["dual"]), ("mixed", "-", ["dual", "stem", "dual"]),
        ]):
            units = [make_unit(index * 100 + 20 * i, strand, geometry, "T" * (i + 1))
                     for i, geometry in enumerate(geometries)]
            start, end = units[0]["start"], units[-1]["end"]
            genomic = list("A" * (end - start))
            for unit in units:
                seq = unit["sequence"]
                genomic[unit["start"] - start:unit["end"] - start] = (
                    seq.translate(DNA_COMPLEMENT)[::-1] if strand == "-" else seq)
            calls.append(Candidate(str(index), ("test.fa", record), architecture, strand, units, (1,),
                                   payload=dict(start=start, end=end, sequence_forward="".join(genomic))))
    export_annotations(folder, calls, [], priority_description="test")
    with (folder / "records.tsv").open("w", encoding="utf-8", newline="") as stream:
        rows = csv.writer(stream, delimiter="\t")
        rows.writerow(["source_file", "fasta_id", "length_nt", "array_count", "unit_count", "elapsed_seconds"])
        if calls:
            rows.writerow(["test.fa", record, 200, len(calls), sum(len(c.units) for c in calls), 0.125])
        rows.writerow(["test.fa", "00007", 90, 0, 0, 0.0])


class ReportTests(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.calls = self.work / "calls"

    def run_report(self, script, out, *, check=True):
        result = subprocess.run([sys.executable, str(ROOT / "tools" / script), "--input",
                                 str(self.calls), "--out", str(out)], cwd=self.work,
                                capture_output=True, text=True, errors="replace")
        if check:
            self.assertEqual(result.returncode, 0, result.stderr)
        return result

    def test_logo_empty(self):
        write_results(self.calls, empty=True)
        out = self.work / "logo"
        self.run_report("weblogo_report.py", out)
        self.assertTrue((out / "index.html").is_file())
        self.assertFalse(list(out.rglob("*.svg")))

    @unittest.skipUnless(HAS_WEBLOGO, "requires WebLogo")
    def test_role_alignment_and_strands(self):
        write_results(self.calls)
        out = self.work / "logo"
        self.run_report("weblogo_report.py", out)
        plots = {}
        for svg in out.rglob("*.svg"):
            self.assertTrue(svg.with_suffix(".eps").read_bytes().startswith(b"%!PS"))
            root = ElementTree.parse(svg).getroot()
            key = (root.attrib["data-strand"], root.attrib["data-architecture"])
            self.assertNotIn(key, plots)
            plots[key] = {(n.get("data-role"), int(n.get("data-offset"))): n for n in root.iter()
                          if n.get("data-offset") is not None}
        self.assertEqual(set(plots), {("+", "dual"), ("-", "dual"), ("-", "stem")})
        for key, n in [(("+", "dual"), 1), (("-", "dual"), 2), (("-", "stem"), 1)]:
            cols = plots[key]
            self.assertEqual(int(cols["C1", 1].get("data-a")), n)
            self.assertEqual(int(cols["C1", 2].get("data-c")), n)
            self.assertEqual(int(cols["D1", 1].get("data-g")), n)
        spacer = [col for (role, _), col in plots["-", "dual"].items() if role == "spacer1"]
        self.assertEqual(sorted(int(col.get("data-gap")) for col in spacer), [0, 1, 1])

    @unittest.skipUnless(HAS_EXCEL, "requires openpyxl")
    def test_workbook_types_and_zero_calls(self):
        from openpyxl import load_workbook

        write_results(self.calls)
        out = self.work / "results.xlsx"
        self.run_report("export_excel.py", out)
        book = load_workbook(out, read_only=True)
        try:
            self.assertEqual(book.sheetnames, ["arrays", "units", "parts", "records"])
            for sheet in book:
                with (self.calls / (sheet.title + ".tsv")).open(encoding="utf-8", newline="") as table:
                    expected = list(csv.reader(table, delimiter="\t"))
                rows = list(sheet.rows)
                self.assertEqual([c.value for c in rows[0]], expected[0])
                self.assertEqual(len(rows), len(expected))
            first, zero = list(book["records"].rows)[1:]
            self.assertEqual((first[1].data_type, first[1].value), ("s", "=1+1"))
            self.assertEqual((first[2].data_type, first[2].value, first[5].value), ("n", 200, 0.125))
            self.assertEqual((zero[1].value, zero[3].value), ("00007", 0))
        finally:
            book.close()

    @unittest.skipUnless(HAS_EXCEL, "requires openpyxl")
    def test_workbook_empty_and_failed_input(self):
        from openpyxl import load_workbook

        write_results(self.calls, empty=True)
        out = self.work / "zero.xlsx"
        self.run_report("export_excel.py", out)
        book = load_workbook(out, read_only=True)
        try:
            self.assertEqual([len(list(s.rows)) for s in book], [1, 1, 1, 2])
        finally:
            book.close()
        original = out.read_bytes()
        (self.calls / "parts.tsv").unlink()
        self.assertNotEqual(self.run_report("export_excel.py", out, check=False).returncode, 0)
        self.assertEqual(out.read_bytes(), original)

    @unittest.skipUnless(HAS_EXCEL, "requires openpyxl")
    def test_workbook_sheet_and_cell_limits(self):
        from openpyxl import load_workbook
        from tools.export_excel import export_workbook

        write_results(self.calls, empty=True)
        # One data row per sheet exercises the same rollover used for a full-size workbook.
        long_id = "A" * 32766 + "\U0001f9ec" + "T"
        with (self.calls / "records.tsv").open("a", encoding="utf-8", newline="") as out:
            csv.writer(out, delimiter="\t").writerow(["test.fa", long_id, 12, 0, 0, 0])
        dest = self.work / "large.xlsx"
        export_workbook(self.calls, dest, max_rows=2)
        book = load_workbook(dest, read_only=True)
        try:
            rows = [list(book[name].values)[1] for name in ("long_text", "long_text_2")]
            self.assertEqual([row[:4] for row in rows],
                             [("records_2", 2, "fasta_id", 1), ("records_2", 2, "fasta_id", 2)])
            self.assertEqual("".join(row[4] for row in rows), long_id)
        finally:
            book.close()
