"""Check the released GenBank windows and their strand-oriented array FASTA."""
import unittest
from collections import defaultdict
from pathlib import Path

from tools.prepare_tigrsafari_input import read_loci


EXAMPLE = Path(__file__).resolve().parents[1] / "example"
COMPLEMENT = bytes.maketrans(b"ACGTRYSWKMBDHVN", b"TGCAYRSWMKVHDBN")


class ExampleFilesTest(unittest.TestCase):
    def test_array_spans_match_windows(self):
        # Index FASTA headers and byte positions so sequence memory stays bounded
        # by one window and its array, regardless of the order of the two files.
        by_locus = defaultdict(list)
        ids = set()
        with (EXAMPLE / "new_arrays.fa").open("rb") as fasta:
            for line in fasta:
                if line.startswith(b">"):
                    array_id, *tokens = line[1:].decode("ascii").split()
                    fields = dict(token.split("=", 1) for token in tokens)
                    self.assertEqual(len(fields), len(tokens), array_id)
                    self.assertNotIn(array_id, ids, array_id)
                    ids.add(array_id)
                    by_locus[fields["locus"]].append((array_id, fields, fasta.tell()))
                else:
                    self.assertTrue(ids, "Sequence encountered before the first FASTA header")

            self.assertEqual(len(ids), 6333)
            source_loci = set()
            for locus, dna, _, _, _ in read_loci(EXAMPLE / "new_arrays.gb"):
                source, separator, suffix = locus.rpartition("|")
                self.assertTrue(source and separator and suffix.isdecimal(), locus)
                self.assertNotIn(source, source_loci, locus)
                source_loci.add(source)
                offset = int(suffix)
                self.assertIn(locus, by_locus, locus)
                for array_id, fields, position in by_locus.pop(locus):
                    start = int(fields["start_1based"])
                    end = int(fields["end_1based"])
                    self.assertTrue(1 <= start <= end <= len(dna), array_id)
                    self.assertEqual(start + offset, int(fields["source_start_1based"]), array_id)
                    self.assertEqual(end + offset, int(fields["source_end_1based"]), array_id)
                    self.assertIn(fields["strand"], {"+", "-"}, array_id)
                    expected = dna[start - 1:end]
                    if fields["strand"] == "-":
                        expected = expected.translate(COMPLEMENT)[::-1]
                    fasta.seek(position)
                    lines = []
                    for line in fasta:
                        if line.startswith(b">"):
                            break
                        lines.append(line.rstrip(b"\r\n"))
                    self.assertEqual(b"".join(lines), expected, array_id)

        self.assertEqual(len(source_loci), 4366)
        self.assertFalse(by_locus, "FASTA contains loci absent from GenBank")
