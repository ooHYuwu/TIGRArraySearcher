"""Recreate the ten test windows from the TIGRSafari GenBank download."""

import argparse
import csv
from pathlib import Path
import sys

TEST = Path(__file__).resolve().parent
sys.path.insert(0, str(TEST.parent / "tools"))
from prepare_tigrsafari_input import read_loci


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("genbank", type=Path, help="Plain or gzip-compressed TIGRSafari GenBank file")
    parser.add_argument("--out", type=Path, default=TEST / "test.fa")
    args = parser.parse_args()
    with (TEST / "expected.tsv").open(encoding="utf-8", newline="") as handle:
        ids = [row["fasta_id"] for row in csv.DictReader(handle, delimiter="\t")]
    wanted = set(ids)
    sequences = {}
    for name, dna, *_ in read_loci(args.genbank):
        if name in wanted:
            if name in sequences:
                parser.error(f"Duplicate LOCUS in GenBank file: {name}")
            sequences[name] = dna
    missing = wanted.difference(sequences)
    if missing:
        parser.error("Missing LOCUS names: " + ", ".join(sorted(missing)))
    data = b"".join(b">" + name.encode("ascii") + b"\n" + sequences[name] + b"\n" for name in ids)
    if args.out.exists():
        if args.out.read_bytes() != data:
            parser.error(f"Existing file differs. Supply a new path with --out: {args.out}")
    else:
        with args.out.open("xb") as output:
            output.write(data)
    print(f"{args.out}: {len(ids)} windows")


if __name__ == "__main__":
    main()
