"""Prepare TIGR-AS FASTA and central-CDS inputs from a TIGRSafari GenBank file."""
import argparse
import gzip
import re
from pathlib import Path
from tempfile import TemporaryDirectory


def read_loci(path):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rb") as handle:
        lines = []
        for line in handle:
            if line.rstrip() != b"//":
                lines.append(line)
                continue
            record = b"".join(lines)
            lines.clear()
            header = re.match(rb"LOCUS\s+(\S+)\s+(\d+) bp\b", record)
            if header is None:
                raise ValueError("Missing TIGRSafari LOCUS header")
            name = header[1].decode("ascii")
            origin = re.search(rb"(?m)^ORIGIN\b[^\r\n]*\r?\n", record)
            if origin is None:
                raise ValueError(f"{name}: missing ORIGIN sequence")
            dna = re.sub(rb"[\s0-9]", b"", record[origin.end():]).upper()
            if len(dna) != int(header[2]) or re.fullmatch(rb"[ACGTRYSWKMBDHVN]+", dna) is None:
                raise ValueError(f"{name}: invalid sequence or mismatch with LOCUS length")
            central = re.findall(rb"(?m)^     CENTRAL\s+([^\r\n]+)", record[:origin.start()])
            if len(central) != 1:
                raise ValueError(f"{name}: expected one CENTRAL feature")
            location = central[0].strip().decode("ascii")
            strand = "-" if location.startswith("complement(") and location.endswith(")") else "+"
            span = location[11:-1] if strand == "-" else location
            bounds = re.fullmatch(r"(\d+)\.\.(\d+)", span)
            if bounds is None:
                raise ValueError(f"{name}: unsupported CENTRAL location {location}")
            start, end = int(bounds[1]), int(bounds[2])
            if not 1 <= start <= end <= len(dna):
                raise ValueError(f"{name}: CENTRAL is outside the sequence")
            yield name, dna, start, end, strand
        if b"".join(lines).strip():
            raise ValueError("Unterminated GenBank record")


def convert(source, destination, selected=()):
    selected = set(selected)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        raise FileExistsError(f"Choose a new output directory: {destination}")
    seen = set()
    with TemporaryDirectory(dir=destination.parent) as temp:
        prepared = Path(temp) / "inputs"
        prepared.mkdir()
        with (prepared / "windows.fna").open("wb") as fasta, (prepared / "central.tsv").open("w", encoding="utf-8", newline="\n") as tsv:
            tsv.write("fasta_id\tcds_start\tcds_end\tstrand\n")
            for name, dna, start, end, strand in read_loci(source):
                if selected and name not in selected:
                    continue
                if name in seen:
                    raise ValueError(f"{name}: duplicate LOCUS name")
                seen.add(name)
                fasta.write(b">" + name.encode("ascii") + b"\n" + dna + b"\n")
                tsv.write(f"{name}\t{start}\t{end}\t{strand}\n")
        missing = selected - seen
        if missing:
            raise ValueError(f"Requested LOCUS names missing: {', '.join(sorted(missing))}")
        if not seen:
            raise ValueError("No TIGRSafari GenBank records")
        prepared.rename(destination)
    print(f"Wrote {len(seen):,} loci to {destination}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("genbank", type=Path, help="Plain or gzip-compressed TIGRSafari GenBank file")
    p.add_argument("outdir", type=Path, help="New directory for windows.fna and central.tsv")
    p.add_argument("--locus", action="append", default=[], metavar="LOCUS_ID", help="Export only this LOCUS name; repeat for more loci")
    args = p.parse_args()
    convert(args.genbank, args.outdir, args.locus)
