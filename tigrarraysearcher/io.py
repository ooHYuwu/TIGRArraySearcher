"""FASTA and optional family-associated CDS input."""
import csv
import gzip
from pathlib import Path

_FASTA_WHITESPACE = str.maketrans("", "", " \t\r\n")


def read_fasta(path):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    seen = set()
    with opener(path, "rt", encoding="utf-8-sig") as handle:
        header = handle.readline()
        while header:
            if not header.startswith(">"):
                raise ValueError(f"Expected a FASTA header at the start of {path}")
            fields = header[1:].split(None, 1)
            if not fields:
                raise ValueError(f"Empty FASTA ID in {path}")
            record_id = fields[0]
            if record_id in seen:
                raise ValueError(f"Duplicate FASTA ID in {path}: {record_id}")
            seen.add(record_id)
            lines = []
            header = ""
            for line in handle:
                if line.startswith(">"):
                    header = line
                    break
                lines.append(line)
            sequence = "".join(lines).translate(_FASTA_WHITESPACE)
            if not sequence.isascii():
                raise ValueError(f"Invalid nucleotide symbols in {path}, record {record_id}: non-ASCII sequence")
            sequence = sequence.upper().replace("U", "T")
            if not sequence:
                raise ValueError(f"Empty FASTA sequence in {path}: {record_id}")
            invalid = sorted(set(sequence) - set("ACGTRYSWKMBDHVN"))
            if invalid:
                raise ValueError(f"Invalid nucleotide symbols in {path}, record {record_id}: {invalid}")
            yield record_id, sequence
    if not seen:
        raise ValueError(f"No FASTA records in {path}")


def read_cds(path):
    """Read 1-based closed TSV. Rows are annotations, not a Tas classifier."""
    rows = []
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"fasta_id", "cds_start", "cds_end", "strand"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"CDS TSV requires {sorted(required)}")
        if len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"Duplicate CDS TSV column name in {path}")
        for row in reader:
            location = f"{path}, line {reader.line_num}"
            if None in row or any(row.get(key) is None or not row[key].strip() for key in required):
                raise ValueError(f"Missing required values or extra TSV fields in CDS row at {location}")
            try:
                start, end = int(row["cds_start"]) - 1, int(row["cds_end"])
            except ValueError as error:
                raise ValueError(f"CDS coordinates must be integers at {location}") from error
            if start < 0 or end <= start:
                raise ValueError(f"Invalid CDS interval at {location}: expected 1 <= cds_start <= cds_end")
            strand = {"1": "+", "0": "-", "-1": "-", "+": "+", "-": "-", ".": "."}.get(row["strand"].strip())
            if strand is None:
                raise ValueError(f"Invalid CDS strand at {location}: expected 1, 0, -1, +, -, or .")
            rows.append({"fasta_id": row["fasta_id"], "start": start, "end": end,
                         "strand": strand, "protein_id": row.get("protein_id") or "",
                         "source_file": (row.get("fasta_file") or "").replace("\\", "/").split("/")[-1]})
    return rows


def match_cds(rows, fasta, record_id, length):
    def uncompressed_name(path):
        name = Path(path).name
        return name[:-3] if name.lower().endswith(".gz") else name

    selected = [r for r in rows if r["fasta_id"] == record_id and
                (not r["source_file"] or uncompressed_name(r["source_file"]) == uncompressed_name(fasta))]
    for row in selected:
        if row["end"] > length:
            raise ValueError(f"CDS extends beyond FASTA {record_id}: {row['end']} > {length}")
    return selected
