"""Create per-array, role-aligned DNA sequence logos from TIGR-AS arrays.jsonl."""

import argparse
from collections import Counter, defaultdict
from html import escape
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET


BASES = "ACGT"
IUPAC = frozenset("ACGTRYSWKMBDHVN")
ROLES = {
    "dual": ("left_edge", "C1", "spacer1", "D1", "connection2", "C2", "spacer2", "D2", "right_edge"),
    "stem": ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm"),
}
LABEL = {"dual": "DR", "stem": "SL", "mixed": "mixed"}
RIGHT_ALIGNED = {"left_edge", "left_arm"}
COLORS = dict(A="#14804a", C="#2159ba", G="#bf7a00", T="#c83c42")
# Vector glyphs fill a 100 x 100 box. A transformed glyph occupies precisely
# its nucleotide's share of the stack, independently of browser font metrics.
GLYPHS = {
    "A": "M0 100L37 0H63L100 100H76L68 75H32L24 100ZM39 56H61L50 22Z",
    "C": "M98 23C87 8 73 0 52 0C20 0 0 22 0 50S20 100 52 100C73 100 89 91 99 75L80 63C74 74 65 81 52 81C34 81 23 69 23 50S34 19 52 19C64 19 73 24 79 35Z",
    "G": "M98 22C87 7 71 0 51 0C20 0 0 22 0 50S20 100 51 100C73 100 88 93 100 83V44H53V62H79V72C72 78 63 81 52 81C34 81 23 69 23 50S35 19 52 19C65 19 73 24 80 34Z",
    "T": "M0 0H100V20H62V100H38V20H0Z",
}


def unit_groups(array):
    groups = defaultdict(list)
    arch = array["architecture"]
    if arch not in LABEL or array["strand"] not in ("+", "-"):
        raise ValueError("expected an emitted architecture and a selected + or - strand")
    for unit in array["units"]:
        geometry = unit["geometry_architecture"] if arch == "mixed" else arch
        if geometry not in ROLES:
            raise ValueError(f"unrecognized unit geometry {geometry!r}")
        segments = unit["segments"]
        if not segments or set(segments) - set(ROLES[geometry]):
            raise ValueError(f"unrecognized {geometry} segment roles: {sorted(segments)}")
        oriented = {}
        for name, segment in segments.items():
            # Both strands' part sequences have already been oriented by the
            # detector. The coordinates are still forward genomic coordinates.
            sequence = segment["sequence"].upper()
            if len(sequence) != segment["end"] - segment["start"] or set(sequence) - IUPAC:
                raise ValueError(f"invalid segment sequence or span for {name}")
            oriented[name] = sequence
        groups[geometry].append(oriented)
    return groups


def aligned_columns(units, geometry):
    columns = []
    for role in ROLES[geometry]:
        sequences = [u.get(role, "") for u in units]
        width = max(map(len, sequences))
        for index in range(width):
            offset = width - index if role in RIGHT_ALIGNED else index + 1
            counts = Counter()
            for sequence in sequences:
                if offset > len(sequence):
                    counts["gap"] += 1
                else:
                    base = sequence[-offset] if role in RIGHT_ALIGNED else sequence[offset - 1]
                    counts[base if base in BASES else "ambiguous"] += 1
            columns.append((role, offset, counts))
    return columns


def logo_data(columns):
    try:
        import numpy as np
        import weblogo
    except ImportError as error:
        raise ValueError("WebLogo is required for sequence logos. Install with: python -m pip install weblogo") from error
    counts = np.array([[c[b] for b in BASES] for _, _, c in columns], dtype=int)
    alphabet = weblogo.unambiguous_dna_alphabet
    if counts.any():
        data = weblogo.LogoData.from_counts(alphabet, counts, prior=None)
    else:
        # WebLogo rejects an entirely empty count matrix in from_counts. A
        # panel with only ambiguous bases has no estimable letter stacks.
        zeros = np.zeros(len(columns))
        data = weblogo.LogoData(length=len(columns), alphabet=alphabet, counts=counts,
                                entropy=zeros, weight=zeros)
    return weblogo, data


def svg_logo(path, array, geometry, count, columns, data):
    step, left, per_line = 24, 62, 46
    width = max(560, left + step * min(per_line, len(columns)) + 18)
    rows = (len(columns) + per_line - 1) // per_line
    height = 64 + rows * 150
    root = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", width=str(width), height=str(height),
                      viewBox=f"0 0 {width} {height}", attrib={
                          "data-array-id": array["array_id"], "data-architecture": geometry,
                          "data-strand": array["strand"], "role": "img"})
    def item(parent, tag, **attrs):
        return ET.SubElement(parent, tag, {k: str(v) for k, v in attrs.items()})
    def label(x, y, value, size=11, **attrs):
        item(root, "text", x=x, y=y, fill="#263640", **{"font-family": "sans-serif", "font-size": size, **attrs}).text = str(value)
    title = f"{array['array_id']} · {LABEL[geometry]} · strand {array['strand']} · {count} units"
    item(root, "title").text = title
    item(root, "desc").text = "WebLogo information in bits. Called is the number of A/C/G/T observations. Each column has a count tooltip."
    item(root, "rect", x=0, y=0, width=width, height=height, fill="white")
    label(10, 21, title, 15)
    label(10, 40, "Role offsets start at 1. Left arm/edge count back from C1. Called = A/C/G/T observations.", 11)
    for start in range(0, len(columns), per_line):
        row = columns[start:start + per_line]
        y = 60 + (start // per_line) * 150
        baseline = y + 97
        for tick in range(3):
            pos = baseline - tick * 37
            label(left - 5, pos + 3, tick, **{"text-anchor": "end"})
            item(root, "line", x1=left, x2=left+step*len(row), y1=pos, y2=pos, stroke="#dce0e2")
        label(7, y + 53, "bits")
        label(7, baseline + 17, "offset")
        label(7, baseline + 34, "called")
        for i, (role, offset, counts) in enumerate(row):
            x = left + step * i
            if i == 0 or row[i-1][0] != role:
                span = next((j-i for j in range(i+1, len(row)) if row[j][0] != role), len(row)-i)
                label(x + step*span/2, y + 6, role, 10, **{
                    "text-anchor": "middle", "textLength": min(len(role)*5.5, span*step-2),
                    "lengthAdjust": "spacingAndGlyphs"})
                item(root, "line", x1=x, x2=x, y1=y+11, y2=baseline+36, stroke="#aeb9be")
            called = sum(counts[b] for b in BASES)
            group = item(root, "g", **{"data-role": role, "data-offset": offset,
                         **{"data-"+b.lower(): counts[b] for b in BASES},
                         "data-gap": counts["gap"], "data-ambiguous": counts["ambiguous"]})
            detail = ", ".join(f"{b}={counts[b]}" for b in BASES)
            item(group, "title").text = (f"{role} {offset}; {detail}; gap={counts['gap']}; "
                                         f"ambiguous={counts['ambiguous']}; called={called}/{count}")
            item(group, "rect", x=x, y=y+15, width=step, height=85, fill="white",
                 **{"fill-opacity": 0, "pointer-events": "all"})
            top = baseline
            bits = max(0.0, float(data.entropy[start+i]) / math.log(2))
            for base in sorted(BASES, key=lambda b: counts[b]):
                if counts[base] and bits > 0:
                    h = 37 * bits * counts[base] / called
                    top -= h
                    item(group, "path", d=GLYPHS[base], fill=COLORS[base], **{
                        "fill-rule": "evenodd", "transform": f"translate({x+2} {top:.4f}) scale({(step-4)/100} {h/100:.6f})"})
            for dy, value in ((17, offset), (34, called)):
                label(x+step/2, baseline+dy, value, 10, **{"text-anchor": "middle"})
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


def write_logos(folder, stem, array, geometry, units, columns):
    weblogo, data = logo_data(columns)
    # Keep PostScript labels literal even when an external record has an
    # unusual identifier. The HTML/SVG keep the complete identifier.
    array_label = "".join(c if c.isascii() and (c.isalnum() or c in "._-") else "_"
                          for c in array["array_id"])[:60]
    role_labels = [role if i == 0 or columns[i-1][0] != role else ""
                   for i, (role, _, _) in enumerate(columns)]
    options = weblogo.LogoOptions(unit_name="bits", scale_width=False, show_errorbars=False,
                                  logo_title=f"{array_label} - {LABEL[geometry]} - {len(units)} units",
                                  annotate=role_labels, xaxis_label="Labels mark the start of each role")
    eps = weblogo.eps_formatter(data, weblogo.LogoFormat(data, options))
    (folder / (stem + ".eps")).write_bytes(eps)
    svg_logo(folder / (stem + ".svg"), array, geometry, len(units), columns, data)


HEADER = """<!doctype html><html lang="en"><meta charset="utf-8"><title>TIGR-AS sequence logos</title>
<style>body{font:16px/1.5 system-ui,sans-serif;margin:2em;max-width:76em;color:#20323a}
table{border-collapse:collapse}td,th{text-align:left;padding:.35em .8em;border-bottom:1px solid #ccc}
img{display:block;max-width:100%;height:auto;margin:.8em 0}summary{cursor:pointer}
a{color:#175a86}p{max-width:75ch}</style><h1>TIGR-AS sequence logos</h1>
<p>Each logo compares units within one array and geometry. Mixed arrays are split by the geometry
assigned to each unit. All segments are shown along the selected strand, 5′ to 3′.</p>
<p>Each annotated role is aligned at its 5′ boundary, except left arms and left edges, which are aligned
at their 3′ boundary next to C1. Offsets count from that boundary. Shorter segments leave gaps.
Columns with the same offset represent the same distance from the annotated boundary.</p>
<p>WebLogo information content uses the observed A/C/G/T counts, uniform DNA background and no
pseudocounts or sample-size correction. Each stack spans 0–2 bits. Its width is fixed.
The SVG shows the called count per column. Hover over a column for individual counts, gaps and
ambiguous bases. Only A/C/G/T observations contribute to the stacks. EPS uses the native WebLogo renderer.</p>
<table><thead><tr><th>Array</th><th>Record</th><th>Locus (1-based, inclusive)</th><th>Array type</th><th>Strand</th><th>Unit geometry</th><th>Units</th><th>Logo</th></tr></thead><tbody>
"""


def create_report(source, output):
    source = source / "arrays.jsonl"
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"choose a new or empty report directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".weblogo-", dir=output.parent) as temporary:
        stage = Path(temporary) / "report"
        folder = stage / "logos"
        folder.mkdir(parents=True)
        index = stage / "index.html"
        n_arrays = n_logos = 0
        with source.open(encoding="utf-8") as handle, index.open("w", encoding="utf-8") as page:
            page.write(HEADER)
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                try:
                    array = json.loads(line)
                    n_arrays += 1
                    for geometry, units in sorted(unit_groups(array).items()):
                        columns = aligned_columns(units, geometry)
                        links = "No segment positions"
                        preview = ""
                        if columns:
                            stem = f"{n_arrays:06d}-{geometry}"
                            write_logos(folder, stem, array, geometry, units, columns)
                            links = f'<a href="logos/{stem}.svg">SVG</a> · <a href="logos/{stem}.eps">EPS</a>'
                            first = n_logos == 0
                            preview = (f'<tr><td colspan="8"><details{" open" if first else ""}>'
                                       f'<summary>View {LABEL[geometry]} sequence logo</summary>'
                                       f'<img src="logos/{stem}.svg" loading="{"eager" if first else "lazy"}"'
                                       f' alt="{escape(str(array["array_id"]))} {LABEL[geometry]} sequence logo">'
                                       '</details></td></tr>\n')
                            n_logos += 1
                        locus = f"{array['start'] + 1}–{array['end']}"
                        values = [array["array_id"], array["fasta_id"], locus, LABEL[array["architecture"]],
                                  array["strand"], LABEL[geometry], len(units)]
                        page.write("<tr>" + "".join(f"<td>{escape(str(v))}</td>" for v in values)
                                   + f"<td>{links}</td></tr>\n" + preview)
                except (KeyError, ValueError, TypeError) as error:
                    raise ValueError(f"{source}, line {line_number}: {error}") from error
            page.write(f"</tbody></table><p>{n_arrays} arrays; {n_logos} logos.</p></html>\n")
        if output.exists():
            output.rmdir()  # Succeeds only if still empty.
        stage.rename(output)
    return n_arrays, n_logos


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="TIGR-AS output directory containing arrays.jsonl")
    parser.add_argument("--out", type=Path, required=True, help="New or empty report directory")
    args = parser.parse_args()
    try:
        arrays, logos = create_report(args.input, args.out)
    except (OSError, ValueError) as error:
        parser.exit(1, f"weblogo_report: {error}\n")
    print(f"{args.out / 'index.html'} ({arrays} arrays, {logos} logos)")


if __name__ == "__main__":
    main()
