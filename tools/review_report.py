"""Create an interactive HTML sequence and role-aligned logo review report from TIGR-AS outputs."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory


BASES = "ACGT"
IUPAC = frozenset("ACGTRYSWKMBDHVN")
ROLES = {
    "dual": ("left_edge", "C1", "spacer1", "D1", "connection2", "C2", "spacer2", "D2", "right_edge"),
    "stem": ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm"),
}
LABEL = {"dual": "DR", "stem": "SL", "mixed": "mixed"}
RIGHT_ALIGNED = {"left_edge", "left_arm"}
DNA_COMPLEMENT = str.maketrans("ACGTUacgtuNn", "TGCAAtgcaaNn")


def revcomp(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


def median_value(values: list[int]) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    mid = len(ordered) // 2
    if len(ordered) % 2 == 1:
        return float(ordered[mid])
    return (ordered[mid - 1] + ordered[mid]) / 2.0


def safe_js_json(obj: object) -> str:
    """Serialize to compact JSON safe against </script> termination and U+2028/U+2029."""
    return (
        json.dumps(obj, ensure_ascii=False, separators=(",", ":"))
        .replace("</", "<\\/")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def validate_and_extract_units(array: dict) -> tuple[list[list], set[str], set[str], Counter, Counter]:
    """Validate array structure and extract compact unit records in emitted unit_index order."""
    arch = array.get("architecture")
    strand = array.get("strand")
    if arch not in LABEL or strand not in ("+", "-"):
        raise ValueError("expected an emitted architecture and a selected + or - strand")
    start0 = int(array["start"])
    end0 = int(array["end"])
    if start0 < 0 or end0 < start0:
        raise ValueError(f"invalid array coordinates [{start0}, {end0})")

    units_raw = array.get("units")
    if not isinstance(units_raw, list) or not units_raw:
        raise ValueError("expected a nonempty units list")

    wc_pairs = {"AT", "TA", "GC", "CG"}
    wb_pairs = {"GT", "TG"}

    units_out: list[list] = []
    sp1_set: set[str] = set()
    sp2_set: set[str] = set()
    c_counts: Counter[str] = Counter()
    d_counts: Counter[str] = Counter()

    for unit_index, unit in enumerate(units_raw, 1):
        geometry = unit["geometry_architecture"] if arch == "mixed" else arch
        if geometry not in ROLES:
            raise ValueError(f"unrecognized unit geometry {geometry!r}")
        us0 = int(unit["start"])
        ue0 = int(unit["end"])
        if us0 < 0 or ue0 < us0:
            raise ValueError(f"invalid unit coordinates [{us0}, {ue0})")

        segments = unit.get("segments")
        if not isinstance(segments, dict) or not segments or set(segments) - set(ROLES[geometry]):
            raise ValueError(f"unrecognized {geometry} segment roles: {sorted(segments or ())}")

        role_names = ROLES[geometry]
        seg_seqs: list[str] = []
        for name in role_names:
            if name not in segments:
                raise ValueError(f"missing {geometry} segment role {name!r}")
            segment = segments[name]
            seq = str(segment["sequence"]).upper().replace("U", "T")
            s_start = int(segment["start"])
            s_end = int(segment["end"])
            if len(seq) != s_end - s_start or set(seq) - IUPAC:
                raise ValueError(f"invalid segment sequence or span for {name}")
            seg_seqs.append(seq)

        sp1_set.add(seg_seqs[2])
        sp2_set.add(seg_seqs[6])
        if seg_seqs[1]:
            c_counts[seg_seqs[1]] += 1
        if seg_seqs[5]:
            c_counts[seg_seqs[5]] += 1
        if seg_seqs[3]:
            d_counts[seg_seqs[3]] += 1
        if seg_seqs[7]:
            d_counts[seg_seqs[7]] += 1

        pair_mask = ""
        if geometry == "stem":
            left_arm, right_arm = seg_seqs[0], seg_seqs[8]
            arm_len = min(len(left_arm), len(right_arm))
            codes = []
            for i in range(arm_len):
                bp = left_arm[i] + right_arm[len(right_arm) - 1 - i]
                codes.append("2" if bp in wc_pairs else ("1" if bp in wb_pairs else "0"))
            pair_mask = "".join(codes)

        units_out.append([
            unit_index,                      # 0: 1-based unit_index
            us0 + 1,                         # 1: 1-based inclusive start
            ue0,                             # 2: 1-based inclusive end
            1 if geometry == "stem" else 0,  # 3: geometry code (1=stem/SL, 0=dual/DR)
            seg_seqs,                        # 4: 9 oriented segment sequences in 5'->3' order
            pair_mask,                       # 5: SL antiparallel arm pairing mask ("" for DR)
        ])

    return units_out, sp1_set, sp2_set, c_counts, d_counts


def load_optional_cds(cds_path: Path) -> dict[str, list[tuple[int, int, str]]]:
    """Load an optional 1-based inclusive CDS TSV table (matching tigr-array-searcher --cds)."""
    cds_by_id: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    with cds_path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"{cds_path}: expected a TSV header row")
        fields = set(reader.fieldnames)
        id_col = next((c for c in ("fasta_id", "record_id", "seqid", "id") if c in fields), None)
        s_col = next((c for c in ("cds_start", "start_1based", "start") if c in fields), None)
        e_col = next((c for c in ("cds_end", "end_1based", "end") if c in fields), None)
        st_col = "strand" if "strand" in fields else None
        if not (id_col and s_col and e_col):
            raise ValueError(f"{cds_path}: unrecognized CDS TSV columns {reader.fieldnames!r}")
        for line_no, row in enumerate(reader, 2):
            try:
                fid = row[id_col].strip()
                cs = int(row[s_col])
                ce = int(row[e_col])
                if cs < 1 or ce < cs:
                    raise ValueError(f"invalid 1-based CDS bounds {cs}..{ce}")
                cst = (row[st_col] or "+").strip() if st_col else "+"
                if cst in ("1", "+1"):
                    cst = "+"
                elif cst == "-1":
                    cst = "-"
                if cst not in ("+", "-"):
                    raise ValueError(f"invalid CDS strand {cst!r}")
                cds_by_id[fid].append((cs, ce, cst))
            except (KeyError, TypeError, ValueError) as exc:
                raise ValueError(f"{cds_path}, line {line_no}: {exc}") from exc
    return cds_by_id


def compute_cds_context(
    arr_strand: str,
    units_out: list[list],
    cds_list: list[tuple[int, int, str]],
) -> dict | None:
    if not cds_list:
        return None
    best = None
    for cs, ce, cst in cds_list:
        n_5p = n_in = n_3p = ov_nt = 0
        min_d = None
        for u in units_out:
            us, ue = u[1], u[2]
            ov = max(0, min(ue, ce) - max(us, cs) + 1)
            if ov > 0:
                n_in += 1
                ov_nt += ov
                d = 0
            elif ue < cs:
                d = cs - ue
                if cst == "+":
                    n_5p += 1
                else:
                    n_3p += 1
            else:
                d = us - ce
                if cst == "+":
                    n_3p += 1
                else:
                    n_5p += 1
            if min_d is None or d < min_d:
                min_d = d
        rank_key = (min_d if min_d is not None else 0, -ov_nt)
        if best is None or rank_key < best[0]:
            if n_in == 0 and n_5p > 0 and n_3p == 0:
                topo = "5p_upstream"
            elif n_in == 0 and n_3p > 0 and n_5p == 0:
                topo = "3p_downstream"
            elif n_in == 0 and n_5p > 0 and n_3p > 0:
                topo = "flanking_both"
            elif n_in == len(units_out):
                topo = "inside_cds"
            else:
                topo = "partial_cds_overlap"
            best = (
                rank_key,
                {
                    "cds_s": cs,
                    "cds_e": ce,
                    "cds_st": cst,
                    "same_st": 1 if arr_strand == cst else 0,
                    "topo": topo,
                    "dist": min_d if min_d is not None else 0,
                    "ov_nt": ov_nt,
                },
            )
    return best[1] if best else None


HTML_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>TIGR-AS interactive array review</title>
<style>
  :root {
    --bg: #f1f5f9;
    --surface: #ffffff;
    --border: #cbd5e1;
    --border-light: #e2e8f0;
    --text: #0f172a;
    --text-muted: #475569;
    --text-light: #64748b;
    --primary: #1d4ed8;

    --r-arm-bg: #ccfbf1;  --r-arm-fg: #115e59;  --r-arm-bd: #5eead4;
    --r-edge-bg: #e2e8f0; --r-edge-fg: #334155; --r-edge-bd: #cbd5e1;
    --r-c-bg: #ffe4e6;    --r-c-fg: #be123c;    --r-c-bd: #fda4af;
    --r-sp1-bg: #dbeafe;  --r-sp1-fg: #1e40af;  --r-sp1-bd: #93c5fd;
    --r-d-bg: #fef3c7;    --r-d-fg: #b45309;    --r-d-bd: #fcd34d;
    --r-mid-bg: #ede9fe;  --r-mid-fg: #5b21b6;  --r-mid-bd: #c4b5fd;
    --r-sp2-bg: #dcfce7;  --r-sp2-fg: #166534;  --r-sp2-bd: #86efac;

    --cell-w: 16px;
    --role-gap: 6px;
    --row-label-w: 146px;
  }

  * { box-sizing: border-box; }
  body {
    margin: 0;
    background: var(--bg);
    color: var(--text);
    font: 13px/1.45 system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
  }

  .topbar {
    position: sticky;
    top: 0;
    z-index: 100;
    background: rgba(255, 255, 255, 0.97);
    backdrop-filter: blur(8px);
    border-bottom: 1px solid var(--border);
    box-shadow: 0 2px 10px rgba(15, 23, 42, 0.05);
    padding: 10px 18px 8px;
  }
  .topbar-row1 {
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
    flex-wrap: wrap;
    margin-bottom: 8px;
  }
  .brand { display: flex; align-items: baseline; gap: 10px; flex-wrap: wrap; }
  .brand h1 { margin: 0; font-size: 17px; font-weight: 700; color: #0f172a; }
  .brand .sub { font-size: 12px; color: var(--text-light); }

  .audit-summary-bar { display: flex; align-items: center; gap: 7px; flex-wrap: wrap; }
  .stat-pill {
    padding: 3px 9px;
    border-radius: 999px;
    font-size: 12px;
    font-weight: 600;
    background: #f1f5f9;
    color: #334155;
    border: 1px solid #cbd5e1;
  }
  .stat-pill.pass { background: #dcfce7; color: #166534; border-color: #86efac; }
  .stat-pill.flag { background: #fef3c7; color: #92400e; border-color: #fcd34d; }
  .stat-pill.rej  { background: #ffe4e6; color: #9f1239; border-color: #fda4af; }

  .btn {
    padding: 5px 10px;
    border-radius: 6px;
    border: 1px solid var(--border);
    background: #ffffff;
    color: var(--text);
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }
  .btn:hover { background: #f8fafc; border-color: #94a3b8; }
  .btn.primary { background: var(--primary); color: #fff; border-color: var(--primary); }
  .btn.primary:hover { background: #1e40af; }

  .filter-bar { display: flex; align-items: center; gap: 6px; flex-wrap: wrap; margin-bottom: 8px; }
  .preset-pill {
    padding: 4px 10px;
    border-radius: 6px;
    border: 1px solid #cbd5e1;
    background: #f8fafc;
    color: #334155;
    font-size: 12px;
    cursor: pointer;
    font-weight: 500;
  }
  .preset-pill:hover { background: #e2e8f0; }
  .preset-pill.active { background: #0f172a; color: #ffffff; border-color: #0f172a; font-weight: 600; }

  .controls-row {
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
    padding-top: 6px;
    border-top: 1px dashed #e2e8f0;
  }
  .controls-row input[type="text"], .controls-row select {
    padding: 4px 8px;
    border-radius: 5px;
    border: 1px solid #cbd5e1;
    font-size: 12px;
    background: #fff;
    color: #0f172a;
  }
  .controls-row input[type="text"] { width: 240px; }

  .legend-bar {
    display: flex;
    align-items: center;
    gap: 7px;
    flex-wrap: wrap;
    margin-top: 7px;
    padding-top: 6px;
    border-top: 1px solid #e2e8f0;
    font-size: 11.5px;
  }
  .legend-title { font-weight: 700; color: #334155; margin-right: 2px; }
  .role-chip {
    display: inline-flex;
    align-items: center;
    padding: 2px 7px;
    border-radius: 4px;
    font-weight: 600;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 11px;
    border: 1px solid transparent;
  }
  .rc-arm  { background: var(--r-arm-bg);  color: var(--r-arm-fg);  border-color: var(--r-arm-bd); }
  .rc-edge { background: var(--r-edge-bg); color: var(--r-edge-fg); border-color: var(--r-edge-bd); }
  .rc-c    { background: var(--r-c-bg);    color: var(--r-c-fg);    border-color: var(--r-c-bd); }
  .rc-sp1  { background: var(--r-sp1-bg);  color: var(--r-sp1-fg);  border-color: var(--r-sp1-bd); }
  .rc-d    { background: var(--r-d-bg);    color: var(--r-d-fg);    border-color: var(--r-d-bd); }
  .rc-mid  { background: var(--r-mid-bg);  color: var(--r-mid-fg);  border-color: var(--r-mid-bd); }
  .rc-sp2  { background: var(--r-sp2-bg);  color: var(--r-sp2-fg);  border-color: var(--r-sp2-bd); }

  .layout { display: grid; grid-template-columns: 265px 1fr; min-height: calc(100vh - 158px); }
  @media (max-width: 1024px) {
    .layout { grid-template-columns: 1fr; }
    .sidebar { display: none; }
  }

  .sidebar {
    background: #ffffff;
    border-right: 1px solid var(--border);
    height: calc(100vh - 158px);
    position: sticky;
    top: 158px;
    display: flex;
    flex-direction: column;
  }
  .sidebar-hdr {
    padding: 8px 12px;
    font-weight: 700;
    font-size: 12px;
    color: #334155;
    border-bottom: 1px solid #e2e8f0;
    background: #f8fafc;
    display: flex;
    justify-content: space-between;
    align-items: center;
  }
  .sidebar-list { overflow-y: auto; flex: 1; padding: 4px; }
  .sb-item {
    padding: 6px 8px;
    border-radius: 5px;
    cursor: pointer;
    display: flex;
    flex-direction: column;
    gap: 2px;
    border-bottom: 1px solid #f1f5f9;
    font-size: 11.5px;
  }
  .sb-item:hover { background: #f1f5f9; }
  .sb-item-top { display: flex; align-items: center; justify-content: space-between; font-weight: 600; }
  .sb-arch { font-size: 10px; padding: 1px 5px; border-radius: 3px; font-weight: 700; }
  .sb-arch.dual { background: #dbeafe; color: #1d4ed8; }
  .sb-arch.stem { background: #ccfbf1; color: #0f766e; }
  .sb-arch.mixed { background: #ede9fe; color: #6d28d9; }

  .main-feed { padding: 16px 20px 60px; overflow-x: hidden; }
  .pager-bar {
    display: flex;
    align-items: center;
    justify-content: space-between;
    background: #ffffff;
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 8px 14px;
    margin-bottom: 14px;
    flex-wrap: wrap;
    gap: 10px;
  }

  .array-card {
    background: var(--surface);
    border: 1.5px solid var(--border);
    border-radius: 10px;
    margin-bottom: 20px;
    box-shadow: 0 1px 4px rgba(15, 23, 42, 0.04);
    overflow: hidden;
  }
  .array-card.audit-pass { border-color: #22c55e; box-shadow: 0 0 0 1px #bbf7d0; }
  .array-card.audit-flag { border-color: #f59e0b; box-shadow: 0 0 0 1px #fde68a; }
  .array-card.audit-reject { border-color: #f43f5e; opacity: 0.78; }

  .card-hdr {
    padding: 11px 16px;
    background: #f8fafc;
    border-bottom: 1px solid var(--border-light);
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    gap: 12px;
    flex-wrap: wrap;
  }
  .card-title-group { display: flex; flex-direction: column; gap: 5px; }
  .card-title-line { display: flex; align-items: center; gap: 8px; flex-wrap: wrap; }
  .rank-num { font-weight: 800; color: #64748b; font-size: 13px; }
  .array-id { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 15px; font-weight: 700; color: #0f172a; }
  .badge { display: inline-block; padding: 2px 7px; border-radius: 4px; font-size: 11px; font-weight: 600; }
  .badge.dual { background: #2159ba; color: #fff; }
  .badge.stem { background: #0d9488; color: #fff; }
  .badge.mixed { background: #7c3aed; color: #fff; }
  .badge.compact { background: #dcfce7; color: #166534; }
  .badge.dispersed { background: #f1f5f9; color: #475569; }
  .badge.hc { background: #ede9fe; color: #5b21b6; border: 1px solid #c4b5fd; }

  .meta-line { font-size: 11.5px; color: var(--text-muted); display: flex; align-items: center; gap: 12px; flex-wrap: wrap; }
  .mono { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; }

  .audit-actions { display: flex; align-items: center; gap: 6px; flex-wrap: wrap; }
  .audit-btn {
    padding: 4px 10px;
    border-radius: 5px;
    border: 1px solid #cbd5e1;
    background: #fff;
    font-size: 12px;
    font-weight: 600;
    cursor: pointer;
  }
  .audit-btn.pass.selected { background: #16a34a; color: #fff; border-color: #16a34a; }
  .audit-btn.flag.selected { background: #d97706; color: #fff; border-color: #d97706; }
  .audit-btn.rej.selected  { background: #e11d48; color: #fff; border-color: #e11d48; }
  .note-input { padding: 4px 8px; border: 1px solid #cbd5e1; border-radius: 5px; font-size: 12px; width: 160px; }

  .locus-bar-wrap {
    padding: 6px 16px;
    background: #ffffff;
    border-bottom: 1px solid #f1f5f9;
    display: flex;
    align-items: center;
    gap: 10px;
  }
  .locus-label { font-size: 11px; color: #64748b; white-space: nowrap; width: 134px; flex-shrink: 0; }

  .seq-logo-scroll { overflow-x: auto; padding: 12px 16px 14px; background: #ffffff; }
  .aligned-header-row, .aligned-unit-row { display: flex; align-items: center; white-space: nowrap; }
  .aligned-header-row { margin-bottom: 4px; padding-bottom: 4px; border-bottom: 1px solid #e2e8f0; }

  .row-meta-left {
    width: var(--row-label-w);
    flex-shrink: 0;
    display: flex;
    align-items: center;
    gap: 6px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 11.5px;
    color: #334155;
    padding-right: 8px;
  }
  .u-idx { font-weight: 700; color: #0f172a; min-width: 34px; }
  .u-coord { color: #64748b; font-size: 10.5px; }

  .role-col-hdr {
    display: inline-flex;
    justify-content: center;
    align-items: center;
    margin-right: var(--role-gap);
    font-size: 10.5px;
    font-weight: 700;
    padding: 2px 0;
    border-radius: 3px;
    overflow: hidden;
  }
  .aligned-unit-row { padding: 2px 0; border-radius: 4px; }
  .aligned-unit-row:hover { background: #f8fafc; }

  .role-seg {
    display: inline-flex;
    align-items: center;
    margin-right: var(--role-gap);
    border-radius: 3px;
    border: 1px solid transparent;
    height: 22px;
  }
  .nt-cell {
    width: var(--cell-w);
    height: 20px;
    display: inline-flex;
    align-items: center;
    justify-content: center;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 13px;
    font-weight: 700;
    line-height: 1;
    user-select: text;
  }
  .nt-cell.pad { color: rgba(100, 116, 139, 0.35); font-weight: 400; }
  .nt-cell.box-mismatch {
    text-decoration: underline wavy rgba(190, 18, 60, 0.65);
    background: rgba(255, 255, 255, 0.55);
    border-radius: 2px;
  }
  .nt-cell.wc-pair { box-shadow: inset 0 -2.5px 0 #0d9488; }
  .nt-cell.gu-pair { box-shadow: inset 0 -2.5px 0 #f59e0b; }

  .row-meta-right {
    padding-left: 8px;
    font-size: 11px;
    color: #64748b;
    display: inline-flex;
    align-items: center;
    gap: 8px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }
  .gap-tag { padding: 1px 5px; border-radius: 3px; background: #f1f5f9; color: #475569; font-size: 10.5px; }
  .gap-tag.zero { background: #dcfce7; color: #166534; }
  .gap-tag.far  { background: #fef3c7; color: #92400e; }

  .inter-gap-row {
    margin-left: var(--row-label-w);
    padding: 1px 8px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
    font-size: 10.5px;
    color: #64748b;
    border-left: 2px solid #cbd5e1;
    margin: 1px 0;
  }

  .cont-unit-row {
    display: flex;
    align-items: center;
    padding: 2.5px 0;
    white-space: nowrap;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace;
  }
  .cont-seq-line { display: inline-flex; align-items: center; font-size: 13.5px; font-weight: 700; letter-spacing: 0.5px; }
  .cont-seg { padding: 1px 3px; border-top: 1px solid transparent; border-bottom: 1px solid transparent; }
  .cont-seg:first-child { border-top-left-radius: 4px; border-bottom-left-radius: 4px; border-left: 1px solid transparent; }
  .cont-seg:last-child  { border-top-right-radius: 4px; border-bottom-right-radius: 4px; border-right: 1px solid transparent; }

  .logo-section { margin-top: 10px; padding-top: 10px; border-top: 1px dashed #cbd5e1; }
  .logo-caption {
    font-size: 11.5px;
    font-weight: 600;
    color: #475569;
    margin-bottom: 4px;
    display: flex;
    align-items: center;
    gap: 12px;
    flex-wrap: wrap;
  }

  .notice-banner {
    background: #fffbeb;
    border: 1px solid #fde68a;
    color: #92400e;
    padding: 8px 14px;
    border-radius: 8px;
    margin-bottom: 14px;
    font-size: 12px;
  }

  #tooltip {
    position: fixed;
    z-index: 9999;
    pointer-events: none;
    background: rgba(15, 23, 42, 0.95);
    color: #f8fafc;
    padding: 7px 10px;
    border-radius: 6px;
    font-size: 11.5px;
    line-height: 1.45;
    box-shadow: 0 4px 14px rgba(0, 0, 0, 0.22);
    display: none;
    max-width: 420px;
    font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, sans-serif;
  }
</style>
</head>
<body>

<div id="tooltip"></div>

<div class="topbar">
  <div class="topbar-row1">
    <div class="brand">
      <h1>TIGR-AS interactive array review</h1>
      <span class="sub" id="runSubtitle">Loading...</span>
    </div>
    <div class="audit-summary-bar">
      <span class="stat-pill" id="statShowing">Loading...</span>
      <span class="stat-pill pass" id="statPass">Pass: 0</span>
      <span class="stat-pill flag" id="statFlag">Flag: 0</span>
      <span class="stat-pill rej" id="statRej">Reject: 0</span>
      <label class="btn" style="margin:0;" title="Open any local TIGR-AS arrays.jsonl file in the browser (client-side only)">
        Load arrays.jsonl
        <input type="file" id="localJsonlInput" accept=".jsonl,.json" style="display:none" onchange="loadLocalArraysJsonl(event)">
      </label>
      <button class="btn primary" onclick="exportAuditTSV()" title="Export all reviewed or annotated arrays as a TSV file">Export Review TSV</button>
      <label class="btn" style="margin:0;" title="Import a previously saved review TSV">
        Import TSV
        <input type="file" id="importFile" accept=".tsv,.txt" style="display:none" onchange="importAuditTSV(event)">
      </label>
    </div>
  </div>

  <div class="filter-bar" id="presetBar">
    <button class="preset-pill active" data-preset="all" id="pillAll">All</button>
    <button class="preset-pill" data-preset="compact" id="pillCompact">Compact tandem (gap ≤ 150 nt)</button>
    <button class="preset-pill" data-preset="hc" id="pillHc">High-diversity compact</button>
    <button class="preset-pill" data-preset="proximal" id="pillProximal" style="display:none;">Cis-proximal to CDS (≤ 1.5 kb)</button>
    <button class="preset-pill" data-preset="dual" id="pillDual">DR</button>
    <button class="preset-pill" data-preset="stem" id="pillStem">SL</button>
    <button class="preset-pill" data-preset="mixed" id="pillMixed">mixed</button>
  </div>

  <div class="controls-row">
    <input type="text" id="searchInput" placeholder="Search array_id / fasta_id / source_file / box motif (e.g. CCA)..." oninput="onFilterChange()">
    <select id="cdsStrandFilter" onchange="onFilterChange()" style="display:none;">
      <option value="">All CDS strand relations</option>
      <option value="same">Same strand as CDS</option>
      <option value="opp">Opposite strand to CDS</option>
    </select>
    <select id="auditFilter" onchange="onFilterChange()">
      <option value="">All review states</option>
      <option value="unreviewed">Unreviewed</option>
      <option value="pass">✓ Pass</option>
      <option value="flag">? Flag</option>
      <option value="reject">✕ Reject</option>
    </select>
    <select id="sortSelect" onchange="onFilterChange()">
      <option value="default">Sort: Emitted order</option>
      <option value="compact_units">Sort: Compact &amp; Units ↓</option>
      <option value="units_desc">Sort: Units (High → Low)</option>
      <option value="uniq_desc">Sort: Spacer uniqueness ↓</option>
      <option value="span_asc">Sort: Span (Compact → Wide)</option>
      <option value="dist_asc" id="optSortDist" style="display:none;">Sort: Distance to CDS ↑</option>
      <option value="id_asc">Sort: Array ID (A → Z)</option>
    </select>
    <select id="seqModeSelect" onchange="renderCurrentPage()">
      <option value="aligned">View: Role-aligned columns (aligned with logo)</option>
      <option value="continuous">View: Continuous colored sequence</option>
    </select>
    <select id="unitOrderSelect" onchange="renderCurrentPage()">
      <option value="5to3">Order: 5′→3′ selected strand</option>
      <option value="index">Order: Emitted unit_index</option>
      <option value="genomic">Order: Genomic start ascending</option>
    </select>
    <label style="display:inline-flex;align-items:center;gap:4px;font-size:12px;cursor:pointer;">
      <input type="checkbox" id="showGapsChk" onchange="renderCurrentPage()"> Show inter-unit gap DNA
    </label>
    <label style="display:inline-flex;align-items:center;gap:4px;font-size:12px;cursor:pointer;" title="Scale column information content by called / max_called (matching WebLogo weight scaling for gapped positions)">
      <input type="checkbox" id="weightLogoChk" checked onchange="renderCurrentPage()"> Scale gapped columns
    </label>
  </div>

  <div class="legend-bar">
    <span class="legend-title">5′→3′ Roles:</span>
    <span class="role-chip rc-arm" title="SL arms; teal underline = Watson-Crick pair, amber underline = G·U pair">left_arm / right_arm (SL)</span>
    <span class="role-chip rc-edge" title="DR assigned outer edges">left_edge / right_edge (DR)</span>
    <span class="role-chip rc-c">C1</span>
    <span class="role-chip rc-sp1">spacer1</span>
    <span class="role-chip rc-d">D1</span>
    <span class="role-chip rc-mid">internal / connection2</span>
    <span class="role-chip rc-c">C2</span>
    <span class="role-chip rc-sp2">spacer2</span>
    <span class="role-chip rc-d">D2</span>
    <span style="margin-left:auto;font-size:11px;color:#64748b;">Logo bases: <b style="color:#14804a">A</b> <b style="color:#2159ba">C</b> <b style="color:#bf7a00">G</b> <b style="color:#c83c42">T</b> (0–2 bits)</span>
  </div>
</div>

<div class="layout">
  <aside class="sidebar">
    <div class="sidebar-hdr">
      <span>Arrays</span>
      <span id="sidebarCount">0</span>
    </div>
    <div class="sidebar-list" id="sidebarList"></div>
  </aside>

  <main class="main-feed">
    <div id="statusBanner"></div>

    <div class="pager-bar">
      <div style="display:flex;align-items:center;gap:8px;">
        <button class="btn" onclick="changePage(-1)">← Prev</button>
        <span id="pageInfo" style="font-weight:700;">Page 1 / 1</span>
        <button class="btn" onclick="changePage(1)">Next →</button>
      </div>
      <div style="display:flex;align-items:center;gap:8px;">
        <span style="color:#64748b;font-size:12px;">Per page:</span>
        <select id="pageSizeSelect" onchange="onPageSizeChange()">
          <option value="15" selected>15</option>
          <option value="30">30</option>
          <option value="50">50</option>
          <option value="100">100</option>
        </select>
      </div>
    </div>

    <div id="cardsContainer"></div>

    <div class="pager-bar">
      <div style="display:flex;align-items:center;gap:8px;">
        <button class="btn" onclick="changePage(-1)">← Prev</button>
        <span id="pageInfoBottom" style="font-weight:700;">Page 1 / 1</span>
        <button class="btn" onclick="changePage(1)">Next →</button>
      </div>
      <button class="btn" onclick="window.scrollTo({top:0,behavior:'smooth'})">↑ Top</button>
    </div>
  </main>
</div>

<!--__DATA_SCRIPTS__-->
<script>
(function() {
  let MANIFEST = window.TIGR_PORTAL_MANIFEST || { version: "", status: "completed", records: 0, has_cds: false, storage_key: "tigr_as_review_v1" };
  let ALL_ARRAYS = window.TIGR_ARRAYS_DATA || [];
  let STORAGE_KEY = MANIFEST.storage_key || "tigr_as_review_v1";
  let auditStore = {};

  function loadAuditStore() {
    try { auditStore = JSON.parse(localStorage.getItem(STORAGE_KEY) || "{}"); }
    catch (e) { auditStore = {}; }
  }
  loadAuditStore();

  const DR_ROLES = ["left_edge", "C1", "spacer1", "D1", "connection2", "C2", "spacer2", "D2", "right_edge"];
  const SL_ROLES = ["left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm"];
  const ARCH_LABEL = { dual: "DR", stem: "SL", mixed: "mixed" };
  const RIGHT_ALIGNED = new Set(["left_edge", "left_arm"]);
  const ROLE_SHORT = {
    left_arm: "left_arm", right_arm: "right_arm",
    left_edge: "left_edge", right_edge: "right_edge",
    C1: "C1", spacer1: "spacer1", D1: "D1",
    connection2: "conn2", internal: "internal",
    C2: "C2", spacer2: "spacer2", D2: "D2"
  };
  const ROLE_CSS = {
    left_arm: "rc-arm", right_arm: "rc-arm",
    left_edge: "rc-edge", right_edge: "rc-edge",
    C1: "rc-c", C2: "rc-c",
    spacer1: "rc-sp1", spacer2: "rc-sp2",
    D1: "rc-d", D2: "rc-d",
    connection2: "rc-mid", internal: "rc-mid"
  };
  const ROLE_HEX = {
    left_arm: "#0d9488", right_arm: "#0d9488",
    left_edge: "#64748b", right_edge: "#64748b",
    C1: "#be123c", C2: "#be123c",
    spacer1: "#1e40af", spacer2: "#166534",
    D1: "#b45309", D2: "#b45309",
    connection2: "#5b21b6", internal: "#5b21b6"
  };
  // Exact nucleotide colors and 100x100 vector glyphs matching tools/weblogo_report.py
  const BASE_HEX = { A: "#14804a", C: "#2159ba", G: "#bf7a00", T: "#c83c42" };
  const GLYPHS = {
    A: "M0 100L37 0H63L100 100H76L68 75H32L24 100ZM39 56H61L50 22Z",
    C: "M98 23C87 8 73 0 52 0C20 0 0 22 0 50S20 100 52 100C73 100 89 91 99 75L80 63C74 74 65 81 52 81C34 81 23 69 23 50S34 19 52 19C64 19 73 24 79 35Z",
    G: "M98 22C87 7 71 0 51 0C20 0 0 22 0 50S20 100 51 100C73 100 88 93 100 83V44H53V62H79V72C72 78 63 81 52 81C34 81 23 69 23 50S35 19 52 19C65 19 73 24 80 34Z",
    T: "M0 0H100V20H62V100H38V20H0Z"
  };
  const TOPO_LABEL = {
    "5p_upstream": "5′ upstream of CDS",
    "3p_downstream": "3′ downstream of CDS",
    "flanking_both": "Flanking both sides",
    "partial_cds_overlap": "Partially overlapping CDS",
    "inside_cds": "Inside CDS"
  };

  const CELL_W = 16;
  const ROLE_GAP = 6;
  const ROW_LABEL_W = 146;
  const MAX_ARM_CAP = 24;

  let currentPreset = "all";
  let filteredArrays = [];
  let currentPage = 1;
  let pageSize = 15;

  function esc(s) {
    return String(s == null ? "" : s)
      .replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;").replace(/"/g, "&quot;");
  }

  function revcomp(seq) {
    const map = {A:"T",T:"A",U:"A",C:"G",G:"C",a:"t",t:"a",u:"a",c:"g",g:"c",N:"N",n:"n"};
    let out = "";
    for (let i = seq.length - 1; i >= 0; i--) out += (map[seq[i]] || seq[i]);
    return out;
  }

  function saveAudit() {
    try { localStorage.setItem(STORAGE_KEY, JSON.stringify(auditStore)); } catch (e) {}
    updateAuditCounters();
  }

  function updateAuditCounters() {
    let p = 0, f = 0, r = 0;
    for (const k in auditStore) {
      const st = auditStore[k].status;
      if (st === "pass") p++;
      else if (st === "flag") f++;
      else if (st === "reject") r++;
    }
    document.getElementById("statPass").textContent = `Pass: ${p}`;
    document.getElementById("statFlag").textContent = `Flag: ${f}`;
    document.getElementById("statRej").textContent  = `Reject: ${r}`;
  }

  function refreshHeaderMetadata() {
    const totalUnits = ALL_ARRAYS.reduce((acc, a) => acc + a.uc, 0);
    const verTxt = MANIFEST.version ? `TIGR-AS ${MANIFEST.version} · ` : "";
    const recTxt = MANIFEST.records ? `${MANIFEST.records.toLocaleString()} input records · ` : "";
    document.getElementById("runSubtitle").textContent =
      `${verTxt}${recTxt}${ALL_ARRAYS.length.toLocaleString()} arrays · ${totalUnits.toLocaleString()} units (5′ to 3′ along selected strand)`;

    const nComp = ALL_ARRAYS.filter(a => a.compact).length;
    const nHc = ALL_ARRAYS.filter(a => a.hc >= 1).length;
    const nDual = ALL_ARRAYS.filter(a => a.arch === "dual").length;
    const nStem = ALL_ARRAYS.filter(a => a.arch === "stem").length;
    const nMix  = ALL_ARRAYS.filter(a => a.arch === "mixed").length;

    document.getElementById("pillAll").textContent = `All (${ALL_ARRAYS.length})`;
    document.getElementById("pillCompact").textContent = `Compact tandem ≤150 nt (${nComp})`;
    document.getElementById("pillHc").textContent = `High-diversity compact (${nHc})`;
    document.getElementById("pillDual").textContent = `DR (${nDual})`;
    document.getElementById("pillStem").textContent = `SL (${nStem})`;
    document.getElementById("pillMixed").textContent = `mixed (${nMix})`;

    const hasCds = Boolean(MANIFEST.has_cds);
    const pillProx = document.getElementById("pillProximal");
    const cdsF = document.getElementById("cdsStrandFilter");
    const optDist = document.getElementById("optSortDist");
    if (hasCds) {
      const nProx = ALL_ARRAYS.filter(a => a.cds && a.cds.ov_nt === 0 && a.cds.dist <= 1500 && a.hc >= 1).length;
      pillProx.style.display = "inline-block";
      pillProx.textContent = `Cis-proximal ≤1.5 kb (${nProx})`;
      cdsF.style.display = "inline-block";
      optDist.style.display = "block";
    } else {
      pillProx.style.display = "none";
      cdsF.style.display = "none";
      optDist.style.display = "none";
    }

    const bannerEl = document.getElementById("statusBanner");
    if (MANIFEST.status && MANIFEST.status !== "completed") {
      bannerEl.innerHTML = `<div class="notice-banner"><b>Run status:</b> <code>run.json</code> reports status <code>${esc(MANIFEST.status)}</code> (not <code>completed</code>). Selection scores and orientations are model outputs and do not establish biological activity.</div>`;
    } else {
      bannerEl.innerHTML = "";
    }
  }

  document.getElementById("presetBar").addEventListener("click", (e) => {
    const btn = e.target.closest(".preset-pill");
    if (!btn) return;
    document.querySelectorAll(".preset-pill").forEach(b => b.classList.remove("active"));
    btn.classList.add("active");
    currentPreset = btn.dataset.preset;
    currentPage = 1;
    applyFilters();
  });

  window.switchToAllPreset = function() {
    currentPreset = "all";
    document.querySelectorAll(".preset-pill").forEach(b => b.classList.toggle("active", b.dataset.preset === "all"));
    currentPage = 1;
    applyFilters();
  };

  window.onFilterChange = function() {
    currentPage = 1;
    applyFilters();
  };

  window.onPageSizeChange = function() {
    pageSize = parseInt(document.getElementById("pageSizeSelect").value, 10) || 15;
    currentPage = 1;
    renderCurrentPage();
  };

  window.changePage = function(delta) {
    const totalPages = Math.max(1, Math.ceil(filteredArrays.length / pageSize));
    const next = Math.min(totalPages, Math.max(1, currentPage + delta));
    if (next !== currentPage) {
      currentPage = next;
      renderCurrentPage();
      window.scrollTo({ top: 0, behavior: "smooth" });
    }
  };

  function applyFilters() {
    const q = document.getElementById("searchInput").value.trim().toLowerCase();
    const stRel = document.getElementById("cdsStrandFilter").value;
    const audF = document.getElementById("auditFilter").value;
    const sortBy = document.getElementById("sortSelect").value;

    filteredArrays = ALL_ARRAYS.filter(a => {
      if (currentPreset === "compact" && !a.compact) return false;
      if (currentPreset === "hc" && a.hc < 1) return false;
      if (currentPreset === "proximal" && !(a.cds && a.cds.ov_nt === 0 && a.cds.dist <= 1500 && a.hc >= 1)) return false;
      if (currentPreset === "dual" && a.arch !== "dual") return false;
      if (currentPreset === "stem" && a.arch !== "stem") return false;
      if (currentPreset === "mixed" && a.arch !== "mixed") return false;

      if (stRel === "same" && !(a.cds && a.cds.same_st)) return false;
      if (stRel === "opp" && !(a.cds && !a.cds.same_st)) return false;

      if (audF) {
        const st = (auditStore[a.id] && auditStore[a.id].status) || "unreviewed";
        if (st !== audF) return false;
      }

      if (q) {
        const hay = `${a.id} ${a.fid} ${a.sf} ${a.cc} ${a.dc}`.toLowerCase();
        if (!hay.includes(q)) return false;
      }
      return true;
    });

    filteredArrays.sort((a, b) => {
      if (sortBy === "compact_units") return (b.hc - a.hc) || (b.compact - a.compact) || (b.uc - a.uc) || (a.ord - b.ord);
      if (sortBy === "units_desc") return (b.uc - a.uc) || (a.span - b.span);
      if (sortBy === "uniq_desc") return (b.u_uniq - a.u_uniq) || (b.uc - a.uc);
      if (sortBy === "span_asc") return (a.span - b.span) || (b.uc - a.uc);
      if (sortBy === "dist_asc") {
        const da = a.cds ? a.cds.dist : 999999999;
        const db = b.cds ? b.cds.dist : 999999999;
        return (da - db) || (b.uc - a.uc);
      }
      if (sortBy === "id_asc") return a.id.localeCompare(b.id);
      return a.ord - b.ord;
    });

    renderSidebar();
    renderCurrentPage();
  }

  function renderSidebar() {
    document.getElementById("sidebarCount").textContent = `${filteredArrays.length}`;
    const listEl = document.getElementById("sidebarList");
    const maxSb = Math.min(filteredArrays.length, 600);
    let html = "";
    for (let i = 0; i < maxSb; i++) {
      const a = filteredArrays[i];
      const st = (auditStore[a.id] && auditStore[a.id].status) || "";
      const mark = st === "pass" ? "✓ " : (st === "flag" ? "? " : (st === "reject" ? "✕ " : ""));
      const shortId = a.id.length > 16 ? a.id.slice(0, 15) + "…" : a.id;
      html += `<div class="sb-item" onclick="jumpToIndex(${i})">
        <div class="sb-item-top">
          <span class="mono">${mark}#${i + 1} ${esc(shortId)}</span>
          <span class="sb-arch ${a.arch}">${ARCH_LABEL[a.arch]} · ${a.uc}u</span>
        </div>
        <div style="color:#64748b;font-size:10.5px;overflow:hidden;text-overflow:ellipsis;white-space:nowrap;">
          ${esc(a.cc)}/${esc(a.dc)} · ${esc(a.fid)}
        </div>
      </div>`;
    }
    if (filteredArrays.length > maxSb) {
      html += `<div style="padding:8px;color:#64748b;font-size:11px;text-align:center;">Showing first ${maxSb} in sidebar; use search or pagination for all ${filteredArrays.length} arrays.</div>`;
    }
    listEl.innerHTML = html;
  }

  window.jumpToIndex = function(idx) {
    currentPage = Math.floor(idx / pageSize) + 1;
    renderCurrentPage();
    const a = filteredArrays[idx];
    if (a) {
      const el = document.getElementById(`card_${a.id}`);
      if (el) el.scrollIntoView({ behavior: "smooth", block: "start" });
    }
  };

  function getOrderedUnits(arr, mode) {
    const copy = arr.units.slice();
    if (mode === "index") return copy;
    if (mode === "genomic") return copy.sort((u1, u2) => (u1[1] - u2[1]) || (u1[2] - u2[2]));
    if (arr.st === "+") return copy.sort((u1, u2) => (u1[1] - u2[1]) || (u1[2] - u2[2]));
    return copy.sort((u1, u2) => (u2[2] - u1[2]) || (u2[1] - u1[1]));
  }

  function lookupGapInfo(arr, uA, uB) {
    const left = uA[1] <= uB[1] ? uA : uB;
    const right = uA[1] <= uB[1] ? uB : uA;
    const key = `${left[0]}_${right[0]}`;
    const g = arr.gaps && arr.gaps[key];
    if (!g) return [right[1] - left[2] - 1, ""];
    let seq = g[1] || "";
    if (seq && arr.st === "-") {
      if (seq.includes("...")) {
        const parts = seq.split("...");
        seq = revcomp(parts[1]) + "..." + revcomp(parts[0]);
      } else {
        seq = revcomp(seq);
      }
    }
    return [g[0], seq];
  }

  // Matches tools/weblogo_report.py role alignment & boundary offset rules
  function buildAlignmentModel(unitsSubset, geom) {
    const roles = geom === "stem" ? SL_ROLES : DR_ROLES;
    const roleWidths = roles.map((rn, rIdx) => {
      let mx = 0;
      for (const u of unitsSubset) mx = Math.max(mx, u[4][rIdx].length);
      if (rIdx === 0 || rIdx === 8) mx = Math.min(mx, MAX_ARM_CAP);
      return mx;
    });

    let maxCalledAcrossCols = 0;
    const roleColumns = roles.map((rn, rIdx) => {
      const w = roleWidths[rIdx];
      const rightAln = RIGHT_ALIGNED.has(rn);
      const cols = [];
      for (let c = 0; c < w; c++) {
        const offset = rightAln ? (w - c) : (c + 1);
        const counts = { A: 0, C: 0, G: 0, T: 0, gap: 0, ambiguous: 0 };
        for (const u of unitsSubset) {
          let seq = u[4][rIdx].toUpperCase().replace(/U/g, "T");
          if (rIdx === 0 && seq.length > MAX_ARM_CAP) seq = seq.slice(-MAX_ARM_CAP);
          else if (rIdx === 8 && seq.length > MAX_ARM_CAP) seq = seq.slice(0, MAX_ARM_CAP);

          if (offset > seq.length) {
            counts.gap++;
          } else {
            const base = rightAln ? seq[seq.length - offset] : seq[offset - 1];
            if (counts[base] !== undefined) counts[base]++;
            else counts.ambiguous++;
          }
        }
        const called = counts.A + counts.C + counts.G + counts.T;
        if (called > maxCalledAcrossCols) maxCalledAcrossCols = called;
        let modalBase = "", modalCnt = 0;
        for (const b of ["A", "C", "G", "T"]) {
          if (counts[b] > modalCnt) { modalCnt = counts[b]; modalBase = b; }
        }
        cols.push({ offset, counts, called, modalBase, modalCnt });
      }
      return cols;
    });

    return { roles, roleWidths, roleColumns, nUnits: unitsSubset.length, maxCalled: Math.max(1, maxCalledAcrossCols) };
  }

  function renderAlignedLogoSVG(arr, geom, model, scaleGapped, alignToTable) {
    const { roles, roleWidths, roleColumns, nUnits, maxCalled } = model;
    const colW = alignToTable ? CELL_W : 20;
    const roleGap = alignToTable ? ROLE_GAP : 6;
    const leftPad = alignToTable ? (ROW_LABEL_W + 1) : 60;
    const topPad = 18;
    const logoH = 88;
    const bottomPad = 50;
    const yZero = topPad + logoH;

    let curX = leftPad;
    const roleSpans = [];
    const colPositions = [];

    for (let rIdx = 0; rIdx < roles.length; rIdx++) {
      const w = roleWidths[rIdx];
      if (w === 0) continue;
      const rStart = curX;
      for (let c = 0; c < w; c++) {
        colPositions.push({ rIdx, rName: roles[rIdx], cIdx: c, x: curX, stats: roleColumns[rIdx][c] });
        curX += colW;
      }
      const segBorderExtra = alignToTable ? 2 : 0;
      roleSpans.push({ rName: roles[rIdx], x0: rStart, x1: curX });
      curX += roleGap + segBorderExtra;
    }

    if (colPositions.length === 0) {
      return `<div style="color:#64748b;font-size:12px;padding:6px 0;">No nonempty segment positions to plot.</div>`;
    }

    const totalW = Math.max(420, Math.ceil(curX + 24));
    const totalH = topPad + logoH + bottomPad;
    const axisX = leftPad - 8;

    let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${totalW}" height="${totalH}" viewBox="0 0 ${totalW} ${totalH}" data-array-id="${esc(arr.id)}" data-architecture="${geom}" data-strand="${arr.st}" role="img" style="display:block;overflow:visible;">`;
    svg += `<title>${esc(arr.id)} · ${ARCH_LABEL[geom]} · strand ${arr.st} · ${nUnits} units</title>`;
    svg += `<line x1="${axisX}" y1="${topPad}" x2="${axisX}" y2="${yZero}" stroke="#64748b" stroke-width="1.2"/>`;
    for (const bits of [0, 1, 2]) {
      const yy = (yZero - (bits / 2.0) * logoH).toFixed(1);
      svg += `<line x1="${axisX - 4}" y1="${yy}" x2="${axisX}" y2="${yy}" stroke="#64748b" stroke-width="1.2"/>`;
      svg += `<line x1="${leftPad}" y1="${yy}" x2="${(curX - roleGap).toFixed(1)}" y2="${yy}" stroke="#e2e8f0" stroke-width="1"/>`;
      svg += `<text x="${axisX - 7}" y="${(parseFloat(yy) + 3.5).toFixed(1)}" font-size="10" fill="#475569" text-anchor="end">${bits}</text>`;
    }
    svg += `<text x="${axisX - 24}" y="${(topPad + logoH / 2 + 3).toFixed(1)}" font-size="10.5" font-weight="700" fill="#475569" text-anchor="end">bits</text>`;
    svg += `<text x="${axisX - 7}" y="${yZero + 13}" font-size="9.5" fill="#64748b" text-anchor="end">offset</text>`;
    svg += `<text x="${axisX - 7}" y="${yZero + 26}" font-size="9.5" fill="#64748b" text-anchor="end">called</text>`;

    for (const col of colPositions) {
      const { rName, x, stats } = col;
      const { offset, counts, called } = stats;
      let bits = 0;
      let letters = "";
      if (called > 0) {
        let ent = 0;
        for (const b of ["A", "C", "G", "T"]) {
          if (counts[b] > 0) {
            const p = counts[b] / called;
            ent -= p * Math.log2(p);
          }
        }
        const rawBits = Math.max(0, 2.0 - ent);
        // Matches WebLogo LogoData.from_counts(prior=None): weight = called / maxCalled
        bits = scaleGapped ? (rawBits * (called / maxCalled)) : rawBits;
        let topY = yZero;
        const sortedBases = ["A", "C", "G", "T"].slice().sort((b1, b2) => (counts[b1] - counts[b2]) || b1.localeCompare(b2));
        for (const b of sortedBases) {
          if (counts[b] > 0 && bits > 0) {
            const h = (bits / 2.0) * logoH * (counts[b] / called);
            if (h >= 0.4) {
              topY -= h;
              const sx = (colW - 1.6) / 100.0;
              const sy = h / 100.0;
              letters += `<path d="${GLYPHS[b]}" fill="${BASE_HEX[b]}" fill-rule="evenodd" transform="translate(${(x + 0.8).toFixed(2)} ${topY.toFixed(3)}) scale(${sx.toFixed(4)} ${sy.toFixed(5)})"/>`;
            }
          }
        }
      }
      const tip = `${rName} ${offset}; A=${counts.A}, C=${counts.C}, G=${counts.G}, T=${counts.T}; gap=${counts.gap}; ambiguous=${counts.ambiguous}; called=${called}/${nUnits}; ${bits.toFixed(2)} bits`;
      svg += `<g data-role="${rName}" data-offset="${offset}" data-a="${counts.A}" data-c="${counts.C}" data-g="${counts.G}" data-t="${counts.T}" data-gap="${counts.gap}" data-ambiguous="${counts.ambiguous}">`;
      svg += letters;
      svg += `<rect x="${x.toFixed(1)}" y="${topPad}" width="${colW}" height="${logoH + 28}" fill="transparent" data-tip="${tip}"/>`;
      svg += `<text x="${(x + colW / 2).toFixed(1)}" y="${yZero + 13}" font-size="8.5" fill="#64748b" text-anchor="middle">${offset}</text>`;
      svg += `<text x="${(x + colW / 2).toFixed(1)}" y="${yZero + 26}" font-size="8.5" fill="#475569" text-anchor="middle">${called}</text>`;
      svg += `</g>`;
    }

    for (const sp of roleSpans) {
      const rw = sp.x1 - sp.x0;
      const col = ROLE_HEX[sp.rName] || "#64748b";
      svg += `<line x1="${sp.x0.toFixed(1)}" y1="${topPad - 4}" x2="${sp.x0.toFixed(1)}" y2="${yZero + 29}" stroke="#cbd5e1" stroke-width="0.9"/>`;
      svg += `<rect x="${sp.x0.toFixed(1)}" y="${yZero + 31}" width="${Math.max(2, rw - 1).toFixed(1)}" height="5" fill="${col}" rx="2"/>`;
      const lbl = ROLE_SHORT[sp.rName] || sp.rName;
      if (rw >= 22) {
        svg += `<text x="${(sp.x0 + rw / 2).toFixed(1)}" y="${yZero + 46}" font-size="10" font-weight="700" fill="${col}" text-anchor="middle">${esc(lbl)}</text>`;
      }
    }

    svg += `</svg>`;
    return svg;
  }

  function renderMiniLocusSVG(arr) {
    const W = 660, H = 26;
    const rlen = Math.max(arr.e, arr.rlen || arr.e, 1);
    const xOf = (pos) => Math.max(0, Math.min(W, (pos / rlen) * W));

    let svg = `<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" style="display:block;max-width:100%;">`;
    svg += `<line x1="0" y1="13" x2="${W}" y2="13" stroke="#cbd5e1" stroke-width="2"/>`;

    if (arr.sibs) {
      for (const sb of arr.sibs) {
        const sx = xOf(sb[1]), ex = xOf(sb[2]);
        svg += `<rect x="${sx.toFixed(1)}" y="8" width="${Math.max(3, ex - sx).toFixed(1)}" height="10" fill="#cbd5e1" rx="2"><title>Other array on record: ${esc(sb[0])} (${sb[1]}–${sb[2]})</title></rect>`;
      }
    }

    if (arr.cds) {
      const csX = xOf(arr.cds.cds_s), ceX = xOf(arr.cds.cds_e);
      const cdsW = Math.max(6, ceX - csX);
      svg += `<rect x="${csX.toFixed(1)}" y="5" width="${cdsW.toFixed(1)}" height="16" fill="#334155" rx="3"/>`;
      if (cdsW >= 34) {
        svg += `<text x="${(csX + cdsW / 2).toFixed(1)}" y="16.5" font-size="9.5" font-weight="700" fill="#ffffff" text-anchor="middle">CDS (${arr.cds.cds_st})</text>`;
      }
    }

    const asX = xOf(arr.s), aeX = xOf(arr.e);
    const aCol = arr.arch === "dual" ? "#2159ba" : (arr.arch === "stem" ? "#0d9488" : "#7c3aed");
    svg += `<rect x="${asX.toFixed(1)}" y="9" width="${Math.max(3, aeX - asX).toFixed(1)}" height="8" fill="${aCol}" fill-opacity="0.22"/>`;
    for (const u of arr.units) {
      const ux = xOf(u[1]), uw = Math.max(2.2, xOf(u[2]) - ux);
      svg += `<rect x="${ux.toFixed(1)}" y="3" width="${uw.toFixed(1)}" height="20" fill="${aCol}" rx="1"/>`;
    }
    svg += `</svg>`;
    return svg;
  }

  function renderAlignedRowsHTML(arr, orderedUnits, model, geom, showGaps) {
    const { roles, roleWidths, roleColumns } = model;
    let html = `<div class="aligned-header-row">`;
    html += `<div class="row-meta-left" style="font-weight:700;color:#475569;">Unit / 1-based</div>`;
    for (let rIdx = 0; rIdx < roles.length; rIdx++) {
      const w = roleWidths[rIdx];
      if (w === 0) continue;
      const pxW = w * CELL_W + 2;
      const rn = roles[rIdx];
      html += `<div class="role-col-hdr ${ROLE_CSS[rn]}" style="width:${pxW}px;" title="${rn} (${w} nt)">${w >= 2 ? esc(ROLE_SHORT[rn]) : rn[0]}</div>`;
    }
    html += `<div class="row-meta-right" style="font-weight:700;">Len · Pairing / Gap</div></div>`;

    for (let idx = 0; idx < orderedUnits.length; idx++) {
      const u = orderedUnits[idx];
      const uIdx = u[0], uS = u[1], uE = u[2], uLen = uE - uS + 1;
      const segs = u[4];
      const pairMask = u[5] || "";

      html += `<div class="aligned-unit-row">`;
      html += `<div class="row-meta-left"><span class="u-idx">u${String(uIdx).padStart(2, "0")}</span><span class="u-coord">${uS}–${uE}</span></div>`;

      for (let rIdx = 0; rIdx < roles.length; rIdx++) {
        const w = roleWidths[rIdx];
        if (w === 0) continue;
        const rn = roles[rIdx];
        const rightAln = RIGHT_ALIGNED.has(rn);
        const rawSeq = segs[rIdx].toUpperCase();
        const isBox = (rn === "C1" || rn === "D1" || rn === "C2" || rn === "D2");
        let dispSeq = rawSeq;
        let truncLeft = 0, truncRight = 0;

        if (rIdx === 0 && rawSeq.length > MAX_ARM_CAP) {
          truncLeft = rawSeq.length - MAX_ARM_CAP;
          dispSeq = rawSeq.slice(-MAX_ARM_CAP);
        } else if (rIdx === 8 && rawSeq.length > MAX_ARM_CAP) {
          truncRight = rawSeq.length - MAX_ARM_CAP;
          dispSeq = rawSeq.slice(0, MAX_ARM_CAP);
        }

        const tipExtra = (truncLeft || truncRight) ? ` (full ${rawSeq.length} nt: ${rawSeq})` : "";
        html += `<div class="role-seg ${ROLE_CSS[rn]}" data-tip="u${String(uIdx).padStart(2,'0')} · ${rn} (${rawSeq.length} nt): ${rawSeq || '(empty)'}${tipExtra}">`;

        for (let c = 0; c < w; c++) {
          let ch = "·";
          let origPos = -1;
          if (rightAln) {
            const pad = w - dispSeq.length;
            if (c >= pad && (c - pad) < dispSeq.length) {
              ch = dispSeq[c - pad];
              origPos = truncLeft + (c - pad);
            }
          } else if (c < dispSeq.length) {
            ch = dispSeq[c];
            origPos = c;
          }

          let cls = "nt-cell";
          if (ch === "·") {
            cls += " pad";
          } else {
            if (isBox) {
              const modalB = roleColumns[rIdx][c].modalBase;
              if (modalB && ch !== modalB && roleColumns[rIdx][c].modalCnt >= 2) cls += " box-mismatch";
            }
            if (geom === "stem" && pairMask && origPos >= 0) {
              if (rIdx === 0 && origPos < pairMask.length) {
                const code = pairMask[origPos];
                if (code === "2") cls += " wc-pair";
                else if (code === "1") cls += " gu-pair";
              } else if (rIdx === 8) {
                const mirrorIdx = rawSeq.length - 1 - origPos;
                if (mirrorIdx >= 0 && mirrorIdx < pairMask.length) {
                  const code = pairMask[mirrorIdx];
                  if (code === "2") cls += " wc-pair";
                  else if (code === "1") cls += " gu-pair";
                }
              }
            }
          }
          html += `<span class="${cls}">${ch}</span>`;
        }
        html += `</div>`;
      }

      let pairBadge = "";
      if (geom === "stem" && pairMask.length > 0) {
        let paired = 0;
        for (let k = 0; k < pairMask.length; k++) if (pairMask[k] !== "0") paired++;
        const pct = Math.round((100 * paired) / pairMask.length);
        const truncNote = segs[0].length > MAX_ARM_CAP ? ` · arm ${segs[0].length}nt` : "";
        pairBadge = `<span style="color:#0f766e;">arm pair ${pct}%${truncNote}</span>`;
      }

      let gapBadge = "", interRowHTML = "";
      if (idx < orderedUnits.length - 1) {
        const [gNt, gSeq] = lookupGapInfo(arr, u, orderedUnits[idx + 1]);
        const gCls = gNt <= 0 ? "zero" : (gNt > 150 ? "far" : "");
        gapBadge = `<span class="gap-tag ${gCls}" title="Genomic distance to next unit row: ${gNt} nt">gap ${gNt >= 0 ? "+" + gNt : gNt} nt</span>`;
        if (showGaps && gNt !== 0) {
          interRowHTML = `<div class="inter-gap-row">↳ inter-unit gap ${gNt} nt ${gSeq ? ": <span style='color:#334155'>" + esc(gSeq) + "</span>" : ""}</div>`;
        }
      }

      html += `<div class="row-meta-right"><span>${uLen}nt</span>${pairBadge}${gapBadge}</div></div>` + interRowHTML;
    }

    return html;
  }

  function renderContinuousRowsHTML(arr, orderedUnits, geom, showGaps) {
    const roles = geom === "stem" ? SL_ROLES : DR_ROLES;
    let html = "";
    for (let idx = 0; idx < orderedUnits.length; idx++) {
      const u = orderedUnits[idx];
      const uIdx = u[0], uS = u[1], uE = u[2], uLen = uE - uS + 1;
      const segs = u[4];
      html += `<div class="cont-unit-row">`;
      html += `<div class="row-meta-left"><span class="u-idx">u${String(uIdx).padStart(2, "0")}</span><span class="u-coord">${uS}–${uE}</span></div>`;
      html += `<div class="cont-seq-line">`;
      for (let rIdx = 0; rIdx < roles.length; rIdx++) {
        const seq = segs[rIdx];
        if (!seq) continue;
        const rn = roles[rIdx];
        html += `<span class="cont-seg ${ROLE_CSS[rn]}" data-tip="u${String(uIdx).padStart(2,'0')} · ${rn} (${seq.length} nt): ${seq}">${esc(seq)}</span>`;
      }
      html += `</div>`;

      let gapBadge = "", interRowHTML = "";
      if (idx < orderedUnits.length - 1) {
        const [gNt, gSeq] = lookupGapInfo(arr, u, orderedUnits[idx + 1]);
        const gCls = gNt <= 0 ? "zero" : (gNt > 150 ? "far" : "");
        gapBadge = `<span class="gap-tag ${gCls}">gap ${gNt >= 0 ? "+" + gNt : gNt} nt</span>`;
        if (showGaps && gNt !== 0) interRowHTML = `<div class="inter-gap-row">↳ inter-unit gap ${gNt} nt ${gSeq ? ": " + esc(gSeq) : ""}</div>`;
      }
      html += `<div class="row-meta-right"><span>${uLen}nt</span>${gapBadge}</div></div>` + interRowHTML;
    }
    return html;
  }

  window.renderCurrentPage = function() {
    const seqMode = document.getElementById("seqModeSelect").value;
    const orderMode = document.getElementById("unitOrderSelect").value;
    const showGaps = document.getElementById("showGapsChk").checked;
    const scaleGapped = document.getElementById("weightLogoChk").checked;

    const total = filteredArrays.length;
    const totalPages = Math.max(1, Math.ceil(total / pageSize));
    if (currentPage > totalPages) currentPage = totalPages;

    const startIdx = (currentPage - 1) * pageSize;
    const endIdx = Math.min(total, startIdx + pageSize);

    document.getElementById("statShowing").textContent = `Showing ${total ? startIdx + 1 : 0}–${endIdx} of ${total} arrays`;
    const pTxt = `Page ${currentPage} / ${totalPages}`;
    document.getElementById("pageInfo").textContent = pTxt;
    document.getElementById("pageInfoBottom").textContent = pTxt;
    updateAuditCounters();

    const container = document.getElementById("cardsContainer");
    if (total === 0) {
      const q = document.getElementById("searchInput").value.trim().toLowerCase();
      let globalHits = 0;
      if (q && currentPreset !== "all") {
        globalHits = ALL_ARRAYS.filter(a => `${a.id} ${a.fid} ${a.sf} ${a.cc} ${a.dc}`.toLowerCase().includes(q)).length;
      }
      const hintBtn = globalHits > 0
        ? `<div style="margin-top:12px;"><button class="btn primary" onclick="switchToAllPreset()">Found ${globalHits} match(es) in All Arrays → Switch view</button></div>`
        : "";
      const emptyMsg = ALL_ARRAYS.length === 0
        ? "This scan produced 0 predicted arrays."
        : "No arrays match the current filters.";
      container.innerHTML = `<div style="background:#fff;padding:40px;text-align:center;border-radius:10px;border:1px solid #cbd5e1;color:#64748b;">${emptyMsg}${hintBtn}</div>`;
      return;
    }

    let cardsHTML = "";
    for (let i = startIdx; i < endIdx; i++) {
      const arr = filteredArrays[i];
      const aud = auditStore[arr.id] || { status: "", note: "" };
      const cardStCls = aud.status ? `audit-${aud.status}` : "";
      const orderedUnits = getOrderedUnits(arr, orderMode);

      // Mixed arrays split by unit geometry_architecture, matching tools/weblogo_report.py
      const geomBlocks = [];
      if (arr.arch !== "mixed") {
        geomBlocks.push({ geom: arr.arch, units: orderedUnits });
      } else {
        const drU = orderedUnits.filter(u => u[3] === 0);
        const slU = orderedUnits.filter(u => u[3] === 1);
        if (drU.length) geomBlocks.push({ geom: "dual", units: drU });
        if (slU.length) geomBlocks.push({ geom: "stem", units: slU });
      }

      let bodyHTML = "";
      for (const blk of geomBlocks) {
        const model = buildAlignmentModel(blk.units, blk.geom);
        if (arr.arch === "mixed") {
          bodyHTML += `<div style="font-weight:700;color:#5b21b6;margin:6px 0;font-size:12px;">▸ Unit geometry: ${ARCH_LABEL[blk.geom]} (${blk.units.length} units)</div>`;
        }
        bodyHTML += (seqMode === "aligned")
          ? renderAlignedRowsHTML(arr, blk.units, model, blk.geom, showGaps)
          : renderContinuousRowsHTML(arr, blk.units, blk.geom, showGaps);

        const logoSVG = renderAlignedLogoSVG(arr, blk.geom, model, scaleGapped, seqMode === "aligned");
        bodyHTML += `<div class="logo-section" id="logo_${esc(arr.id)}_${blk.geom}">
          <div class="logo-caption">
            <span>▼ Role-aligned sequence logo (${ARCH_LABEL[blk.geom]}, ${blk.units.length} units, 5′→3′ strand ${arr.st})</span>
            <button class="btn" style="padding:2px 8px;font-size:11px;" data-dl-id="${esc(arr.id)}" data-dl-geom="${blk.geom}" onclick="downloadLogoBtn(this)">Download SVG</button>
          </div>
          ${logoSVG}
        </div>`;
      }

      const compBadge = arr.compact
        ? `<span class="badge compact">Compact tandem (max gap ${arr.maxg} nt)</span>`
        : `<span class="badge dispersed">Max inter-unit gap ${arr.maxg} nt (${arr.sub || 1} block${(arr.sub || 1) > 1 ? 's' : ''})</span>`;
      const hcBadge = arr.hc >= 1 ? `<span class="badge hc">High-diversity compact</span>` : "";

      let cdsMeta = "";
      if (arr.cds) {
        const stTxt = arr.cds.same_st ? "Same strand" : "Opposite strand";
        const stCol = arr.cds.same_st ? "#15803d" : "#475569";
        cdsMeta = `<span><b>CDS:</b> <b style="color:${stCol}">${stTxt}</b> · ${TOPO_LABEL[arr.cds.topo] || arr.cds.topo} · distance <b>${arr.cds.dist.toLocaleString()} nt</b>${arr.cds.ov_nt > 0 ? ` (${arr.cds.ov_nt} nt overlap)` : ""}</span>`;
      }

      const safeIdAttr = esc(arr.id);
      cardsHTML += `<section class="array-card ${cardStCls}" id="card_${safeIdAttr}">
        <div class="card-hdr">
          <div class="card-title-group">
            <div class="card-title-line">
              <span class="rank-num">#${i + 1}</span>
              <span class="array-id">${esc(arr.id)}</span>
              <span class="badge ${arr.arch}">${ARCH_LABEL[arr.arch]}</span>
              <span class="badge" style="background:#e2e8f0;color:#0f172a;">strand ${arr.st}</span>
              <span class="badge" style="background:#0f172a;color:#fff;">${arr.uc} units</span>
              ${hcBadge}
              ${compBadge}
            </div>
            <div class="meta-line">
              <span><b>Record:</b> <span class="mono">${esc(arr.fid)}</span></span>
              <span title="${esc(arr.sf_full || arr.sf)}"><b>Source:</b> <span class="mono">${esc(arr.sf)}</span></span>
              <span><b>Locus (1-based, inclusive):</b> <span class="mono">${arr.s.toLocaleString()}–${arr.e.toLocaleString()}</span> (${arr.span.toLocaleString()} nt)</span>
            </div>
            <div class="meta-line">
              ${cdsMeta}
              <span><b>Modal boxes:</b> <span class="mono" style="color:#be123c;font-weight:700;">C=${esc(arr.cc)}</span> / <span class="mono" style="color:#b45309;font-weight:700;">D=${esc(arr.dc)}</span></span>
              <span><b>Spacer uniqueness:</b> ${(arr.u_uniq * 100).toFixed(1)}%</span>
              ${arr.score !== "" && arr.score != null ? `<span><b>Selection score:</b> ${arr.score}</span>` : ""}
            </div>
          </div>

          <div class="audit-actions" data-aid="${safeIdAttr}">
            <button class="audit-btn pass ${aud.status === 'pass' ? 'selected' : ''}" onclick="setAuditBtn(this,'pass')">✓ Pass</button>
            <button class="audit-btn flag ${aud.status === 'flag' ? 'selected' : ''}" onclick="setAuditBtn(this,'flag')">? Flag</button>
            <button class="audit-btn rej ${aud.status === 'reject' ? 'selected' : ''}" onclick="setAuditBtn(this,'reject')">✕ Reject</button>
            <input type="text" class="note-input" placeholder="Reviewer note..." value="${esc(aud.note || '')}" onchange="setAuditNoteInput(this)">
            <button class="btn" onclick="copyUnitsFastaBtn(this)" title="Copy 5′→3′ unit FASTA sequences">Copy FASTA</button>
          </div>
        </div>

        <div class="locus-bar-wrap">
          <span class="locus-label">Record (${((arr.rlen || arr.e) / 1000).toFixed(1)} kb):</span>
          ${renderMiniLocusSVG(arr)}
        </div>

        <div class="seq-logo-scroll">
          ${bodyHTML}
        </div>
      </section>`;
    }

    container.innerHTML = cardsHTML;
  };

  window.setAuditBtn = function(btn, status) {
    const arrayId = btn.parentElement.getAttribute("data-aid");
    const cur = auditStore[arrayId] || { status: "", note: "" };
    cur.status = (cur.status === status) ? "" : status;
    cur.updated = new Date().toISOString();
    auditStore[arrayId] = cur;
    saveAudit();
    renderSidebar();
    renderCurrentPage();
  };

  window.setAuditNoteInput = function(inp) {
    const arrayId = inp.parentElement.getAttribute("data-aid");
    const cur = auditStore[arrayId] || { status: "", note: "" };
    cur.note = inp.value.trim();
    cur.updated = new Date().toISOString();
    auditStore[arrayId] = cur;
    saveAudit();
  };

  window.copyUnitsFastaBtn = function(btn) {
    const arrayId = btn.parentElement.getAttribute("data-aid");
    const arr = ALL_ARRAYS.find(x => x.id === arrayId);
    if (!arr) return;
    const lines = arr.units.map(u => {
      const uid = `${arr.id}|unit=${String(u[0]).padStart(3, "0")}`;
      return `>${uid} ${arr.fid}:${u[1]}-${u[2]}(${arr.st}) arch=${arr.arch}\n${u[4].join("")}`;
    });
    navigator.clipboard.writeText(lines.join("\n")).then(() => {
      alert(`Copied ${arr.units.length} unit FASTA sequences for ${arr.id}.`);
    });
  };

  window.downloadLogoBtn = function(btn) {
    const arrayId = btn.getAttribute("data-dl-id");
    const geom = btn.getAttribute("data-dl-geom");
    const wrap = btn.closest(".logo-section");
    if (!wrap) return;
    const svgEl = wrap.querySelector("svg");
    if (!svgEl) return;
    const src = new XMLSerializer().serializeToString(svgEl);
    const blob = new Blob([src], { type: "image/svg+xml;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const a = document.createElement("a");
    a.href = url;
    a.download = `${arrayId.replace(/[^A-Za-z0-9._-]/g, "_")}-${geom}.svg`;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    URL.revokeObjectURL(url);
  };

  window.exportAuditTSV = function() {
    const header = ["array_id","review_status","reviewer_note","updated_utc","architecture","strand","start_1based","end_1based","unit_count","source_file","fasta_id","C_consensus","D_consensus"].join("\t");
    const rows = [header];
    for (const a of ALL_ARRAYS) {
      const aud = auditStore[a.id];
      if (!aud || (!aud.status && !aud.note)) continue;
      rows.push([
        a.id, aud.status || "unreviewed", (aud.note || "").replace(/\t|\r|\n/g, " "), aud.updated || "",
        a.arch, a.st, a.s, a.e, a.uc, a.sf_full || a.sf, a.fid, a.cc, a.dc
      ].join("\t"));
    }
    if (rows.length === 1) {
      alert("No arrays have been marked (Pass / Flag / Reject) or given reviewer notes yet.");
      return;
    }
    const blob = new Blob([rows.join("\n") + "\n"], { type: "text/tab-separated-values;charset=utf-8" });
    const url = URL.createObjectURL(blob);
    const link = document.createElement("a");
    link.href = url;
    link.download = "tigr_as_review_decisions.tsv";
    document.body.appendChild(link);
    link.click();
    document.body.removeChild(link);
    URL.revokeObjectURL(url);
  };

  window.importAuditTSV = function(ev) {
    const file = ev.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = function(e) {
      const lines = String(e.target.result || "").split(/\r?\n/).filter(Boolean);
      let imported = 0;
      for (let i = 1; i < lines.length; i++) {
        const cols = lines[i].split("\t");
        if (cols.length >= 2 && cols[0]) {
          auditStore[cols[0]] = {
            status: cols[1] === "unreviewed" ? "" : cols[1],
            note: cols[2] || "",
            updated: cols[3] || new Date().toISOString()
          };
          imported++;
        }
      }
      saveAudit();
      renderSidebar();
      renderCurrentPage();
      alert(`Imported ${imported} review decisions.`);
    };
    reader.readAsText(file, "utf-8");
  };

  window.loadLocalArraysJsonl = function(ev) {
    const file = ev.target.files[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = function(e) {
      try {
        const lines = String(e.target.result || "").split(/\r?\n/).filter(l => l.trim());
        const parsed = [];
        const wcSet = new Set(["AT", "TA", "GC", "CG"]);
        const wbSet = new Set(["GT", "TG"]);
        const byRec = {};

        lines.forEach((line, ordIdx) => {
          const jobj = JSON.parse(line);
          const aid = jobj.array_id;
          const arch = jobj.architecture;
          const st = jobj.strand;
          const s0 = jobj.start, e0 = jobj.end;
          const seqFwd = jobj.sequence_forward || "";
          const sfFull = jobj.source_file || "";
          const sfBase = sfFull.split(/[\\/]/).pop() || sfFull;
          const fid = jobj.fasta_id || "";

          const sp1 = new Set(), sp2 = new Set();
          const cCnt = {}, dCnt = {};
          const unitsOut = [];

          (jobj.units || []).forEach((ju, idx) => {
            const ugeom = arch === "mixed" ? ju.geometry_architecture : arch;
            const roles = ugeom === "stem" ? SL_ROLES : DR_ROLES;
            const segs = roles.map(rn => (ju.segments && ju.segments[rn] ? String(ju.segments[rn].sequence).toUpperCase().replace(/U/g, "T") : ""));
            sp1.add(segs[2]); sp2.add(segs[6]);
            if (segs[1]) cCnt[segs[1]] = (cCnt[segs[1]] || 0) + 1;
            if (segs[5]) cCnt[segs[5]] = (cCnt[segs[5]] || 0) + 1;
            if (segs[3]) dCnt[segs[3]] = (dCnt[segs[3]] || 0) + 1;
            if (segs[7]) dCnt[segs[7]] = (dCnt[segs[7]] || 0) + 1;

            let pairStr = "";
            if (ugeom === "stem") {
              const la = segs[0], ra = segs[8];
              const L = Math.min(la.length, ra.length);
              for (let k = 0; k < L; k++) {
                const bp = la[k] + ra[ra.length - 1 - k];
                pairStr += wcSet.has(bp) ? "2" : (wbSet.has(bp) ? "1" : "0");
              }
            }
            unitsOut.push([idx + 1, ju.start + 1, ju.end, ugeom === "stem" ? 1 : 0, segs, pairStr]);
          });

          const uGen = unitsOut.slice().sort((a, b) => (a[1] - b[1]) || (a[2] - b[2]));
          const gaps = {};
          let maxG = 0;
          for (let i = 0; i < uGen.length - 1; i++) {
            const gNt = uGen[i + 1][1] - uGen[i][2] - 1;
            if (i === 0 || gNt > maxG) maxG = gNt;
            let gSeq = "";
            if (gNt >= 1 && seqFwd) {
              const rs = uGen[i][2] - s0, re = (uGen[i + 1][1] - 1) - s0;
              if (rs >= 0 && re <= seqFwd.length && rs < re) {
                gSeq = gNt <= 36 ? seqFwd.slice(rs, re) : (seqFwd.slice(rs, rs + 12) + "..." + seqFwd.slice(re - 12, re));
              }
            }
            gaps[`${uGen[i][0]}_${uGen[i + 1][0]}`] = [gNt, gSeq];
          }

          const topKey = (obj) => Object.entries(obj).sort((a, b) => b[1] - a[1])[0]?.[0] || "";
          const uc = unitsOut.length;
          const uniq = uc > 0 ? (sp1.size + sp2.size) / (2 * uc) : 0;
          const compact = maxG <= 150 ? 1 : 0;
          const hc = (compact && uc >= 4 && uniq >= 0.75) ? 1 : 0;
          const sp = jobj.selection_provenance || {};
          const score = typeof sp.selection_score === "number" ? Number(sp.selection_score.toFixed(4)) : "";

          const item = {
            ord: ordIdx, id: aid, fid, sf: sfBase, sf_full: sfFull, arch, st,
            s: s0 + 1, e: e0, span: e0 - s0, rlen: e0,
            uc, sub: (jobj.subarrays || []).length || 1,
            maxg: maxG, compact, hc, u_uniq: Number(uniq.toFixed(4)),
            cc: jobj.C_consensus || topKey(cCnt),
            dc: jobj.D_consensus || topKey(dCnt),
            score, sibs: [], cds: null, units: unitsOut, gaps
          };
          parsed.push(item);
          const rk = `${sfFull}\0${fid}`;
          (byRec[rk] = byRec[rk] || []).push(item);
        });

        for (const rk in byRec) {
          const grp = byRec[rk];
          const maxEnd = Math.max(...grp.map(x => x.e));
          for (const x of grp) {
            x.rlen = maxEnd;
            x.sibs = grp.filter(y => y.id !== x.id).map(y => [y.id, y.s, y.e]);
          }
        }

        ALL_ARRAYS = parsed;
        MANIFEST = { version: "", status: "completed", records: Object.keys(byRec).length, has_cds: false, storage_key: `tigr_local_${file.name}` };
        STORAGE_KEY = MANIFEST.storage_key;
        loadAuditStore();
        currentPreset = "all";
        document.querySelectorAll(".preset-pill").forEach(b => b.classList.toggle("active", b.dataset.preset === "all"));
        refreshHeaderMetadata();
        applyFilters();
      } catch (err) {
        alert("Failed to parse arrays.jsonl: " + err.message);
      }
    };
    reader.readAsText(file, "utf-8");
  };

  const tipEl = document.getElementById("tooltip");
  document.addEventListener("mouseover", (e) => {
    const t = e.target.closest("[data-tip]");
    if (!t) { tipEl.style.display = "none"; return; }
    tipEl.innerHTML = esc(t.getAttribute("data-tip")).replace(/\n/g, "<br>");
    tipEl.style.display = "block";
  });
  document.addEventListener("mousemove", (e) => {
    if (tipEl.style.display === "block") {
      tipEl.style.left = Math.min(window.innerWidth - 430, e.clientX + 14) + "px";
      tipEl.style.top = Math.min(window.innerHeight - 90, e.clientY + 14) + "px";
    }
  });
  document.addEventListener("mouseout", (e) => {
    if (!e.relatedTarget || !e.relatedTarget.closest || !e.relatedTarget.closest("[data-tip]")) {
      tipEl.style.display = "none";
    }
  });

  refreshHeaderMetadata();
  applyFilters();
})();
</script>
</body>
</html>
"""


def create_review_report(
    source_dir: Path,
    output_dir: Path,
    *,
    cds_path: Path | None = None,
    chunk_size: int = 2500,
) -> tuple[int, int]:
    """Build an interactive HTML review report atomically in a new or empty output directory."""
    source_dir, output_dir = Path(source_dir), Path(output_dir)
    arrays_jsonl = source_dir / "arrays.jsonl"
    if not arrays_jsonl.is_file():
        raise ValueError(f"missing arrays.jsonl in {source_dir}")
    if chunk_size < 1:
        raise ValueError("chunk_size must be at least 1")
    if output_dir.exists() and (not output_dir.is_dir() or any(output_dir.iterdir())):
        raise ValueError(f"choose a new or empty report directory: {output_dir}")

    run_meta: dict = {}
    run_json = source_dir / "run.json"
    if run_json.is_file():
        try:
            run_meta = json.loads(run_json.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise ValueError(f"{run_json}: {exc}") from exc

    records_len: dict[tuple[str, str], int] = {}
    records_len_by_fid: dict[str, int] = {}
    total_records = 0
    records_tsv = source_dir / "records.tsv"
    if records_tsv.is_file():
        with records_tsv.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            if not reader.fieldnames or not {"source_file", "fasta_id", "length_nt"} <= set(reader.fieldnames):
                raise ValueError(f"{records_tsv}: expected source_file, fasta_id and length_nt columns")
            for line_no, row in enumerate(reader, 2):
                try:
                    total_records += 1
                    length_nt = int(row["length_nt"])
                    if length_nt < 0:
                        raise ValueError("negative length_nt")
                    records_len[(row["source_file"], row["fasta_id"])] = length_nt
                    records_len_by_fid[row["fasta_id"]] = length_nt
                except (KeyError, TypeError, ValueError) as exc:
                    raise ValueError(f"{records_tsv}, line {line_no}: {exc}") from exc

    cds_by_id = load_optional_cds(cds_path) if cds_path is not None else {}

    raw_arrays: list[dict] = []
    siblings_by_rec: dict[tuple[str, str], list[tuple[str, int, int]]] = defaultdict(list)
    with arrays_jsonl.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            try:
                array = json.loads(line)
                if not isinstance(array, dict):
                    raise ValueError("expected a JSON object")
                aid = str(array["array_id"])
                sf = str(array.get("source_file", ""))
                fid = str(array["fasta_id"])
                s1 = int(array["start"]) + 1
                e1 = int(array["end"])
                raw_arrays.append((line_number, array))
                siblings_by_rec[(sf, fid)].append((aid, s1, e1))
            except (KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
                raise ValueError(f"{arrays_jsonl}, line {line_number}: {exc}") from exc

    portal_arrays: list[dict] = []
    total_units = 0

    for ord_idx, (line_number, array) in enumerate(raw_arrays):
        try:
            units_out, sp1_set, sp2_set, c_counts, d_counts = validate_and_extract_units(array)
            aid = str(array["array_id"])
            sf_full = str(array.get("source_file", ""))
            sf_base = Path(sf_full).name if sf_full else ""
            fid = str(array["fasta_id"])
            arch = array["architecture"]
            strand = array["strand"]
            start0 = int(array["start"])
            end0 = int(array["end"])
            seq_fwd = str(array.get("sequence_forward", ""))
        except (KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"{arrays_jsonl}, line {line_number}: {exc}") from exc

        total_units += len(units_out)
        rec_len = records_len.get((sf_full, fid)) or records_len_by_fid.get(fid) or end0

        u_genomic = sorted(units_out, key=lambda x: (x[1], x[2]))
        gaps_genomic = {}
        gap_vals: list[int] = []
        for i in range(len(u_genomic) - 1):
            u_left, u_right = u_genomic[i], u_genomic[i + 1]
            g_nt = u_right[1] - u_left[2] - 1
            gap_vals.append(g_nt)
            g_seq = ""
            if 1 <= g_nt <= 36 and seq_fwd:
                rel_s = u_left[2] - start0
                rel_e = (u_right[1] - 1) - start0
                if 0 <= rel_s <= rel_e <= len(seq_fwd):
                    g_seq = seq_fwd[rel_s:rel_e]
            elif g_nt > 36 and seq_fwd:
                rel_s = u_left[2] - start0
                rel_e = (u_right[1] - 1) - start0
                if 0 <= rel_s < rel_e <= len(seq_fwd):
                    g_seq = seq_fwd[rel_s : rel_s + 12] + "..." + seq_fwd[rel_e - 12 : rel_e]
            gaps_genomic[f"{u_left[0]}_{u_right[0]}"] = [g_nt, g_seq]

        max_gap = max(gap_vals) if gap_vals else 0
        med_gap = round(median_value(gap_vals), 1)
        uc = len(units_out)
        u_uniq = round((len(sp1_set) + len(sp2_set)) / (2.0 * uc), 4) if uc > 0 else 0.0
        compact = 1 if max_gap <= 150 else 0
        hc = 1 if (compact and uc >= 4 and u_uniq >= 0.75) else 0

        c_cons = array.get("C_consensus") or (c_counts.most_common(1)[0][0] if c_counts else "")
        d_cons = array.get("D_consensus") or (d_counts.most_common(1)[0][0] if d_counts else "")

        sel_prov = array.get("selection_provenance") or {}
        sel_score = sel_prov.get("selection_score", "") if isinstance(sel_prov, dict) else ""
        if isinstance(sel_score, float) and math.isfinite(sel_score):
            sel_score = round(sel_score, 4)
        elif sel_score != "" and not isinstance(sel_score, int):
            sel_score = ""

        cds_ctx = compute_cds_context(strand, units_out, cds_by_id.get(fid, [])) if cds_by_id else None
        sibs = [[s_aid, s_s, s_e] for (s_aid, s_s, s_e) in siblings_by_rec[(sf_full, fid)] if s_aid != aid]

        portal_arrays.append({
            "ord": ord_idx,
            "id": aid,
            "fid": fid,
            "sf": sf_base,
            "sf_full": sf_full,
            "arch": arch,
            "st": strand,
            "s": start0 + 1,
            "e": end0,
            "span": end0 - start0,
            "rlen": rec_len,
            "uc": uc,
            "sub": len(array.get("subarrays") or ()) or 1,
            "maxg": max_gap,
            "medg": med_gap,
            "compact": compact,
            "hc": hc,
            "u_uniq": u_uniq,
            "cc": str(c_cons),
            "dc": str(d_cons),
            "score": sel_score,
            "cds": cds_ctx,
            "sibs": sibs,
            "units": units_out,
            "gaps": gaps_genomic,
        })

    output_dir.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".review-", dir=output_dir.parent) as temporary:
        stage = Path(temporary) / "report"
        data_dir = stage / "data"
        data_dir.mkdir(parents=True)

        fp_short = str(run_meta.get("fingerprint", "default"))[:12]
        manifest = {
            "version": str(run_meta.get("version", "")),
            "status": str(run_meta.get("status", "completed")),
            "architecture": str(run_meta.get("architecture", "")),
            "records": total_records or int(run_meta.get("records", 0) or 0),
            "arrays": len(portal_arrays),
            "units": total_units,
            "has_cds": bool(cds_by_id),
            "storage_key": f"tigr_as_review_{fp_short}",
        }

        (data_dir / "manifest.js").write_text(
            f"window.TIGR_PORTAL_MANIFEST = {safe_js_json(manifest)};\nwindow.TIGR_ARRAYS_DATA = [];\n",
            encoding="utf-8",
        )
        script_tags = ['<script src="data/manifest.js"></script>']

        n_chunks = max(1, math.ceil(len(portal_arrays) / chunk_size)) if portal_arrays else 0
        for c_idx in range(n_chunks):
            part = portal_arrays[c_idx * chunk_size : (c_idx + 1) * chunk_size]
            part_name = f"arrays_part_{c_idx + 1:03d}.js"
            (data_dir / part_name).write_text(
                f"window.TIGR_ARRAYS_DATA.push.apply(window.TIGR_ARRAYS_DATA, {safe_js_json(part)});\n",
                encoding="utf-8",
            )
            script_tags.append(f'<script src="data/{part_name}"></script>')

        (stage / "index.html").write_text(
            HTML_TEMPLATE.replace("<!--__DATA_SCRIPTS__-->", "\n".join(script_tags)),
            encoding="utf-8",
        )

        if output_dir.exists():
            output_dir.rmdir()  # Succeeds only if still empty.
        os.replace(stage, output_dir)

    return len(portal_arrays), total_units


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="TIGR-AS output directory containing arrays.jsonl")
    parser.add_argument("--out", type=Path, required=True, help="New or empty report directory")
    parser.add_argument("--cds", type=Path, default=None, help="Optional 1-based inclusive CDS TSV table")
    parser.add_argument("--chunk-size", type=int, default=2500, help="Maximum arrays per JS data shard (default: 2500)")
    args = parser.parse_args()
    try:
        n_arrays, n_units = create_review_report(args.input, args.out, cds_path=args.cds, chunk_size=args.chunk_size)
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f"review_report: {error}\n")
    print(f"{args.out / 'index.html'} ({n_arrays} arrays, {n_units} units)")


if __name__ == "__main__":
    main()
