"""Serialize selected arrays, member coordinates, and selection evidence."""
from __future__ import annotations

import csv
import hashlib
import json
from tigrarraysearcher.nucleotides import IUPAC_DNA_COMPLEMENT as _COMPLEMENT
from tigrarraysearcher.record_copy import clone_record as deepcopy
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping, Sequence


VERSION = "single-layer-core-conflict-v1"


_AUDIT_KEYS = {"confidence_tier", "confidence_reasons", "confidence_tier_scope", "support_level",
               "hypothesis_scope", "alternative_candidates", "competing_segmentations", "validation",
               "discovery_units", "review_member_candidates", "boundary_evidence", "selection_context",
               "local_family_support", "model_kind"}


def annotation_payload(value):
    """Preserve sequence, partitions, blocks and provenance; remove candidates/tiers."""
    if isinstance(value, dict):
        return {key: annotation_payload(item) for key, item in value.items() if key not in _AUDIT_KEYS}
    if isinstance(value, list):
        return [annotation_payload(item) for item in value]
    return deepcopy(value)


def unit_parts(unit: Mapping[str, Any]) -> dict:
    """Normalize both formal nested segments and direct named-part schemas."""
    if unit.get("segments"):
        return dict(unit["segments"])
    parts = {key: part for key, part in unit.items()
             if isinstance(part, dict) and all(k in part for k in ("start", "end", "sequence"))
             and key not in ("guide_core", "core")}
    return parts


def core_source(unit: Mapping[str, Any]) -> str:
    if unit.get("guide_core"):
        return "guide_core"
    if all(role in unit_parts(unit) for role in ("C1", "D1", "C2", "D2")):
        return "four_box_extent"
    return "emitted_unit_span_without_role_assignment"


def core_interval(unit: Mapping[str, Any]) -> tuple[int, int]:
    """Use explicit guide core, then four-box extent, then emitted unit span."""
    core = unit.get("guide_core")
    if core and "start" in core and "end" in core:
        start, end = core["start"], core["end"]
    elif all(role in unit_parts(unit) for role in ("C1", "D1", "C2", "D2")):
        boxes = [unit_parts(unit)[role] for role in ("C1", "D1", "C2", "D2")]
        start, end = min(p["start"] for p in boxes), max(p["end"] for p in boxes)
    else:
        if any(role in unit_parts(unit) for role in ("repeat1", "repeat2", "left_arm", "right_arm")):
            raise ValueError("Structured unit has no resolved guide core/four-box geometry; refine the call before final selection")
        start, end = unit["start"], unit["end"]
    return start, end


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    record_key: tuple[str, str]
    architecture: str
    strand: str
    units: Sequence[Mapping[str, Any]]
    priority: tuple[float, ...]
    accepted: bool = True
    rejection_reasons: tuple[str, ...] = ()
    payload: Mapping[str, Any] = field(default_factory=dict, compare=False)

    @property
    def cores(self):
        return tuple(sorted(set(core_interval(unit) for unit in self.units)))

    @property
    def geometry_key(self):
        parts = []
        for unit in self.units:
            boxes = tuple(sorted((name, p["start"], p["end"])
                          for name, p in unit_parts(unit).items()
                          if isinstance(p, dict) and "start" in p and "end" in p))
            parts.append((unit["start"], unit["end"], core_interval(unit), boxes))
        return self.architecture, self.strand, tuple(sorted(parts))


def export_annotations(output: str | Path, selected: Sequence[Candidate], audit: Sequence[dict],
                       *, priority_description: str, minimum_fraction: float = 0.5) -> dict:
    """Export one array/unit set; internal candidates and tiers never enter it."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    arrays, units, parts_rows, annotations = [], [], [], []
    final_ids = {}
    for candidate in selected:
        signature = json.dumps(((candidate.payload.get("input_sequence_sha256", candidate.record_key[0]), candidate.record_key[1]), candidate.geometry_key), separators=(",", ":"))
        array_id = "TIGR_" + hashlib.sha256(signature.encode()).hexdigest()[:16]
        final_ids[(candidate.record_key, candidate.candidate_id)] = array_id
        member_units = [annotation_payload(dict(unit)) for unit in candidate.units]
        for original, unit in zip(candidate.units, member_units):
            unit["segments"] = annotation_payload(unit_parts(original))
            unit["core_geometry_source"] = core_source(original)
            if "sequence" not in unit and "sequence_forward" in candidate.payload:
                offset = candidate.payload["start"]
                sequence = candidate.payload["sequence_forward"][unit["start"]-offset:unit["end"]-offset]
                if candidate.strand == "-":
                    sequence = sequence.translate(_COMPLEMENT)[::-1]
                unit["sequence"] = sequence
        starts = [unit["start"] for unit in member_units]
        ends = [unit["end"] for unit in member_units]
        row = dict(array_id=array_id, source_file=candidate.record_key[0],
                   fasta_id=candidate.record_key[1], architecture=candidate.architecture,
                   strand=candidate.strand, start_1based=min(starts) + 1,
                   end_1based=max(ends), unit_count=len(member_units))
        arrays.append(row)
        annotation = annotation_payload(dict(candidate.payload))
        annotation.update(array_id=array_id, source_file=candidate.record_key[0],
                          fasta_id=candidate.record_key[1], architecture=candidate.architecture,
                          strand=candidate.strand, strand_basis="selected_sequence_model",
                          start=min(starts), end=max(ends), units=member_units,
                          coordinate_system="0-based half-open",
                          interpretation="Selected computational array annotation")
        if "sequence_forward" in candidate.payload:
            # Preserve original array span/sequence including observed terminals;
            # subarrays describe real interruptions separately.
            annotation["start"] = candidate.payload["start"]
            annotation["end"] = candidate.payload["end"]
            row["start_1based"] = annotation["start"] + 1
            row["end_1based"] = annotation["end"]
        annotations.append(annotation)
        for number, unit in enumerate(member_units, 1):
            core_start, core_end = core_interval(unit)
            units.append(dict(unit_id=f"{array_id}|unit={number:03d}", array_id=array_id,
                              unit_index=number, source_file=candidate.record_key[0],
                              fasta_id=candidate.record_key[1], strand=candidate.strand,
                              architecture=candidate.architecture, start_1based=unit["start"] + 1,
                              end_1based=unit["end"], core_start_1based=core_start + 1,
                              core_end_1based=core_end,
                              core_geometry_source=unit["core_geometry_source"], sequence=unit.get("sequence", ""),
                              segments_json=json.dumps(unit.get("segments", {}), ensure_ascii=False)))
            for role, part in sorted(unit["segments"].items(), key=lambda item: (item[1]["start"], item[1]["end"], item[0])):
                parts_rows.append(dict(unit_id=f"{array_id}|unit={number:03d}", array_id=array_id,
                                       unit_index=number, role=role, strand=candidate.strand,
                                       start_0based=part["start"], end_0based_exclusive=part["end"],
                                       sequence=part.get("sequence", "")))
    fields = dict(arrays=["array_id", "source_file", "fasta_id", "architecture", "strand",
                          "start_1based", "end_1based", "unit_count"],
                  units=["unit_id", "array_id", "unit_index", "source_file", "fasta_id", "strand",
                         "architecture", "start_1based", "end_1based", "core_start_1based",
                         "core_end_1based", "core_geometry_source", "sequence", "segments_json"],
                  parts=["unit_id", "array_id", "unit_index", "role", "strand", "start_0based",
                         "end_0based_exclusive", "sequence"])
    for name, rows in (("arrays", arrays), ("units", units), ("parts", parts_rows)):
        with (output / f"{name}.tsv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fields[name], delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    with (output / "arrays.jsonl").open("w", encoding="utf-8") as handle:
        for annotation in annotations:
            handle.write(json.dumps(annotation, ensure_ascii=False) + "\n")
    with (output / "arrays.fna").open("w", encoding="utf-8") as array_fasta, (output / "units.fna").open("w", encoding="utf-8") as unit_fasta:
        for annotation in annotations:
            sequence = annotation.get("sequence_forward", "")
            if annotation["strand"] == "-":
                sequence = sequence.translate(_COMPLEMENT)[::-1]
            if sequence:
                array_fasta.write(f'>{annotation["array_id"]} fasta_id={annotation["fasta_id"]} strand={annotation["strand"]} start_1based={annotation["start"]+1} end_1based={annotation["end"]} sequence_kind=genomic_span_including_gaps\n{sequence}\n')
            for index, unit in enumerate(annotation["units"], 1):
                if unit.get("sequence"):
                    unit_fasta.write(f'>{annotation["array_id"]}|unit={index:03d} start_1based={unit["start"]+1} end_1based={unit["end"]} strand={annotation["strand"]}\n{unit["sequence"]}\n')
    diagnostics = output / "audit"
    diagnostics.mkdir(exist_ok=True)
    with (diagnostics / "selection.jsonl").open("w", encoding="utf-8") as handle:
        for decision in audit:
            rendered = dict(decision)
            key = ((decision["source_file"], decision["fasta_id"]), decision["candidate_id"])
            if key in final_ids:
                rendered["final_array_id"] = final_ids[key]
            handle.write(json.dumps(rendered, ensure_ascii=False) + "\n")
    metadata = dict(method=VERSION, arrays=len(arrays), units=len(units),
                    input_candidates=len(audit), output_scope="single_selected_annotation_set",
                    priority_description=priority_description,
                    core_conflict_minimum_fraction=minimum_fraction,
                    reference_annotations_consumed=False, probability_calibrated=False,
                    interpretation="Computational annotations; the chosen strand does not establish guide activity.")
    (output / "run.json").write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")
    return metadata
