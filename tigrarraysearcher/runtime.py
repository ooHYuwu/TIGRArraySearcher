"""Load and run the bundled DNA engines without evaluation references."""

from __future__ import annotations

import json
import math
import time
from dataclasses import replace
from pathlib import Path

HERE = Path(__file__).resolve().parent
_STATE = None


def initialize(architecture, expected_native_backend=None):
    """Initialize one fixed architecture per worker process."""
    global _STATE
    if architecture not in ("stem", "dual", "both"):
        raise ValueError("Unknown architecture: " + str(architecture))
    if expected_native_backend is not None:
        from .native import backend_info

        if backend_info() != expected_native_backend:
            raise RuntimeError("Worker native backend differs from the one recorded in run.json")
    if _STATE is not None:
        if _STATE["architecture"] != architecture:
            raise RuntimeError(
                "This worker was initialized for " + _STATE["architecture"]
                + "; use a fresh process for architecture " + architecture
            )
        return _STATE
    from . import annotations, resolver, sequence_postprocess

    state = dict(exporter=annotations, architecture=architecture, resolver=resolver,
                 sequence_postprocess=sequence_postprocess)
    if architecture in ("stem", "both"):
        state.update(_stem_runtime())
    if architecture in ("dual", "both"):
        state.update(_dual_runtime())
    _STATE = state
    return state


def _read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def _stem_runtime():
    from .SL.engine import scan_record
    from .SL.confidence import refined_output
    from .model.M1 import scoring, selection

    return dict(
        stem_scan=scan_record,
        stem_refined=refined_output,
        stem_model=_read_json(HERE / "model/M1/parameters.json"),
        stem_selector=selection,
        stem_code=scoring,
    )


def _dual_runtime():
    from .DR import path_support, terminal_completion
    from .DR.dual_interval_unknown_paths import scan_local_path_pools
    from .model.M3 import selection as member_selection
    from .model.M4 import selection as repair

    model = _read_json(HERE / "model/M4/parameters.json")
    # Geometric candidate rules remain frozen; the training-only selected gate
    # belongs to the model package and may differ across retraining versions.
    structural_config = {k: v for k, v in repair.CONFIG.items() if k != "agreement_gate"}
    model_structure = {k: v for k, v in model["config"].items() if k != "agreement_gate"}
    if model_structure != structural_config:
        raise RuntimeError("Bundled Dual model and annotation configuration disagree")
    gate = model.get("agreement_gate", model["config"].get("agreement_gate"))
    if not isinstance(gate, (int, float)) or isinstance(gate, bool) or not math.isfinite(gate):
        raise RuntimeError("Bundled Dual model has an invalid agreement threshold")
    if "agreement_gate" in model["config"] and model["config"]["agreement_gate"] != gate:
        raise RuntimeError("Bundled Dual model threshold fields disagree")
    policy = model.get("selection_policy", model["config"].get("selection_policy"))
    if policy not in (repair.JOINT_SELECTION_POLICY, repair.ANCHORED_SELECTION_POLICY,
                      repair.CONFIG["selection_policy"]):
        raise RuntimeError("Bundled Dual model has an unknown local selection policy")
    return dict(
        dual_generator=terminal_completion,
        dual_path_pools=scan_local_path_pools,
        dual_selector=member_selection,
        dual_refiner=path_support,
        dual_repair=repair,
        dual_repair_model=model,
    )


def scan_task(task):
    """Scan one validated FASTA record; checkpoints contain selected calls only."""
    start = time.perf_counter()
    state = _STATE
    candidates, branch_audit = [], []
    counts = dict(stem_candidates=0, dual_candidates=0, stem_selected=0, dual_selected=0)
    for architecture, scanner, state_key in (
        ("stem", _scan_stem, "stem_scan"),
        ("dual", _scan_dual, "dual_generator"),
    ):
        if state_key in state:
            calls, audit, candidate_count = scanner(task, state)
            candidates.extend(calls)
            branch_audit.append(audit)
            counts[architecture + "_candidates"] = candidate_count
            counts[architecture + "_selected"] = len(calls)
    selected, audit = state["resolver"].resolve_candidates(candidates)
    selected, refinement_audit = _refine_sequence(
        task["sequence"], selected, audit, state["sequence_postprocess"]
    )
    branch_audit.append(refinement_audit)
    return dict(
        status=_status(task, selected, counts, time.perf_counter() - start),
        selected=[_serialize(candidate) for candidate in selected],
        audit=audit,
        branch_audit=branch_audit,
    )


def _scan_stem(task, state):
    sequence = task["sequence"]
    raw = state["stem_scan"](task["source_file"], task["fasta_id"], sequence, task["cds"])
    raw = [
        state["stem_refined"](call) if call.get("confidence_tier") != "review" else call
        for call in raw
    ]
    selected, audit = state["stem_selector"].select_calls(
        sequence, raw, state["stem_model"], state["stem_code"]
    )
    candidates = [
        _candidate(task, state["exporter"], "stem", call, choice["candidate_id"], choice["score"])
        for call, choice in zip(selected, audit["selected"])
    ]
    return candidates, dict(architecture="stem", **audit), len(raw)


def _scan_dual(task, state):
    sequence = task["sequence"]
    generator = state["dual_generator"]
    # The initial/member branch retains four-seed families. Three-seed families
    # supply extra alternatives only to the final local selection branch.
    initial_paths, local_paths = state["dual_path_pools"](sequence)
    generated = generator.assemble_hypotheses(sequence, initial_paths)
    raw = generated["calls"]
    before = state["dual_selector"].annotate_v2(sequence, raw)
    selected = state["dual_refiner"].refine_calls(sequence, before)
    baseline = dict(arrays=len(selected), units=sum(len(call["units"]) for call in selected))
    selected, repair_audit = state["dual_repair"].annotate_with_audit(
        sequence,
        selected,
        model=state["dual_repair_model"],
        local_paths=local_paths,
    )
    candidate_count = repair_audit.get("candidate_arrays", len(raw))
    audit = dict(
        architecture="dual",
        input_candidates=len(raw),
        before_path_arrays=len(before),
        before_path_units=sum(len(call["units"]) for call in before),
        final_arrays=len(selected),
        final_units=sum(len(call["units"]) for call in selected),
        generation=generated.get("diagnostics", {}),
        selected=[call.get("selection_provenance", {}) for call in selected],
        repair=repair_audit,
        baseline_v3=baseline,
        final_selection_candidate_arrays=candidate_count,
    )
    candidates = []
    for call in selected:
        choice = call["selection_provenance"]
        identity = choice["candidate_id"]
        priority = choice["selection_score"]
        candidates.append(
            _candidate(task, state["exporter"], "dual", call, str(identity), float(priority))
        )
    return candidates, audit, candidate_count


def _candidate(task, exporter, architecture, call, identity, priority):
    call.update(
        source_file=task["source_file"],
        fasta_id=task["fasta_id"],
        sequence_forward=task["sequence"][call["start"] : call["end"]],
        input_sequence_sha256=task["sequence_sha256"],
    )
    return exporter.Candidate(
        architecture + ":" + identity,
        (task["source_file"], task["fasta_id"]),
        architecture,
        call["strand"],
        call["units"],
        (priority,),
        payload=call,
    )


def _refine_sequence(sequence, selected, audit, postprocess):
    refined, post_audit = [], []
    for candidate in selected:
        call = dict(
            candidate.payload,
            architecture=candidate.architecture,
            strand=candidate.strand,
            units=list(candidate.units),
        )
        updated, evidence = postprocess.process_call(sequence, call)
        post_audit.append(dict(candidate_id=candidate.candidate_id, **evidence))
        for decision in audit:
            if decision["candidate_id"] == candidate.candidate_id:
                _refinement_decision(decision, evidence, updated is None)
        if updated is not None:
            refined.append(replace(candidate, units=updated["units"], payload=updated))
    return refined, dict(
        architecture="sequence_refinement",
        method=postprocess.VERSION,
        decisions=post_audit,
        final_arrays=len(refined),
        final_units=sum(len(candidate.units) for candidate in refined),
    )


def _refinement_decision(decision, evidence, excluded):
    decision["selection_before_sequence_refinement"] = decision.get("decision")
    decision["sequence_refinement"] = dict(
        decision=evidence["decision"],
        reason=evidence.get("reason"),
        method=evidence["method"],
    )
    if excluded:
        decision["decision"] = "excluded_sequence_repeat"
        decision.setdefault("reasons", []).append(evidence["reason"])


def _serialize(candidate):
    return dict(
        candidate_id=candidate.candidate_id,
        record_key=list(candidate.record_key),
        architecture=candidate.architecture,
        strand=candidate.strand,
        units=list(candidate.units),
        priority=list(candidate.priority),
        payload=dict(candidate.payload),
    )


def _status(task, selected, counts, elapsed):
    return dict(
        source_file=task["source_file"],
        fasta_id=task["fasta_id"],
        sequence_sha256=task["sequence_sha256"],
        length_nt=len(task["sequence"]),
        cds_count=len(task["cds"]),
        array_count=len(selected),
        unit_count=sum(len(candidate.units) for candidate in selected),
        elapsed_seconds=elapsed,
        **counts,
    )
