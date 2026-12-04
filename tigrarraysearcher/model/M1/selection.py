"""Select frozen Stem calls from DNA-derived candidates without reference labels."""

import importlib.util
import math
from pathlib import Path

import numpy as np

from .conflicts import conflict_graph
from .geometry import actual_geometry
from .features import features
from . import scoring


def load_ranker_code(path):
    spec = importlib.util.spec_from_file_location("frozen_ranker_code", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def select_record(record, model, code):
    cs = record["candidates"]
    vectors = []
    for c in cs:
        vector = code.feature_vector(c)
        if list(vector) != model["feature_names"]:
            raise ValueError("Feature schema differs from frozen ranker for " + record["locus_id"])
        if any(not math.isfinite(v) for v in vector.values()):
            raise ValueError("Nonfinite DNA feature")
        vectors.append(list(vector.values()))
    scores = code.predict(np.asarray(vectors, dtype=float), model) if vectors else np.zeros(0)
    chosen = code.selected_indices(cs, scores, conflict_graph(cs), model["threshold"])
    return chosen, scores


def select_calls(sequence, calls, model, ranker_code=None):
    """Select one final annotation set from DNA-generated raw Stem calls.

    No reference IDs, reference intervals, labels, or lookup tables are accepted.
    Supply a frozen ranker code module/path; default is the sibling implementation.
    Every returned call contains the same actual evidence units used for scoring.
    """
    if ranker_code is None:
        ranker_code = scoring
    code = load_ranker_code(ranker_code) if isinstance(ranker_code, (str, Path)) else ranker_code
    candidates = []
    rendered = []
    for i, call in enumerate(calls, 1):
        if call["architecture"] != "stem":
            continue
        compact, actual = actual_geometry(sequence, call, f"F.C{i:05}")
        candidates.append(
            dict(
                candidate_id=compact["candidate_id"],
                strand=compact["strand"],
                whole=compact["unit_intervals0"],
                core=compact["core_intervals0"],
                role_geometry=compact["model_role_geometry0"],
                geometry_source=compact["geometry_source"],
                f=features(call, compact),
            )
        )
        rendered.append(actual)
    chosen, scores = select_record(dict(locus_id="input", candidates=candidates), model, code)
    audit = dict(
        input_candidates=len(candidates),
        final_arrays=len(chosen),
        final_units=sum(len(rendered[i]["units"]) for i in chosen),
        reference_labels_used=False,
        selection_method="frozen reference-agreement ranker and actual-core competition; not calibrated probability",
        selected=[
            dict(
                candidate_id=candidates[i]["candidate_id"],
                score=float(scores[i]),
                geometry_source=candidates[i]["geometry_source"],
            )
            for i in chosen
        ],
    )
    return [rendered[i] for i in chosen], audit
