"""Frozen Stem feature transform, score evaluation and candidate selection."""

import math
import numpy as np

from tigrarraysearcher.model.trees import histogram_bins, tree_prediction


def feature_vector(candidate):
    f = candidate["f"]
    # No coordinates, reference IDs, candidate IDs, old tiers, or motif strings.
    names = (
        "box_identity",
        "shared_box_identity",
        "heldout_box",
        "mean_pair",
        "mean_wc",
        "distinct_core_fraction",
        "periodic_fraction",
        "cross_role",
        "min_spacer_entropy",
        "min_spacer_contrast",
        "min_spacer_effective",
        "min_spacer_modal",
        "local_review_fraction",
        "primary",
        "alternative",
        "joint",
    )
    out = {name: float(f.get(name, 0)) for name in names}
    for name in ("n", "blocks", "information", "min_spacer_distinct"):
        out["log1p_" + name] = math.log1p(max(0, f.get(name, 0)))
    for name in ("box_identity", "shared_box_identity", "heldout_box", "mean_pair"):
        out[name + "_squared"] = out[name] ** 2
        out[name + "_by_log_n"] = out[name] * out["log1p_n"]
    out["box_role_product"] = out["box_identity"] * out["shared_box_identity"]
    out["spacer_by_box"] = out["min_spacer_entropy"] * out["box_identity"]
    out["spacer_by_log_n"] = out["min_spacer_entropy"] * out["log1p_n"]
    out["information_per_unit"] = f.get("information", 0) / max(1, f["n"])
    for key, value in sorted(f.items()):
        if key not in out and isinstance(value, (int, float)) and math.isfinite(value):
            out["raw_" + key] = float(value)
    return out


def predict(x, model):
    result = model["coef"][0] + (
        (x - np.asarray(model["mean"])) / np.asarray(model["scale"])
    ) @ np.asarray(model["coef"][1:])
    if model.get("trees"):
        bins = histogram_bins(x, model["cuts"])
        for tree in model["trees"]:
            result += model["learning_rate"] * tree_prediction(bins, tree)
    return result


def selected_indices(candidates, scores, graph, threshold):
    valid = [i for i, c in enumerate(candidates) if c["f"]["n"] >= 4 and scores[i] >= threshold]
    valid.sort(
        key=lambda i: (
            -scores[i],
            tuple(map(tuple, candidates[i]["core"])),
            candidates[i]["strand"],
            candidates[i]["candidate_id"],
        )
    )
    selected, blocked = [], set()
    for i in valid:
        if i not in blocked:
            selected.append(i)
            blocked.add(i)
            blocked.update(graph[i])
    return selected
