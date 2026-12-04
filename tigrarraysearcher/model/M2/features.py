"""Frozen Dual feature transform and linear score evaluation."""

import math
from tigrarraysearcher.nucleotides import shannon_entropy as entropy

import numpy as np

from .feature_stats import stats


def profile(strings):
    if not strings:
        return [0.0, 0.0, 0.0, 0.0]
    w = min(map(len, strings))
    n = len(strings)
    return [
        len(set(strings)) / n,
        sum(entropy("".join(s[i] for s in strings)) for i in range(w)) / max(1, w),
        sum(entropy(s) for s in strings) / n,
        w,
    ]


def features(c):
    f = stats(c)
    us = c["units"]
    n = len(us)
    s1 = profile([u[5] for u in us])
    s2 = profile([u[6] for u in us])
    loop = profile(c["training"]["loop_strings"])
    edge = profile(c["training"]["edge_strings"])
    span = max(u[3] for u in us) - min(u[2] for u in us)
    ordered = sorted(us, key=lambda u: u[2])
    gaps = [b[2] - a[3] for a, b in zip(ordered, ordered[1:])]
    d = {k: float(v) for k, v in f.items() if k not in ("C", "D")}
    d.update(
        n_log=math.log1p(n),
        anchor_log=math.log1p(f["anchor"]),
        dense_log=math.log1p(f["dense"]),
        score_log=math.log1p(max(0, f["score"])),
        dense_fraction=f["dense"] / n,
        anchor_fraction=f["anchor"] / n,
        core_density=sum(u[3] - u[2] for u in us) / max(1, span),
        connection10_fraction=sum(g <= 10 for g in gaps) / max(1, len(gaps)),
        connection100_fraction=sum(g <= 100 for g in gaps) / max(1, len(gaps)),
        exact_fraction=f["exact"] / n,
        excess_members=max(0, n - f["anchor"] / 2) / n,
        min_spacer_entropy=min(s1[1], s2[1]),
        min_spacer_sequence_entropy=min(s1[2], s2[2]),
        loop_entropy=loop[1],
        edge_entropy=edge[1],
        loop_edge_entropy=loop[1] - edge[1],
        loop_distinct=loop[0],
        edge_distinct=edge[0],
        loop_len=loop[3],
        edge_len=edge[3],
        spacer_len_difference=abs(s1[3] - s2[3]),
        mean_mismatch_sq=f["mismatch"] ** 2,
        paired_dense=f["paired"] * f["dense"],
        asym_dense=f["asym"] * f["dense"],
    )
    for role, text in [("C", f["C"]), ("D", f["D"])]:
        for i, b in enumerate(text):
            for base in "ACGT":
                d[f"{role}{i}_{base}"] = float(b == base)
    for role, strings in [
        ("loop", c["training"]["loop_strings"]),
        ("edge", c["training"]["edge_strings"]),
    ]:
        for i in range(4):
            total = sum(len(s) > i for s in strings)
            for base in "ACGT":
                d[f"{role}{i}_{base}"] = sum(len(s) > i and s[i] == base for s in strings) / max(
                    1, total
                )
    return d


def predict(x, fit):
    return (x - np.array(fit["mean"])) / np.array(fit["sd"]) @ np.array(fit["beta"]) + fit[
        "intercept"
    ]
