"""DNA-derived Stem features in original-contig 0-based half-open coordinates."""

from collections import Counter
from statistics import median, pstdev


def average(xs, default=0):
    return sum(xs) / len(xs) if xs else default


def features(c, compact):
    v = c.get("validation", {})
    m = v.get("metrics", {})
    e = c.get("evidence", {})
    units = c["units"]
    s1 = m.get("spacer1", {})
    s2 = m.get("spacer2", {})
    if compact["geometry_source"].startswith("validation."):
        units = v["box_model"][compact["geometry_source"].split(".")[-1]]

    def seq(u, role):
        return u.get("segments", {}).get(role, {}).get("sequence", "").upper().replace("U", "T")

    arms = [len(seq(u, "left_arm")) for u in units]
    boxes = {
        role: Counter(seq(u, role) for u in units).most_common(1)[0][0]
        for role in ("C1", "D1", "C2", "D2")
    }
    exact = sum(all(seq(u, role) == boxes[role] for role in boxes) for u in units)
    pairs = [list(zip(seq(u, "left_arm"), seq(u, "right_arm")[::-1])) for u in units]
    wc = [sum(a + b in ("AT", "TA", "GC", "CG") for a, b in ps) / max(1, len(ps)) for ps in pairs]
    paired = [
        sum(a + b in ("AT", "TA", "GC", "CG", "GT", "TG") for a, b in ps) / max(1, len(ps))
        for ps in pairs
    ]
    out = dict(
        n=len(compact["unit_intervals0"]),
        raw_n=len(c["units"]),
        score=c.get("score", 0),
        blocks=len(c.get("subarrays", [])),
        exact=exact,
        exact_fraction=exact / max(1, len(units)),
        family_exact=e.get("family_discovery_exact_seed_count", e.get("exact_seed_units", 0)),
        mean_arm=average(arms),
        min_arm=min(arms, default=0),
        rendered_mean_wc=average(wc),
        rendered_mean_pair=average(paired),
        metrics_present=int(bool(m)),
        box_metric_present=int("box_core_mean_identity" in m),
        pair_metric_present=int("mean_wc_gu_fraction" in m),
        geometry_changed=int(
            sorted((u["start"], u["end"]) for u in units)
            != sorted((u["start"], u["end"]) for u in c["units"])
        ),
        box_identity=m.get("box_core_mean_identity", 0),
        shared_box_identity=m.get("shared_box_role_identity", 0),
        heldout_box=m.get("leave_one_distinct_unit_out_box_identity", 0),
        information=m.get("selection_information_units", 0),
        min_spacer_entropy=min(s1.get("mean_column_entropy", 0), s2.get("mean_column_entropy", 0)),
        min_spacer_contrast=min(
            s1.get("box_entropy_contrast", 0), s2.get("box_entropy_contrast", 0)
        ),
        min_spacer_distinct=min(s1.get("distinct_count", 0), s2.get("distinct_count", 0)),
        min_spacer_effective=min(s1.get("effective_fraction", 0), s2.get("effective_fraction", 0)),
        min_spacer_modal=min(
            s1.get("modal_length_fraction", 0), s2.get("modal_length_fraction", 0)
        ),
        distinct_core_fraction=m.get("distinct_core_fraction", 0),
        mean_wc=m.get("mean_wc_fraction", 0),
        mean_pair=m.get("mean_wc_gu_fraction", 0),
        local_review_fraction=m.get("local_family_review_unit_count", 0) / max(1, len(units)),
        periodic_fraction=m.get("periodic_units_fraction", 0),
        cross_role=m.get("cross_role_C_fraction", 0),
        primary=int(e.get("schedule_role", "") == "primary"),
        alternative=int(e.get("schedule_role", "") == "competing_alternative"),
        joint=int(
            str(e.get("assembly_algorithm", "")).startswith(
                ("exact_seed_anchored", "bounded_sequential")
            )
        ),
    )
    for role in ("C1", "D1", "C2", "D2", "internal", "spacer1", "spacer2", "left_arm", "right_arm"):
        strings = [seq(u, role) for u in units]
        lengths = [len(s) for s in strings]
        out[role + "_length_mean"] = average(lengths)
        out[role + "_length_sd"] = pstdev(lengths) if lengths else 0
        out[role + "_length_modal_fraction"] = max(Counter(lengths).values(), default=0) / max(
            1, len(lengths)
        )
        out[role + "_distinct_fraction"] = len(set(strings)) / max(1, len(strings))
        if role in ("C1", "D1", "C2", "D2", "internal"):
            for pos in range(4):
                for base in "ACGT":
                    out[f"{role}_prefix{pos}_{base}"] = sum(
                        len(s) > pos and s[pos] == base for s in strings
                    ) / max(1, len(strings))
        if role == "internal":
            for pos in range(4):
                for base in "ACGT":
                    out[f"{role}_suffix{pos}_{base}"] = sum(
                        len(s) > pos and s[-pos - 1] == base for s in strings
                    ) / max(1, len(strings))
    out["rendered_pair_sd"] = pstdev(paired) if paired else 0
    out["rendered_wc_sd"] = pstdev(wc) if wc else 0
    ints = sorted(set(map(tuple, compact["unit_intervals0"])))
    gaps = [b[0] - a[1] for a, b in zip(ints, ints[1:])]
    out["member_gap_median"] = median(gaps) if gaps else 0
    out["member_gap_max"] = max(gaps, default=0)
    out["member_gap_close_fraction"] = sum(g <= 100 for g in gaps) / max(1, len(gaps))
    out["member_gap_800_fraction"] = sum(g <= 800 for g in gaps) / max(1, len(gaps))
    out["member_overlap_fraction"] = sum(g < 0 for g in gaps) / max(1, len(gaps))
    out["whole_span_occupancy"] = (
        sum(b - a for a, b in ints) / max(1, ints[-1][1] - ints[0][0]) if ints else 0
    )
    cores = [
        "".join(seq(u, r) for r in ("C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2"))
        for u in units
    ]
    out["duplicate_core_sequence_fraction"] = 1 - len(set(cores)) / max(1, len(cores))
    return out
