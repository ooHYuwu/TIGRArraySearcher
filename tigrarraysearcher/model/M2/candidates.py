"""Compact DNA-derived Dual features for the frozen selector."""


def compact_call(call, index):
    e = call["evidence"]
    units = []
    for i, u in enumerate(call["units"]):
        s = u["segments"]
        core = u["guide_core"]
        boxes = [s[k] for k in ("C1", "D1", "C2", "D2")]
        mismatch = sum(
            a != b
            for name, cons in [
                ("C1", e["C_consensus"]),
                ("D1", e["D_consensus"]),
                ("C2", e["C_consensus"]),
                ("D2", e["D_consensus"]),
            ]
            for a, b in zip(s[name]["sequence"], cons)
        )
        units.append(
            [
                u["start"],
                u["end"],
                core["start"],
                core["end"],
                mismatch,
                s["spacer1"]["sequence"],
                s["spacer2"]["sequence"],
                s["connection2"]["sequence"],
                [v for box in boxes for v in (box["start"], box["end"])],
                i,
            ]
        )
    return dict(
        index=index,
        strand=call["strand"],
        C=e["C_consensus"],
        D=e["D_consensus"],
        units=units,
        joint_score=e["joint_selection_score"],
        rank=e["family_rank"],
        phase=e["anchor_phase"],
        pairing=e["phase_pairing_evidence"],
        anchor_intervals=e["anchor_seed_interval_count"],
        anchor_geometry=e["anchor_seed_intervals_oriented0"],
        training=e["profile_training"],
    )
