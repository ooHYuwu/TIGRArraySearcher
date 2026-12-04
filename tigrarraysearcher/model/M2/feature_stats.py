"""Local blocks and DNA-derived Dual candidate statistics."""


def blocks(units, gap):
    answer = []
    for u in sorted(units, key=lambda u: (u[2], u[3])):
        if not answer or u[2] - answer[-1][-1][3] > gap:
            answer.append([])
        answer[-1].append(u)
    return answer


def stats(c):
    us = c["units"]
    n = len(us)
    b = blocks(us, 100)
    dense = max(map(len, b), default=0)
    paired = c["pairing"]["pairing_supported_phase"]
    return dict(
        n=n,
        score=c["joint_score"],
        per_score=c["joint_score"] / n,
        dense=dense,
        anchor=c["anchor_intervals"],
        paired=int(paired),
        mismatch=sum(u[4] for u in us) / n,
        exact=sum(u[4] == 0 for u in us),
        seed_spacer=c["training"]["seed_spacer"],
        gap=c["training"]["seed_gap"],
        C=c["C"],
        D=c["D"],
        rank=c["rank"],
        loop_pair=c["pairing"]["loop_pairing"]["outer_pair_weight"],
        edge_pair=c["pairing"]["edge_pairing"]["outer_pair_weight"],
        asym=c["pairing"]["pairing_asymmetry"],
        spacer_diversity=min(len({u[k] for u in us}) / n for k in (5, 6)),
    )
