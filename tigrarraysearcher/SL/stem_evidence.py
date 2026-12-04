"""Optional scaffold evidence; all positions are local to fixed segments."""
from collections import Counter
from functools import lru_cache

import RNA

PAIRS = {"AT", "TA", "CG", "GC", "GT", "TG"}


@lru_cache(maxsize=4096)
def internal_stem(sequence):
    """Describe an internal hairpin without moving either box boundary.

    Pair positions are zero-based offsets in the connector, not genomic
    coordinates. MFE is auxiliary; a positive free-RNA fold is not required.
    """
    best = None
    for left in range(len(sequence)):
        for right in range(left + 10, len(sequence)):
            length = 0
            while right - left - 2 * length >= 4:
                if sequence[left + length] + sequence[right - length] not in PAIRS:
                    break
                length += 1
            if length < 4:
                continue
            pairs = [(left + i, right - i) for i in range(length)]
            wc = sum(sequence[a] + sequence[b] not in {"GT", "TG"} for a, b in pairs)
            rank = (length, wc, -left, right)
            if best is None or rank > best[0]:
                best = rank, pairs
    if best is None:
        return {"status": "not_supported", "pair_offsets": [], "pair_count": 0}
    structure, energy = RNA.fold(sequence.replace("T", "U"))
    partners = RNA.ptable(structure)
    pairs = best[1]
    return {"status": "paired_candidate", "pair_offsets": [list(p) for p in pairs],
            "pair_count": len(pairs), "mfe_structure": structure,
            "mfe_kcal_mol": float(energy),
            "mfe_registered_pair_fraction": sum(partners[a + 1] == b + 1 for a, b in pairs) / len(pairs)}


def internal_family(sequences):
    """Require a recurring fixed-segment geometry, not isolated good folds."""
    evidence = [internal_stem(s) for s in sequences]
    keys = [(len(s), tuple(map(tuple, e["pair_offsets"]))) if e["pair_count"] else None
            for s, e in zip(sequences, evidence)]
    counts = Counter(k for k in keys if k is not None)
    dominant = max(counts, key=lambda k: (counts[k], k)) if counts else None
    matched = [s for s, key in zip(sequences, keys) if dominant is not None and key == dominant]
    fraction = len(matched) / len(sequences) if sequences else 0
    # Repeated identical connectors already have sequence evidence. Structural
    # rescue requires actual sequence variation and at least three observations.
    supported = len(matched) >= 3 and len(set(matched)) >= 2 and fraction >= .75
    changed = 0
    if dominant:
        for a, b in dominant[1]:
            pairs = {s[a] + s[b] for s in matched}
            changed += any(x[0] != y[0] and x[1] != y[1] for x in pairs for y in pairs)
    return {"supported": supported, "matching_units": len(matched),
            "matching_fraction": fraction, "distinct_connectors": len(set(matched)),
            "paired_change_positions": changed, "units": evidence,
            "interpretation": "fixed-connector repeated pairing geometry;not phylogenetically corrected covariation"}
