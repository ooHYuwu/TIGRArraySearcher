"""Discover paired-arm, double C-spacer-D arrays without a fixed box sequence.

Coordinates are relative to the input DNA, zero based and half open. Both DNA
orientations are searched; inferred boxes are sequence evidence, not experimentally
assigned RNA contacts or processing boundaries.
"""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from tigrarraysearcher.record_copy import clone_record as deepcopy
from statistics import mean, median

import RNA
import numpy as np
from tigrarraysearcher.native import seed_candidates as _native_seeds


from tigrarraysearcher.nucleotides import DNA_COMPLEMENT as _COMP
_WC = {"AT", "TA", "CG", "GC"}
_GU = {"GT", "TG"}

DEFAULT_CONFIG = {"spacer_min": 6, "spacer_max": 14, "internal_max": 24,
                  "arm_min": 6, "arm_max": 16, "pair_min": 0.80,
                  "min_units": 2, "locus_gap": 800, "subarray_gap": None,
                  "grouping": "family", "rescue_flank": 800,
                  "spacer_tolerance": 1, "both_strands": True,
                  "rescue_box_variants": True, "paired_core_discovery": True,
                  "wobble_seed": True, "joint_spacer_models": True,
                  "extend_paired_arms": True, "joint_rescue_models": False,
                  "seed_free_discovery": True, "family_unit_rescue": True,
                  "core_span_check": False}


def _rc(seq):
    return seq.translate(_COMP)[::-1]


def _pair(a, b):
    pair = a + b
    return 1.0 if pair in _WC else 0.75 if pair in _GU else 0.0


def _segment(seq, start, end):
    return {"start": start, "end": end, "sequence": seq[start:end]}


def _units(seq, cfg):
    """Short paired seeds nominate stems; C/D organization selects them."""
    if _native_seeds is not None:
        rows=_native_seeds(seq,cfg)
        if rows is not None:
            return _seed_rows(seq,cfg,rows)
    k = cfg.get("_seed_length", 4)
    index = defaultdict(list)
    for p in range(len(seq) - k + 1):
        word = seq[p:p + k]
        if "N" not in word and len(set(word)) > 1:
            index[word].append(p)
    found = {}
    # Index all observed dinucleotides, including IUPAC/unknown letters. The
    # original rescue rules count substitutions, rather than requiring ACGT.
    box_index = defaultdict(list)
    for position in range(len(seq) - 1):
        box_index[seq[position:position + 2]].append(position)
    box_matches = {}
    def matching_boxes(word, budget):
        key = (word, budget)
        if key not in box_matches:
            if budget == 0:
                box_matches[key] = box_index.get(word, ())
            else:
                box_matches[key] = sorted(p for observed, places in box_index.items()
                                          if (observed[0] != word[0]) + (observed[1] != word[1]) <= budget
                                          for p in places)
        return box_matches[key]
    seed_scores = {}
    min_sp, max_sp = cfg["spacer_min"], cfg["spacer_max"]
    min_loop = 10 + 2 * min_sp
    max_loop = 10 + 2 * max_sp + cfg["internal_max"]
    for word, positions in index.items():
        partners = index.get(_rc(word), ())
        if k == 4 and cfg.get("wobble_seed"):
            # GU already contributes to the complete-arm pairing model. A
            # single GU in a four-base register must not make that register
            # undiscoverable merely because its WC run is interrupted.
            opposite = _rc(word)
            wobble_words = [opposite[:i] + ("T" if base == "C" else "G") + opposite[i + 1:]
                            for i, base in enumerate(opposite) if base in "CA"]
            seed_words = wobble_words if cfg.get("_wobble_seed_only") else [opposite, *wobble_words]
            partners = sorted({p for seed in seed_words for p in index.get(seed, ())})
        if not partners:
            continue
        for left in positions:
            lo = bisect_left(partners, left + k + min_loop)
            hi = bisect_right(partners, left + k + max_loop + 2 * cfg["arm_max"])
            for right in partners[lo:hi]:
                partner_word = seq[right:right + k]
                seed_key = (word, partner_word)
                if seed_key not in seed_scores:
                    seed_scores[seed_key] = sum(_pair(word[i], partner_word[k - i - 1]) for i in range(k))
                seed_score = seed_scores[seed_key]
                # Extend away from the loop. A single mismatch is allowed,
                # but no arbitrary tail is added beyond the last pairing.
                outer, outer_score, misses = 0, 0.0, 0
                best_outer, best_score = 0, 0.0
                while outer + k < cfg["arm_max"] and left - outer > 0 and right + k + outer < len(seq):
                    value = _pair(seq[left - outer - 1], seq[right + k + outer])
                    misses += value == 0
                    if misses > 1:
                        break
                    outer += 1
                    outer_score += value
                    if value and outer_score - 0.7 * outer > best_score - 0.7 * best_outer:
                        best_outer, best_score = outer, outer_score
                outer, outer_score = best_outer, best_score
                inner_score, inner_misses = 0.0, 0
                for inner in range(cfg["arm_max"] - k - outer + 1):
                    arm_len = k + outer + inner
                    c1 = left + k + inner
                    rstart = right - inner
                    if rstart - c1 < min_loop:
                        break
                    if inner:
                        value = _pair(seq[c1 - 1], seq[rstart])
                        inner_score += value
                        inner_misses += value == 0
                        if inner_misses > 1:
                            break
                    support = (seed_score + outer_score + inner_score) / arm_len
                    if arm_len < cfg["arm_min"] or support < cfg["pair_min"]:
                        continue
                    if arm_len < 6 and support < 0.95:
                        continue
                    c_box = seq[c1:c1 + 3]
                    d2 = rstart - 2
                    d_box = seq[d2:rstart]
                    consensus = cfg.get("_box_consensus")
                    if "N" in c_box + d_box or (not consensus and len(set(c_box + d_box)) < 3):
                        continue
                    if consensus:
                        expected_c, expected_d = consensus
                        outside_changes = sum(a != b for a, b in zip(c_box[:2] + d_box, expected_c[:2] + expected_d))
                        if outside_changes > 1:
                            continue
                    expected_c = consensus[0][:2] if consensus else c_box[:2]
                    c_positions = matching_boxes(expected_c, 1 - outside_changes if consensus else 0)
                    lower_c = max(d2 - max_sp - 3, c1 + 3 + min_sp + 2)
                    upper_c = d2 - min_sp - 3
                    # Increasing spacer_b means decreasing C2 coordinate.
                    for c2 in reversed(c_positions[bisect_left(c_positions, lower_c):bisect_right(c_positions, upper_c)]):
                        spacer_b = d2 - c2 - 3
                        if consensus:
                            changes_c = outside_changes + sum(a != b for a, b in zip(seq[c2:c2 + 2], expected_c[:2]))
                            if changes_c > 1:
                                continue
                        elif seq[c2:c2 + 2] != c_box[:2]:
                            continue
                        expected_d = consensus[1] if consensus else d_box
                        d_budget = 1 - changes_c if consensus else int(cfg["rescue_box_variants"] and arm_len >= 8 and support >= 0.95)
                        d_positions = matching_boxes(expected_d, d_budget)
                        lower_d = max(c1 + 3 + min_sp, c2 - 2 - cfg["internal_max"])
                        upper_d = min(c1 + 3 + max_sp, c2 - 2)
                        for d1 in d_positions[bisect_left(d_positions, lower_d):bisect_right(d_positions, upper_d)]:
                            spacer_a = d1 - c1 - 3
                            internal = c2 - d1 - 2
                            if not 0 <= internal <= cfg["internal_max"]:
                                continue
                            changes = 0
                            if consensus:
                                changes = changes_c + sum(a != b for a, b in zip(seq[d1:d1 + 2], expected_d))
                                if changes > 1:
                                    continue
                                if changes and (arm_len < 7 or support < 0.95):
                                    continue
                            else:
                                changes = sum(a != b for a, b in zip(seq[d1:d1 + 2], d_box))
                                # A strong stem can nominate a coordinated D
                                # variant before any exact three-unit family.
                                if changes and (not cfg["rescue_box_variants"] or changes > 1
                                                or arm_len < 8 or support < 0.95):
                                    continue
                            score = support + min(arm_len, 10) * 0.025 - abs(spacer_a - spacer_b) * 0.015 - changes * 0.08
                            key = (c1, d1, c2, d2)
                            if key in found and score <= found[key]["score"]:
                                continue
                            start, end = left - outer, right + k + outer
                            cuts = (start, c1, c1 + 3, d1, d1 + 2, c2, c2 + 3, d2, rstart, end)
                            names = ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm")
                            parts = {name: _segment(seq, a, b) for name, a, b in zip(names, cuts, cuts[1:])}
                            # Mild length priors resolve ambiguous box placements,
                            # never substitute for pairing and four ordered boxes.
                            unit = {"start": start, "end": end, "segments": parts,
                                    "score": round(score, 4), "box_C": consensus[0] if consensus else c_box,
                                    "box_D": consensus[1] if consensus else d_box,
                                    "evidence": {"arm_length": arm_len, "pair_fraction": round(support, 4),
                                                 "box_assignment": "inferred_local_sequence", "seed_length": k,
                                                 "seed_pair_score": seed_score,
                                                 "box_mismatches_to_consensus": changes,
                                                 "box_variant_rescued": bool(changes)}}
                            key = (c1, d1, c2, d2)
                            if key not in found or score > found[key]["score"]:
                                found[key] = unit
    return list(found.values())


def _seed_rows(seq,cfg,rows):
    """Materialize only winners, retaining Python rounding and insertion order."""
    found={};consensus=cfg.get('_box_consensus');k=cfg.get('_seed_length',4)
    names=('left_arm','C1','spacer1','D1','internal','C2','spacer2','D2','right_arm')
    for start,end,c1,d1,c2,d2,rstart,arm,support,changes,seed_score,score in rows:
        key=(c1,d1,c2,d2)
        if key in found and score<=found[key]['score']:continue
        cuts=(start,c1,c1+3,d1,d1+2,c2,c2+3,d2,rstart,end)
        parts={name:_segment(seq,a,b) for name,a,b in zip(names,cuts,cuts[1:])}
        found[key]=dict(start=start,end=end,segments=parts,score=round(score,4),
            box_C=consensus[0] if consensus else seq[c1:c1+3],
            box_D=consensus[1] if consensus else seq[d2:rstart],
            evidence=dict(arm_length=arm,pair_fraction=round(support,4),
                box_assignment='inferred_local_sequence',seed_length=k,seed_pair_score=seed_score,
                box_mismatches_to_consensus=changes,box_variant_rescued=bool(changes)))
    return list(found.values())


def _paired_core_units(seq, cfg):
    """Nominate complete box/arm geometries without a short paired seed.

    Numpy scores all short arm registers together. Only complete two-spacer
    geometries are considered. With a learned consensus, one box-core change
    is allowed for local rescue. Without it, both C cores and both D boxes
    must match exactly, and the caller requires repeated coherent units.
    No universal box sequence or reference annotation is supplied here.
    """
    if len(seq) < 32:
        return []
    alphabet = np.zeros(256, dtype=np.int8)
    for i, base in enumerate(b"ACGT", 1):
        alphabet[base] = i
    raw = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    dna = np.pad(alphabet[raw], cfg["arm_max"])
    matrix = np.zeros((5, 5), dtype=np.int8)
    for pair in _WC:
        matrix[alphabet[ord(pair[0])], alphabet[ord(pair[1])]] = 4
    for pair in _GU:
        matrix[alphabet[ord(pair[0])], alphabet[ord(pair[1])]] = 3
    families = defaultdict(dict)
    consensus = cfg.get("_box_consensus")
    minimum, maximum = cfg["spacer_min"], cfg["spacer_max"]
    pad = cfg["arm_max"]
    for core_length in range(10 + 2 * minimum, 10 + 2 * maximum + cfg["internal_max"] + 1):
        positions = np.arange(5, len(seq) - core_length - 4)
        if not len(positions):
            continue
        # Complete four-box organization is necessary at every arm length.
        # Find its possible coordinates first, then evaluate arms only there.
        # Byte comparisons preserve IUPAC letters instead of treating them as
        # ACGT matches. Full original checks below still select the result.
        d2_positions = positions + core_length - 2
        admissible = np.zeros(len(positions), dtype=bool)
        if consensus:
            expected_c, expected_d = consensus
            outside = np.zeros(len(positions), dtype=np.int8)
            for offset, expected in enumerate(expected_c[:2]):
                outside += raw[positions + offset] != ord(expected)
            for offset, expected in enumerate(expected_d):
                outside += raw[d2_positions + offset] != ord(expected)
        for spacer in range(minimum, maximum + 1):
            if not 0 <= core_length - 10 - 2 * spacer <= cfg['internal_max']:
                continue
            c2_positions = positions + core_length - spacer - 5
            d1_positions = positions + spacer + 3
            if consensus:
                changes = outside.copy()
                for offset, expected in enumerate(expected_c[:2]):
                    changes += raw[c2_positions + offset] != ord(expected)
                for offset, expected in enumerate(expected_d):
                    changes += raw[d1_positions + offset] != ord(expected)
                admissible |= changes <= 1
            else:
                matches = np.ones(len(positions), dtype=bool)
                for offset in range(3):
                    matches &= raw[positions + offset] == raw[c2_positions + offset]
                for offset in range(2):
                    matches &= raw[d1_positions + offset] == raw[d2_positions + offset]
                admissible |= matches
        positions = positions[admissible]
        if not len(positions):
            continue
        scores = np.zeros(len(positions), dtype=np.int16)
        paired = scores.copy()
        wc = scores.copy()
        best = np.full(len(positions), -1.0)
        lengths = scores.copy()
        supports = np.zeros(len(positions))
        for arm in range(1, cfg["arm_max"] + 1):
            values = matrix[dna[positions + pad - arm], dna[positions + pad + core_length + arm - 1]]
            scores += values
            paired += values > 0
            wc += values == 4
            if arm < 5:
                continue
            if arm == 5:
                # Two nonpairs in the first five positions can never satisfy
                # any longer register's <=1-nonpair condition. Keep every
                # other register, including those whose score can recover.
                keep = paired >= 4
                positions = positions[keep]
                scores, paired, wc = scores[keep], paired[keep], wc[keep]
                best, lengths, supports = best[keep], lengths[keep], supports[keep]
                if not len(positions):
                    break
            quality = scores / 4 - 0.65 * arm
            valid = (paired >= arm - 1) & (wc >= arm / 2) & (scores >= 3.2 * arm)
            valid &= (positions >= arm) & (positions + core_length + arm <= len(seq))
            better = valid & (quality > best)
            best[better] = quality[better]
            lengths[better] = arm
            supports[better] = scores[better] / (4 * arm)
        for index in np.flatnonzero(lengths):
            c1 = int(positions[index])
            rstart = c1 + core_length
            d2 = rstart - 2
            c_box, d_box = seq[c1:c1 + 3], seq[d2:rstart]
            if "N" in c_box + d_box:
                continue
            expected_c, expected_d = consensus or (c_box, d_box)
            if not consensus and len(set(c_box + d_box)) < 3:
                continue
            allowed_changes = 1 if consensus else 0
            outside_changes = sum(a != b for a, b in zip(c_box[:2] + d_box, expected_c[:2] + expected_d))
            if outside_changes > allowed_changes:
                continue
            for spacer_b in range(minimum, maximum + 1):
                c2 = d2 - spacer_b - 3
                c_changes = outside_changes + sum(a != b for a, b in zip(expected_c[:2], seq[c2:c2 + 2]))
                if c_changes > allowed_changes or (not consensus and seq[c2:c2 + 3] != c_box):
                    continue
                # The weaker, seed-free route requires equal guide-role
                # lengths when originating a family (the length is learned).
                # Existing seeded discovery and local rescue retain their
                # independent A/B length ranges and indel support.
                for spacer_a in (spacer_b,):
                    d1 = c1 + 3 + spacer_a
                    internal = c2 - d1 - 2
                    if not 0 <= internal <= cfg["internal_max"]:
                        continue
                    first_d = seq[d1:d1 + 2]
                    changes = c_changes + sum(a != b for a, b in zip(first_d, expected_d))
                    if changes > allowed_changes or "N" in seq[c2:c2 + 3] + first_d:
                        continue
                    arm = int(lengths[index])
                    support = float(supports[index])
                    start, end = c1 - arm, rstart + arm
                    cuts = (start, c1, c1 + 3, d1, d1 + 2, c2, c2 + 3, d2, rstart, end)
                    names = ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm")
                    parts = {name: _segment(seq, a, b) for name, a, b in zip(names, cuts, cuts[1:])}
                    score = support + min(arm, 10) * .025 - abs(spacer_a - spacer_b) * .015 - changes * .08
                    unit = {"start": start, "end": end, "segments": parts, "score": round(score, 4),
                            "box_C": expected_c, "box_D": expected_d,
                            "evidence": {"arm_length": arm, "pair_fraction": round(support, 4),
                                         "box_assignment": ("learned_joint_paired_core_family" if consensus
                                                            else "inferred_joint_paired_core_family"), "seed_length": 0,
                                         "box_mismatches_to_consensus": changes, "box_variant_rescued": bool(changes),
                                         "discovery_route": "whole_arm_and_box_geometry"}}
                    families[(expected_c, expected_d)][(c1, d1, c2, d2)] = unit
    return [unit for family in families.values() for unit in family.values()]


def _best_length_subset(group, lengths_by_unit, cfg):
    """Reuse the fixed core order and compatibility across all length modes.

    Weight arithmetic and strict include/exclude ties follow the scalar DP.
    Vector operations only compute independent per-unit weights and masks;
    DP additions and the final sum retain the original sequential order.
    """
    modes = ([tuple(cfg['_length_model'][k] for k in ('spacer1','spacer2','internal'))]
             if cfg.get('_length_model') else set(lengths_by_unit))
    order = sorted(range(len(group)), key=lambda i:(group[i]['segments']['D2']['end'],group[i]['segments']['C1']['start']))
    ordered = [group[i] for i in order]
    lengths = np.asarray([lengths_by_unit[i] for i in order], dtype=np.int64)
    a,b,internal = lengths.T
    scores = np.asarray([u['score'] for u in ordered], dtype=np.float64)
    strong = np.asarray([u['evidence']['arm_length']>=8 and u['evidence']['pair_fraction']>=0.95 for u in ordered])
    ends = [u['segments']['D2']['end'] for u in ordered]
    compatible = np.asarray([bisect_right(ends,u['segments']['C1']['start'],hi=i) for i,u in enumerate(ordered)])
    best_subset = None
    tolerance = cfg['spacer_tolerance']
    for x,y,z in modes:
        da,db = np.abs(a-x),np.abs(b-y)
        distance = da+db
        indices = np.flatnonzero(((da<=tolerance)&(db<=tolerance)) | (strong&(distance<=3)))
        predecessors = np.searchsorted(indices,compatible[indices]).tolist()
        weights = (1+scores[indices]-0.3*distance[indices]-0.2*np.maximum(0,np.abs(internal[indices]-z)-2)).tolist()
        values,chosen,links = [0.0],[-1],[]
        for i,(previous,weight) in enumerate(zip(predecessors,weights)):
            include = values[previous]+weight
            links.append(chosen[previous])
            if include>values[-1]:
                values.append(include);chosen.append(i)
            else:
                values.append(values[-1]);chosen.append(chosen[-1])
        selected=[];index=chosen[-1]
        while index>=0:
            selected.append(index);index=links[index]
        selected.reverse()
        total=sum(weights[i] for i in selected)
        if best_subset is None or total>best_subset[0]:
            best_subset=(total,[ordered[int(indices[i])] for i in selected],(x,y,z))
    return best_subset


def _arrays(seq, units, cfg):
    families = defaultdict(list)
    for unit in units:
        families[(unit["box_C"][:2], unit["box_D"])].append(unit)
    arrays = []
    for (c_core, d_box), family in families.items():
        family.sort(key=lambda u: (u["start"], u["end"]))
        groups = []
        for unit in family:
            if not groups or unit["start"] - groups[-1][-1]["end"] > cfg["locus_gap"]:
                groups.append([])
            groups[-1].append(unit)
        for group in groups:
            # A and B are repeated guide positions, so each should retain a
            # coherent length across the locus. Select a local length mode
            # rather than imposing a single family-wide nine-base template.
            lengths_by_unit = [(len(u["segments"]["spacer1"]["sequence"]),
                                len(u["segments"]["spacer2"]["sequence"]),
                                len(u["segments"]["internal"]["sequence"])) for u in group]
            _, group, length_model = _best_length_subset(group,lengths_by_unit,cfg)
            if len(group) < cfg["min_units"]:
                continue
            # Scheduling may remove the only candidate that connected two
            # loci. Rebuild connectivity from retained units, not discarded
            # proposals, before treating them as one repeated organization.
            retained_groups = []
            for unit in group:
                if not retained_groups or unit["start"] - retained_groups[-1][-1]["end"] > cfg["locus_gap"]:
                    retained_groups.append([])
                retained_groups[-1].append(unit)
            if len(retained_groups) > 1:
                for retained in retained_groups:
                    if len(retained) >= cfg["min_units"]:
                        arrays.extend(_arrays(seq, retained, cfg))
                continue
            # Two distinct guide positions must vary independently; duplicated
            # hairpins with invariant guide regions are ordinary repeats here.
            a = {u["segments"]["spacer1"]["sequence"] for u in group}
            b = {u["segments"]["spacer2"]["sequence"] for u in group}
            if len(a) < 2 and len(b) < 2:
                continue
            # A single variable guide position can nominate a candidate, but
            # validation must supply compensating scaffold/arm evidence.
            if min(len(a), len(b)) < 2 and max(len(a), len(b)) < 4:
                continue
            pairing = mean(u["evidence"]["pair_fraction"] for u in group)
            if len(group) == 2:
                if min(u["evidence"]["pair_fraction"] for u in group) < 0.95 or min(u["evidence"]["arm_length"] for u in group) < 7:
                    continue
                if any(len(group[0]["segments"][key]["sequence"]) != len(group[1]["segments"][key]["sequence"])
                       for key in ("spacer1", "spacer2")):
                    continue
            elif len(group) == 3 and pairing < 0.88:
                continue
            lengths = [u["end"] - u["start"] for u in group]
            checked_lengths = ([u["segments"]["D2"]["end"] - u["segments"]["C1"]["start"] for u in group]
                               if cfg.get("core_span_check") else lengths)
            if max(checked_lengths) - min(checked_lengths) > 24:
                continue
            linkers = [v["start"] - u["end"] for u, v in zip(group, group[1:])]
            # A long linker is relative to this locus's ordinary spacing.
            # With two units, there is no spacing distribution to learn.
            split_gap = cfg["subarray_gap"]
            if split_gap is None:
                split_gap = (len(seq) if cfg.get("grouping") == "family" else
                             max(30, 3 * median(linkers)) if len(linkers) > 1 else 100)
            subarrays = []
            for i, unit in enumerate(group):
                if i == 0 or unit["start"] - group[i - 1]["end"] > split_gap:
                    subarrays.append({"start": unit["start"], "end": unit["end"], "unit_count": 1})
                else:
                    subarrays[-1]["end"] = unit["end"]
                    subarrays[-1]["unit_count"] += 1
            score = min(1.0, 0.55 + 0.035 * min(len(group), 8) + 0.15 * pairing)
            c_box = c_core + Counter(u["segments"]["C1"]["sequence"][2] for u in group).most_common(1)[0][0]
            anchors = sum(len(u["segments"]["spacer1"]["sequence"]) == length_model[0]
                          and len(u["segments"]["spacer2"]["sequence"]) == length_model[1]
                          and abs(len(u["segments"]["internal"]["sequence"]) - length_model[2]) <= 2
                          for u in group)
            seeded = sum(u["evidence"].get("discovery_route") != "whole_arm_and_box_geometry"
                         or u["evidence"].get("seeded_geometry_available", False) for u in group)
            arrays.append({"start": group[0]["start"], "end": group[-1]["end"], "architecture": "stem",
                           "strand": "+", "score": round(score, 4), "units": group,
                           "subarrays": subarrays, "evidence": {"box_C_consensus": c_box,
                           "box_D_consensus": d_box, "unit_count": len(group), "mean_pair_fraction": round(pairing, 4),
                           "median_unit_length": median(lengths), "distinct_spacer1": len(a), "distinct_spacer2": len(b),
                           "linker_lengths": linkers, "subarray_split_gap": split_gap,
                           "local_geometry_anchor_count": anchors,
                           "seeded_geometry_count": seeded,
                           "unit_overlap_policy": "nonoverlapping_guide_cores;paired_arms_may_overlap",
                           "length_model": {"spacer1": length_model[0], "spacer2": length_model[1], "internal": length_model[2]},
                           "interpretation": "sequence_supported_candidate"}})
    return arrays


def _reverse_coordinates(array, size):
    def convert(obj):
        obj["start"], obj["end"] = size - obj["end"], size - obj["start"]
    convert(array)
    array["strand"] = "-"
    for unit in array["units"]:
        convert(unit)
        for part in unit["segments"].values():
            convert(part)
    for subarray in array["subarrays"]:
        convert(subarray)
    for edge in array.get("evidence", {}).get("assembly_edges", []):
        convert(edge["previous_core"])
        convert(edge["next_core"])


def _joint_spacer_arrays(seq, proposals, cfg):
    families = defaultdict(list)
    for unit in proposals:
        pair = tuple(len(unit["segments"][name]["sequence"]) for name in ("spacer1", "spacer2"))
        families[(unit["box_C"][:2], unit["box_D"], pair)].append(unit)
    return [array for family in families.values() if len(family) >= cfg["min_units"]
            for array in _arrays(seq, family, cfg)]


def _extend_paired_arms(array, seq):
    """Refine outer boundaries after fixing guide cores; do not widen discovery.

    Use the existing extension score and one-mismatch arm model. A 64-base
    arm ceiling bounds downstream folding work, not the biological definition.
    """
    old_bounds = [(u["start"], u["end"]) for u in array["units"]]
    for unit in array["units"]:
        left = unit["segments"]["left_arm"]
        right = unit["segments"]["right_arm"]
        paired = [_pair(a, b) for a, b in zip(left["sequence"], right["sequence"][::-1])]
        misses = sum(value == 0 for value in paired)
        maximum = min(64 - len(paired), unit["start"], len(seq) - unit["end"])
        score, best_score, best = 0.0, 0.0, 0
        for offset in range(maximum):
            value = _pair(seq[unit["start"] - offset - 1], seq[unit["end"] + offset])
            misses += value == 0
            if misses > 1:
                break
            score += value - 0.7
            if value and score > best_score:
                best_score, best = score, offset + 1
        if not best:
            continue
        unit["start"] -= best
        unit["end"] += best
        left.update(start=unit["start"], sequence=seq[unit["start"]:left["end"]])
        right.update(end=unit["end"], sequence=seq[right["start"]:unit["end"]])
        support = mean(_pair(a, b) for a, b in zip(left["sequence"], right["sequence"][::-1]))
        unit["evidence"].update(arm_length=len(left["sequence"]), pair_fraction=round(support, 4),
                                outer_arm_extension_nt=best,
                                arm_boundary_method="fixed guide core;paired outer extension")
    for subarray in array["subarrays"]:
        members = [u for u, (start, end) in zip(array["units"], old_bounds)
                   if subarray["start"] <= start and end <= subarray["end"]]
        if members:
            subarray.update(start=min(u["start"] for u in members), end=max(u["end"] for u in members))
    array.update(start=min(u["start"] for u in array["units"]), end=max(u["end"] for u in array["units"]))
    array["evidence"].update(mean_pair_fraction=round(mean(u["evidence"]["pair_fraction"] for u in array["units"]), 4),
                             median_unit_length=median(u["end"] - u["start"] for u in array["units"]),
                             linker_lengths=[v["start"] - u["end"] for u, v in zip(array["units"], array["units"][1:])])


def _scan_orientation(seq, cfg):
    proposals = _units(seq, dict(cfg, wobble_seed=False))
    arrays = _arrays(seq, proposals, cfg)
    if cfg.get("wobble_seed"):
        wobble = _units(seq, dict(cfg, _wobble_seed_only=True))
        # Preserve the original exact-seed interpretation: an added GU-paired
        # candidate must not erase its length model before validation.
        proposals += wobble
        arrays.extend(_arrays(seq, proposals, cfg))
    if cfg.get("joint_spacer_models"):
        # A noisy best-scoring length mode must not eliminate another repeated
        # A/B assignment before either has been validated. Each exact length
        # family still faces the ordinary box, arm and array evidence checks.
        arrays.extend(_joint_spacer_arrays(seq, proposals, cfg))
    if cfg.get("seed_free_discovery"):
        # Nominate repeated whole-arm geometries even when no uninterrupted
        # short complementary seed exists. De novo units require exact shared
        # C/D cores and equal spacer lengths; final validation remains unchanged.
        whole_arm = _paired_core_units(seq, cfg)
        whole_families = defaultdict(list)
        for unit in whole_arm:
            whole_families[(unit["box_C"], unit["box_D"])].append(unit)
        for family in whole_families.values():
            arrays.extend(_joint_spacer_arrays(seq, family, dict(cfg, min_units=max(3, cfg["min_units"]))))
        proposals += whole_arm
    unique, seen = [], set()
    for candidate in arrays:
        geometry = tuple((u["start"], u["end"], *(u["segments"][n]["start"]
                         for n in ("C1", "D1", "C2", "D2"))) for u in candidate["units"])
        if geometry not in seen:
            unique.append(candidate)
            seen.add(geometry)
    arrays = unique
    if not cfg["rescue_box_variants"]:
        return [deepcopy(array) for array in arrays]
    # Refinement can add a noisy unit or shift a boundary. Keep the original
    # interpretation so validation, rather than discovery, chooses between them.
    refined = list(arrays)
    for array in arrays:
        if array["evidence"]["seeded_geometry_count"] < 2:
            # A seed-free family can also anchor local recovery, but only
            # after its repeated complete geometry passes structural checks.
            from tigrarraysearcher.SL.stem_validation import propose_stem_validation
            if (not cfg.get("seed_free_discovery") or len(array["units"]) < 3
                    or not propose_stem_validation(array, seq)["structure_supported"]):
                continue
        # A learned, multi-unit box family can support one changed core base.
        # This contextual pass cannot originate an array from isolated hairpins.
        lo = max(0, array["start"] - cfg["rescue_flank"])
        hi = min(len(seq), array["end"] + cfg["rescue_flank"])
        consensus = (array["evidence"]["box_C_consensus"], array["evidence"]["box_D_consensus"])
        rescued = _units(seq[lo:hi], dict(cfg, _box_consensus=consensus,
                                         arm_min=min(5, cfg["arm_min"])))
        # The learned family supplies sequence context for a weaker inverted
        # seed; require a longer, well-paired arm to compensate. This is local
        # recovery, not another all-genome short-seed scan.
        rescued.extend(_units(seq[lo:hi], dict(cfg, _box_consensus=consensus,
                                               _seed_length=3, arm_min=max(8, cfg["arm_min"]),
                                               pair_min=max(0.9, cfg["pair_min"]))))
        if cfg["paired_core_discovery"]:
            from tigrarraysearcher.SL.stem_validation import propose_stem_validation
            if propose_stem_validation(array, seq)["structure_supported"]:
                existing = {tuple(u["segments"][name]["start"] for name in ("C1", "D1", "C2", "D2"))
                            for u in rescued}
                rescued.extend(u for u in _paired_core_units(seq[lo:hi], dict(cfg, _box_consensus=consensus))
                               if tuple(u["segments"][name]["start"] for name in ("C1", "D1", "C2", "D2")) not in existing)
        for unit in rescued:
            unit["start"] += lo
            unit["end"] += lo
            for part in unit["segments"].values():
                part["start"] += lo
                part["end"] += lo
        refined.extend(_arrays(seq, rescued + array["units"], cfg))
        if cfg.get("joint_rescue_models"):
            # Local rescue must preserve the same spacer alternatives as the
            # initial search. A noisy modal register must not erase an extended
            # coherent family before structural validation sees it.
            refined.extend(_joint_spacer_arrays(seq, rescued + array["units"], cfg))
    # Keep weak extensions reviewable, and retain the coherent local members
    # as a competing proposal. Otherwise the larger array can suppress the
    # original strong family before the caller has a chance to choose it.
    from tigrarraysearcher.SL.stem_validation import propose_stem_validation
    alternatives = []
    seen_members = set()
    for array in refined:
        validation = propose_stem_validation(array, seq)
        array["units"] = deepcopy(array["units"])
        member_metrics = validation["metrics"].get("units", [])
        supported = []
        for unit, metrics in zip(array["units"], member_metrics):
            status = metrics["local_family_support"]
            unit["evidence"]["local_family_support"] = status
            if status["status"] == "supported":
                supported.append(unit)
        geometry = tuple((u["start"], u["end"], u["segments"]["C1"]["start"]) for u in supported)
        if 2 <= len(supported) < len(array["units"]) and geometry not in seen_members:
            seen_members.add(geometry)
            # A subset must own its coordinate dictionaries: minus-strand
            # projection mutates each proposal and must transform each unit
            # exactly once, even when another proposal has the same geometry.
            alternatives.extend(_arrays(seq, deepcopy(supported), cfg))
    result = refined + alternatives
    if cfg.get("family_unit_rescue"):
        result += _recover_family_members(seq, result, proposals, cfg)
    if cfg.get("extend_paired_arms"):
        for array in result:
            _extend_paired_arms(array, seq)
            validated = propose_stem_validation(array, seq)
            for unit, metrics in zip(array["units"], validated["metrics"].get("units", [])):
                unit["evidence"]["local_family_support"] = metrics["local_family_support"]
    if cfg.get('_expanded_boxed_discovery', False):
        from tigrarraysearcher.SL.stem_joint_assembly import assemble_oriented as nominate_boxed_families
        result.extend(nominate_boxed_families(seq, cfg))
    return result


def _recover_family_members(seq, arrays, proposals, cfg):
    """Recover isolated exact members using a learned, supported local family.

    Existing guide registers are fixed. Every added unit has both complete
    boxes, the learned guide lengths and strong paired arms; the whole model
    must pass validation again. A shared family is not proof of cotranscription.
    """
    from tigrarraysearcher.SL.stem_validation import propose_stem_validation
    key = lambda u: tuple(u["segments"][n]["start"] for n in ("C1", "D1", "C2", "D2"))
    result, seen = [], set()
    for array in arrays:
        if len(array["units"]) < 3 or not propose_stem_validation(array, seq)["structure_supported"]:
            continue
        model = array["evidence"]["length_model"]
        c, d = array["evidence"]["box_C_consensus"], array["evidence"]["box_D_consensus"]
        expected = (c, d, c, d)
        exact = lambda u: tuple(u["segments"][n]["sequence"] for n in ("C1", "D1", "C2", "D2")) == expected
        if sum(exact(u) for u in array["units"]) < 3:
            continue
        anchor = {key(u) for u in array["units"]}
        signature = (c, d, tuple(model.values()), tuple(sorted(anchor)))
        if signature in seen:
            continue
        seen.add(signature)
        additions = {}
        for unit in proposals:
            p = unit["segments"]
            if key(unit) in anchor or not exact(unit):
                continue
            if any(len(p[n]["sequence"]) != model[n] for n in ("spacer1", "spacer2")):
                continue
            if abs(len(p["internal"]["sequence"]) - model["internal"]) > 2:
                continue
            if unit["evidence"]["arm_length"] < 5 or unit["evidence"]["pair_fraction"] < .9:
                continue
            lo, hi = p["C1"]["start"], p["D2"]["end"]
            if any(lo < u["segments"]["D2"]["end"] and hi > u["segments"]["C1"]["start"] for u in array["units"]):
                continue
            additions[key(unit)] = unit
        if not additions:
            continue
        for merged in _arrays(seq, deepcopy(array["units"] + list(additions.values())),
                              dict(cfg, locus_gap=len(seq), _length_model=model)):
            observed = {key(u) for u in merged["units"]}
            if not anchor < observed or not propose_stem_validation(merged, seq)["structure_supported"]:
                continue
            merged["evidence"].update(grouping_method="supported_anchor_with_revalidated_exact_members",
                distance_determines_membership=False, transcriptional_continuity="unresolved",
                recovered_exact_members=len(observed-anchor))
            for unit in merged["units"]:
                unit["evidence"]["family_recovery_anchor"] = key(unit) in anchor
            result.append(merged)
    return result


def _fold_support(array, fold_cache=None):
    """Reuse RNA folds within one scan; calculate arm support per unit."""
    if fold_cache is None:
        fold_cache = {}
    for unit in array["units"]:
        segments = unit["segments"]
        rna = "".join(segments[name]["sequence"] for name in
                      ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm"))
        fold_key = rna.replace("T", "U")
        folded = fold_cache.get(fold_key)
        if folded is None:
            structure, mfe = RNA.fold(fold_key)
            folded = (structure, mfe, tuple(RNA.ptable(structure)))
            fold_cache[fold_key] = folded
        structure, mfe, partners = folded
        left_len = len(segments["left_arm"]["sequence"])
        right_start = len(rna) - len(segments["right_arm"]["sequence"])
        paired = sum(partners[i + 1] > right_start for i in range(left_len))
        unit["evidence"].update({"mfe_kcal_mol": round(mfe, 3), "mfe_structure": structure,
                                 "mfe_arm_pair_fraction": round(paired / left_len, 4),
                                 "structure_method": "ViennaRNA RNA.fold; descriptive support"})


def scan_stem(seq: str, config=None, *, keep_competing=False) -> list[dict]:
    """Return candidate stem arrays, scanning both strands by default.

    Config is an optional dictionary. Search limits are practical defaults, not
    biological definitions. Unit/segment sequence strings follow inferred RNA
    orientation even on the minus strand; genomic coordinates always increase.
    """
    cfg = DEFAULT_CONFIG.copy()
    if config:
        cfg.update(config)
    seq = seq.upper().replace("U", "T")
    arrays = _scan_orientation(seq, cfg)
    if cfg["both_strands"]:
        reverse = _rc(seq)
        reverse_arrays = _scan_orientation(reverse, cfg)
        for array in reverse_arrays:
            _reverse_coordinates(array, len(seq))
        arrays.extend(reverse_arrays)
    selected = []
    seen = set()
    for array in sorted(arrays, key=lambda x: (-len(x["units"]),
                                              -mean(u["score"] for u in x["units"]), x["start"])):
        key = (array["strand"], tuple((u["start"], u["end"],
               tuple(u["segments"][name]["start"] for name in ("C1", "D1", "C2", "D2"))) for u in array["units"]))
        if key in seen:
            continue
        seen.add(key)
        if keep_competing or not any(min(array["end"], a["end"]) - max(array["start"], a["start"]) > 0.5 * min(array["end"] - array["start"], a["end"] - a["start"]) for a in selected):
            selected.append(array)
    # The cache is released at this scan boundary; no cross-record state.
    fold_cache = {}
    for array in selected:
        _fold_support(array, fold_cache)
    if not keep_competing:
        from tigrarraysearcher.SL.stem_families import consolidate_selected_stems
        selected = consolidate_selected_stems(selected, seq, cfg)
    return sorted(selected, key=lambda x: x["start"])
