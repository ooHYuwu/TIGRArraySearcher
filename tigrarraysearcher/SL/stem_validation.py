"""Conservative sequence evidence for stem candidates, never a probability.

Documented CCN / TG, CG, AG patterns are descriptive annotations, never
eligibility gates. Internal leave-one-unit-out checks are useful
against unstable box assignments, but do not undo discovery's selection bias.
Independent background evaluation remains necessary outside this module.
"""
from collections import Counter
from tigrarraysearcher.record_copy import clone_record as deepcopy
from functools import lru_cache
from statistics import mean

import RNA

from tigrarraysearcher.SL.stem_evidence import internal_family


_NAMES = ("left_arm", "C1", "spacer1", "D1", "internal", "C2", "spacer2", "D2", "right_arm")
_WC = {"AT", "TA", "CG", "GC"}
_GU = {"GT", "TG"}
from tigrarraysearcher.nucleotides import DNA_COMPLEMENT as _DNA_COMP, shannon_entropy as _entropy
_DOCUMENTED_D = {"TG", "CG", "AG"}

# Explicit operational gates, not learned biological limits or calibrated FDR.
GATES = {
    "min_distinct_units": 4,
    "min_box_column_identity": 0.75,
    "min_box_core_mean_identity": 0.9,
    "min_heldout_box_identity": 0.9,
    "min_spacer_distinct": 3,
    "min_spacer_effective_fraction": 0.5,
    "min_spacer_modal_length_fraction": 0.6,
    "min_spacer_column_entropy": 0.75,
    "min_spacer_box_entropy_contrast": 0.5,
    "min_spacer_variable_columns": 3,
    "min_distinct_core_fraction": 0.5,
    "periodic_identity": 0.75,
    "max_periodic_units_fraction": 0.25,
    "max_cross_role_C_fraction": 0.65,
    "min_mean_wc_fraction": 0.7,
    "min_mean_wc_gu_fraction": 0.9,
    "sparse_connector_min_length": 8,
    "sparse_connector_max_core_occupancy": 0.35,
    "sparse_connector_max_units": 4,
    "sparse_connector_min_identity": 0.6,
    "sparse_connector_min_entropy_contrast": 0.25,
    "short_variable_C_max_distinct_units": 4,
    "short_variable_C_min_mean_wc_fraction": 0.9,
    "short_variable_C_min_unit_wc_gu_fraction": 0.95,
}

# These thresholds only label free-RNA auxiliary evidence, never eligibility.
ENSEMBLE_AUXILIARY_THRESHOLDS = {
    "min_mean_arm_probability": 0.5,
    "min_units_arm_probability_supported_fraction": 0.7,
    "unit_arm_probability_support": 0.35,
    "min_fixed_arm_probability": 0.8,
}

# A second tier recognizes coherent short/variable arrays without calling them
# high confidence. Every tier still requires two varying guide positions,
# common box geometry, paired arms and no strong ordinary-repeat explanation.
STRUCTURE_GATES = {
    "min_distinct_units": 2,
    "min_box_core_mean_identity": 0.85,
    "min_shared_box_role_identity": 0.75,
    "min_heldout_box_identity": 0.75,
    "min_distinct_core_fraction": 0.5,
    "min_spacer_distinct": 2,
    "min_spacer_effective_count": 1.8,
    "max_spacer_dominant_fraction": 0.85,
    "min_spacer_modal_length_fraction": 0.5,
    "min_spacer_variable_columns": 2,
    "min_spacer_column_entropy": 0.2,
    "min_spacer_box_entropy_contrast": 0.1,
    "min_unit_wc_gu_fraction": 0.8,
    "min_mean_wc_fraction": 0.65,
    "min_mean_wc_gu_fraction": 0.88,
    "short_two_unit_min_wc_fraction": 0.85,
    "short_two_unit_min_wc_gu_fraction": 0.95,
    "short_two_unit_min_arm_length": 7,
}


def _modal(values):
    return min(Counter(values).items(), key=lambda item: (-item[1], item[0]))[0]


def _columns(sequences):
    cols = list(zip(*sequences))
    return {"consensus": "".join(_modal(c) for c in cols),
            "column_identity": [max(Counter(c).values()) / len(c) for c in cols],
            "column_entropy": [_entropy(c) for c in cols]}


def _box_core(parts):
    # CCN's third base belongs to C even when it varies (doc Fig. S5).
    return parts["C1"][:2] + parts["D1"] + parts["C2"][:2] + parts["D2"]


@lru_cache(maxsize=4096)
def _ensemble_arm_support(dna, left_length, right_length):
    fc = RNA.fold_compound(dna.replace("T", "U"))
    structure, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, ensemble_energy = fc.pf()
    probabilities = fc.bpp()
    n = len(dna)
    right_start = n - right_length + 1  # ViennaRNA uses 1-based indices.
    any_right = [sum(probabilities[i][j] for j in range(right_start, n + 1))
                 for i in range(1, left_length + 1)]
    registered = [probabilities[i][n - i + 1] for i in range(1, min(left_length, right_length) + 1)]
    partners = RNA.ptable(structure)
    return {"mean_arm_probability": mean(any_right),
            "mean_registered_arm_probability": mean(registered),
            "mfe_arm_fraction": sum(partners[i] >= right_start for i in range(1, left_length + 1)) / left_length,
            "mfe_kcal_mol": float(mfe), "ensemble_kcal_mol": float(ensemble_energy)}


def _periodicity(dna):
    # A short repeat is an explicit alternative to role-specific scaffold.
    # This catches multi-base repeats missed by mononucleotide entropy alone.
    candidates = [(sum(a == b for a, b in zip(dna, dna[lag:])) / (len(dna) - lag), lag)
                  for lag in range(2, min(12, len(dna) // 3) + 1)]
    identity, lag = max(candidates)
    return {"short_period_identity": identity, "short_period_length": lag}


def _structure_blockers(metrics, integrity_reasons):
    """Second-tier criteria use sequence roles, not a list of allowed motifs."""
    reasons = list(integrity_reasons)
    if metrics.get("local_family_review_unit_count", 0):
        reasons.append("members_lack_local_family_support")
    if metrics["internal_connector"]["long_unconserved_connector"]:
        reasons.append("sparse_hairpin_cluster_lacks_shared_connector")
    if not metrics["short_variable_C_model_supported"]:
        reasons.append("short_variable_C_model_under_supported")
    if metrics["distinct_core_count"] < STRUCTURE_GATES["min_distinct_units"]:
        reasons.append("fewer_than_two_distinct_modules")
    if metrics["distinct_core_fraction"] < STRUCTURE_GATES["min_distinct_core_fraction"]:
        reasons.append("whole_unit_copy_dominance")
    if (metrics["box_core_mean_identity"] < STRUCTURE_GATES["min_box_core_mean_identity"]
            or metrics["shared_box_role_identity"] < STRUCTURE_GATES["min_shared_box_role_identity"]
            or metrics["leave_one_distinct_unit_out_box_identity"] < STRUCTURE_GATES["min_heldout_box_identity"]):
        reasons.append("common_box_role_model_weak")
    for name in ("spacer1", "spacer2"):
        spacer = metrics[name]
        asymmetric = (metrics.get("asymmetric_spacer_support", {}).get("supported", False)
                      and metrics["asymmetric_spacer_support"]["low_diversity_role"] == name)
        if not asymmetric and (spacer["distinct_count"] < STRUCTURE_GATES["min_spacer_distinct"]
                or spacer["effective_count"] < STRUCTURE_GATES["min_spacer_effective_count"]
                or spacer["dominant_fraction"] > STRUCTURE_GATES["max_spacer_dominant_fraction"]):
            reasons.append(name + "_effective_diversity_weak")
        if (spacer["modal_length_fraction"] < STRUCTURE_GATES["min_spacer_modal_length_fraction"]
                or spacer["modal_length_unit_count"] < 2):
            reasons.append(name + "_length_model_unresolved")
        if not asymmetric and (spacer["variable_columns"] < STRUCTURE_GATES["min_spacer_variable_columns"]
                or spacer["mean_column_entropy"] < STRUCTURE_GATES["min_spacer_column_entropy"]
                or spacer["box_entropy_contrast"] < STRUCTURE_GATES["min_spacer_box_entropy_contrast"]):
            reasons.append(name + "_box_information_contrast_weak")

    if (metrics["periodic_units_fraction"] > GATES["max_periodic_units_fraction"]
            or metrics["cross_role_C_fraction"] > GATES["max_cross_role_C_fraction"]):
        reasons.append("ordinary_periodic_repeat_competes")
    if (metrics["mean_wc_fraction"] < STRUCTURE_GATES["min_mean_wc_fraction"]
            or (metrics["mean_wc_gu_fraction"] < STRUCTURE_GATES["min_mean_wc_gu_fraction"]
                and not metrics.get("conserved_box_single_mismatch_stems", False))
            or min(u["wc_gu_fraction"] for u in metrics["units"]) < STRUCTURE_GATES["min_unit_wc_gu_fraction"]):
        reasons.append("paired_arm_organization_weak")
    if metrics["distinct_core_count"] == 2:
        if any(u["wc_fraction"] < STRUCTURE_GATES["short_two_unit_min_wc_fraction"]
               or u["wc_gu_fraction"] < STRUCTURE_GATES["short_two_unit_min_wc_gu_fraction"]
               or u["arm_length"] < STRUCTURE_GATES["short_two_unit_min_arm_length"] for u in metrics["units"]):
            reasons.append("two_unit_pairing_evidence_weak")
        if (metrics["distinct_arm_pairs"] == 1
                and (metrics["box_core_mean_identity"] < 1
                     or min(metrics[k]["variable_columns"] for k in ("spacer1", "spacer2")) < 3)):
            reasons.append("two_unit_fixed_arms_need_stronger_box_and_spacer_evidence")
    return sorted(set(reasons))


def propose_stem_validation(call, sequence):
    """Return high and structural eligibility, evidence, and oriented geometry.

    ``sequence`` is the forward DNA containing the call; all call coordinates
    refer directly to it. Neither tier is a correctness probability. A call
    failing high eligibility may still have a supported structural organization.
    Free RNA's ensemble is supporting evidence, not a Tas-bound structure.
    """
    sequence = sequence.upper().replace("U", "T")
    reasons, parts, cores = [], [], []
    for unit in call["units"]:
        current = {}
        boundary = unit["end"] if call["strand"] == "-" else unit["start"]
        for name in _NAMES:
            segment = unit["segments"][name]
            expected = segment["end"] if call["strand"] == "-" else segment["start"]
            if expected != boundary:
                reasons.append("stem_segment_order_inconsistent")
            boundary = segment["start"] if call["strand"] == "-" else segment["end"]
            dna = sequence[segment["start"]:segment["end"]]
            if call["strand"] == "-":
                dna = dna.translate(_DNA_COMP)[::-1]
            if dna != segment["sequence"].upper().replace("U", "T"):
                reasons.append("segment_sequence_inconsistent")
            current[name] = dna
        parts.append(current)
        cores.append("".join(current[name] for name in _NAMES))
        genomic_core = sequence[unit["start"]:unit["end"]]
        if call["strand"] == "-":
            genomic_core = genomic_core.translate(_DNA_COMP)[::-1]
        if genomic_core != cores[-1]:
            reasons.append("unit_segment_coverage_inconsistent")
    integrity_reasons = list(reasons)
    metrics = {"unit_count": len(parts), "gates": dict(GATES), "structure_gates": dict(STRUCTURE_GATES),
               "auxiliary_thresholds": dict(ENSEMBLE_AUXILIARY_THRESHOLDS),
               "evidence_scope": "sequence_gate_not_probability;internal_holdout_not_independent_truth"}
    if not parts or any([len(p[k]) for k in ("C1", "D1", "C2", "D2")] != [3, 2, 3, 2]
                        or not p["left_arm"] or not p["right_arm"]
                        or not p["spacer1"] or not p["spacer2"] for p in parts):
        failures = sorted(set(reasons + ["incomplete_stem_segments"]))
        return {"eligible": False, "reasons": failures,
                "structure_supported": False, "structure_reasons": failures,
                "metrics": metrics, "box_model": {}}
    # Do not let duplicated whole units increase independent box evidence.
    distinct_parts = list(dict(zip(cores, parts)).values())
    metrics["distinct_core_count"] = len(distinct_parts)
    metrics["distinct_core_fraction"] = len(distinct_parts) / len(parts)
    if len(distinct_parts) < GATES["min_distinct_units"]:
        reasons.append("too_few_distinct_units")
    if len(parts) == 2:
        reasons.append("two_unit_array_requires_review")
    if metrics["distinct_core_fraction"] < GATES["min_distinct_core_fraction"]:
        reasons.append("whole_unit_copy_dominance")

    model = {k: _columns([p[k] for p in distinct_parts]) for k in ("C1", "D1", "C2", "D2")}
    model["role_status"] = "sequence_inferred;box_boundaries_computational_not_unique;protein_contacts_unconfirmed"
    model["boundary_interpretation"] = "paired-arm unit core;C/D boundaries inferred;not measured mature RNA ends"
    model["boundary_ambiguous"] = None
    model["boundary_status"] = "not_assessed"
    model["documented_pattern_annotation"] = "C=CCN,D in TG/CG/AG;descriptive only;no motif whitelist gate"
    c_third_entropy = mean(model[k]["column_entropy"][2] for k in ("C1", "C2"))
    metrics["C_third_mean_entropy"] = c_third_entropy
    documented = [p["C1"].startswith("CC") and p["C2"].startswith("CC")
                  and p["D1"] in _DOCUMENTED_D and p["D2"] in _DOCUMENTED_D for p in parts]
    metrics["documented_box_units_fraction"] = mean(documented)
    if model["C1"]["consensus"][:2] != model["C2"]["consensus"][:2]:
        reasons.append("asymmetric_C_core_consensus")
    if model["D1"]["consensus"] != model["D2"]["consensus"]:
        reasons.append("asymmetric_D_consensus")
    box_strings = [_box_core(p) for p in distinct_parts]
    box_profile = _columns(box_strings)
    metrics["box_core_mean_identity"] = mean(box_profile["column_identity"])
    metrics["box_core_min_column_identity"] = min(box_profile["column_identity"])
    metrics["box_core_mean_entropy"] = mean(box_profile["column_entropy"])
    metrics["shared_box_role_identity"] = mean(
        sum(a == b for a, b in zip(p["C1"][:2] + p["D1"], p["C2"][:2] + p["D2"])) / 4
        for p in distinct_parts)
    if (metrics["box_core_mean_identity"] < GATES["min_box_core_mean_identity"]
            or metrics["box_core_min_column_identity"] < GATES["min_box_column_identity"]):
        reasons.append("box_position_conservation_weak")
    heldout = []
    for i, actual in enumerate(box_strings):
        training = box_strings[:i] + box_strings[i + 1:]
        if training:
            expected = _columns(training)["consensus"]
            heldout.append(sum(a == b for a, b in zip(actual, expected)) / len(actual))
    metrics["leave_one_distinct_unit_out_box_identity"] = mean(heldout) if heldout else 0.0
    if metrics["leave_one_distinct_unit_out_box_identity"] < GATES["min_heldout_box_identity"]:
        reasons.append("heldout_box_prediction_weak")

    for name in ("spacer1", "spacer2"):
        strings = [p[name] for p in parts]
        modal_length = _modal(list(map(len, strings)))
        # Compare homologous guide positions only within the dominant length;
        # do not turn alignment padding into artificial spacer variation.
        aligned = [s for s in strings if len(s) == modal_length]
        profile = _columns(aligned)
        value = {"distinct_count": len(set(strings)), "effective_count": 2 ** _entropy(strings),
                 "mean_sequence_entropy": mean(_entropy(s) for s in strings),
                 "dominant_fraction": max(Counter(strings).values()) / len(strings),
                 "modal_length": modal_length, "modal_length_fraction": len(aligned) / len(strings),
                 "modal_length_unit_count": len(aligned),
                 "mean_column_entropy": mean(profile["column_entropy"]),
                 "variable_columns": sum(e >= 0.5 for e in profile["column_entropy"])}
        value["effective_fraction"] = min(1.0, value["effective_count"] / len(strings))
        value["box_entropy_contrast"] = value["mean_column_entropy"] - metrics["box_core_mean_entropy"]
        metrics[name] = value
        if (value["distinct_count"] < GATES["min_spacer_distinct"]
                or value["effective_fraction"] < GATES["min_spacer_effective_fraction"]):
            reasons.append(name + "_effective_diversity_weak")
        if value["modal_length_fraction"] < GATES["min_spacer_modal_length_fraction"]:
            reasons.append(name + "_length_model_unstable")
        if (value["mean_column_entropy"] < GATES["min_spacer_column_entropy"]
                or value["variable_columns"] < GATES["min_spacer_variable_columns"]
                or value["box_entropy_contrast"] < GATES["min_spacer_box_entropy_contrast"]):
            reasons.append(name + "_box_information_contrast_weak")

    # C3 may vary within a true box. Rewarding constant C3 alone can move that
    # variable base into a spacer without improving the physical stem. Compare
    # both guide profiles to the constrained box positions instead; conserved
    # box bases absorbed into a spacer dilute its mean positional information.
    metrics["selection_information_units"] = (len(distinct_parts) * max(0., min(
        metrics[name]["box_entropy_contrast"] for name in ("spacer1", "spacer2")))
        * metrics["shared_box_role_identity"])
    metrics["selection_information_method"] = "distinct_units_times_weaker_spacer_contrast_times_shared_box_identity"

    # Pairing discovers hairpins and box equality selects their short motifs;
    # a long, unrelated internal sequence is an explicit competing explanation.
    # Short connectors carry too few columns for this check, so stay neutral.
    internals = [p["internal"] for p in distinct_parts]
    internal_length = _modal(list(map(len, internals)))
    internal_aligned = [s for s in internals if len(s) == internal_length]
    internal_profile = _columns(internal_aligned)
    comparable = len(internal_aligned) >= 2 and internal_length > 0
    internal_identity = mean(internal_profile["column_identity"]) if comparable else None
    internal_entropy = mean(internal_profile["column_entropy"]) if comparable else None
    spacer_entropy = mean(metrics[n]["mean_column_entropy"] for n in ("spacer1", "spacer2"))
    core_occupancy = sum(len(core) for core in cores) / (call["end"] - call["start"])
    internal_contrast = spacer_entropy - internal_entropy if comparable else None
    internal_structure = internal_family(internals)
    metrics["internal_connector"] = {
        "modal_length": internal_length, "modal_length_unit_count": len(internal_aligned),
        "status": "evaluated" if comparable else "empty_connector" if internal_length == 0 else "insufficient_comparable_copies",
        "mean_column_identity": internal_identity, "mean_column_entropy": internal_entropy,
        "spacer_entropy_contrast": internal_contrast,
        "unit_core_occupancy": core_occupancy,
        "long_unconserved_connector": (
            internal_length >= GATES["sparse_connector_min_length"]
            and len(parts) <= GATES["sparse_connector_max_units"]
            and core_occupancy < GATES["sparse_connector_max_core_occupancy"]
            and (not comparable or (internal_identity < GATES["sparse_connector_min_identity"]
                                    and internal_contrast < GATES["sparse_connector_min_entropy_contrast"]))
            and not internal_structure["supported"]),
        "secondary_stem": internal_structure,
        "interpretation": "local connector coherence;not a fixed motif or independent truth"}
    if metrics["internal_connector"]["long_unconserved_connector"]:
        reasons.append("sparse_hairpin_cluster_lacks_shared_connector")

    per_unit = []
    for i, (p, core) in enumerate(zip(parts, cores)):
        pairs = [a + b for a, b in zip(p["left_arm"], p["right_arm"][::-1])]
        denominator = max(len(p["left_arm"]), len(p["right_arm"]))
        wc, gu = sum(pair in _WC for pair in pairs), sum(pair in _GU for pair in pairs)
        per_unit.append({"unit_index": i + 1, "wc_fraction": wc / denominator,
                         "arm_length": min(len(p["left_arm"]), len(p["right_arm"])),
                         "gu_fraction": gu / denominator, "wc_gu_fraction": (wc + gu) / denominator,
                         **_periodicity(core)})
    metrics["units"] = per_unit
    metrics["distinct_left_arms"] = len({p["left_arm"] for p in parts})
    metrics["distinct_right_arms"] = len({p["right_arm"] for p in parts})
    arm_pairs = {(p["left_arm"], p["right_arm"]) for p in parts}
    metrics["distinct_arm_pairs"] = len(arm_pairs)
    metrics["distinct_arm_pair_fraction"] = len(arm_pairs) / len(parts)
    # Compare same-length arms at the same outer offset. Different paired
    # nucleotide types here are descriptive coordinated changes, not a
    # phylogenetically corrected covariation test or a structure alignment.
    paired_changes = 0
    for length in {len(left) for left, right in arm_pairs if len(left) == len(right)}:
        aligned_arms = [(left, right[::-1]) for left, right in arm_pairs if len(left) == len(right) == length]
        for position in range(length):
            supported = {left[position] + right[position] for left, right in aligned_arms
                         if left[position] + right[position] in _WC | _GU}
            paired_changes += any(a[0] != b[0] and a[1] != b[1] for a in supported for b in supported)
    metrics["same_length_arm_offsets_with_paired_changes"] = paired_changes
    metrics["arm_variation_interpretation"] = "descriptive paired changes;not phylogenetically corrected covariation"
    metrics["periodic_units_fraction"] = mean(u["short_period_identity"] >= GATES["periodic_identity"] for u in per_unit)
    c_motif = model["C1"]["consensus"]
    metrics["cross_role_C_fraction"] = mean(
        c_motif in (p["spacer1"] + "N" + p["spacer2"])
        and c_motif in (p["left_arm"] + "N" + p["internal"] + "N" + p["right_arm"]) for p in parts)
    if (metrics["periodic_units_fraction"] > GATES["max_periodic_units_fraction"]
            or metrics["cross_role_C_fraction"] > GATES["max_cross_role_C_fraction"]):
        reasons.append("ordinary_periodic_repeat_competes")
    metrics["mean_wc_fraction"] = mean(u["wc_fraction"] for u in per_unit)
    metrics["mean_wc_gu_fraction"] = mean(u["wc_gu_fraction"] for u in per_unit)
    # A single mismatch in a six-base stem gives 5/6 paired bases. A fixed
    # mean fraction alone rejects it even when several distinct units share
    # all ten box bases. Allow this length-aware structural route only with
    # that compensating repeated evidence; high-confidence gates stay intact.
    full_boxes = ["".join(p[name] for name in ("C1", "D1", "C2", "D2")) for p in distinct_parts]
    metrics["conserved_box_single_mismatch_stems"] = (
        len(distinct_parts) >= 3 and len(set(full_boxes)) == 1
        and all(p["C1"] == p["C2"] and p["D1"] == p["D2"] for p in distinct_parts)
        and all(len(p["left_arm"]) == len(p["right_arm"])
                and len(p["left_arm"]) >= 5
                and sum(a+b not in _WC | _GU for a,b in zip(p["left_arm"], p["right_arm"][::-1])) <= 1
                for p in parts))
    # Adding connector-length outliers must not manufacture a well-established
    # family from a few actual anchors. Retain the outliers as candidates while
    # using the coherent geometry count for the small-model evidence check.
    local_length_model = call.get("evidence", {}).get("length_model")
    if local_length_model:
        # A/B +/-1 variants remain units, but do not count as independent
        # repetitions of the same two-spacer length assignment. Recompute from
        # segments so old saved calls cannot carry an inflated anchor count.
        anchors = {core for p, core in zip(parts, cores)
                   if len(p["spacer1"]) == local_length_model["spacer1"]
                   and len(p["spacer2"]) == local_length_model["spacer2"]
                   and abs(len(p["internal"]) - local_length_model["internal"]) <= 2}
        metrics["local_geometry_anchor_count"] = len(anchors)
    else:
        metrics["local_geometry_anchor_count"] = len(distinct_parts)
    # Membership is evidence for each module, not a privilege inherited from
    # the total size of its array. A box/guide-length variant needs compensating
    # pairing evidence; varying the internal connector alone is not a defect.
    expected_core = box_profile["consensus"]
    length_pair = ((local_length_model["spacer1"], local_length_model["spacer2"])
                   if local_length_model else
                   (metrics["spacer1"]["modal_length"], metrics["spacer2"]["modal_length"]))
    for p, unit in zip(parts, per_unit):
        differences = sum(a != b for a, b in zip(_box_core(p), expected_core))
        pair_matches = (len(p["spacer1"]), len(p["spacer2"])) == length_pair
        strong_variant = (unit["wc_fraction"] >= STRUCTURE_GATES["short_two_unit_min_wc_fraction"]
                          and unit["wc_gu_fraction"] >= STRUCTURE_GATES["short_two_unit_min_wc_gu_fraction"])
        member_reasons = []
        if differences > 1 or (differences and not strong_variant):
            member_reasons.append("box_variant_lacks_compensating_pairing")
        if not pair_matches and (differences or not strong_variant or unit["arm_length"] < 8):
            member_reasons.append("guide_length_variant_lacks_joint_model_support")
        if unit["wc_gu_fraction"] < STRUCTURE_GATES["min_unit_wc_gu_fraction"]:
            member_reasons.append("member_arm_pairing_weak")
        unit["local_family_support"] = {
            "status": "review" if member_reasons else "supported",
            "reasons": member_reasons, "box_core_identity": 1 - differences / 8,
            "spacer_length_pair_matches": pair_matches,
            "model_spacer_lengths": list(length_pair),
            "wc_fraction": unit["wc_fraction"], "paired_fraction": unit["wc_gu_fraction"],
            "interpretation": "membership in this local sequence model;not independent biological confidence"}
    metrics["local_family_review_unit_count"] = sum(
        u["local_family_support"]["status"] == "review" for u in per_unit)
    if metrics["local_family_review_unit_count"]:
        reasons.append("members_lack_local_family_support")
    few_variable = (metrics["local_geometry_anchor_count"] <= GATES["short_variable_C_max_distinct_units"]
                    and c_third_entropy > 0)
    metrics["short_variable_C_model_supported"] = not few_variable or (
        metrics["box_core_mean_identity"] == 1
        and all(metrics[name]["modal_length_fraction"] == 1 for name in ("spacer1", "spacer2"))
        and metrics["mean_wc_fraction"] >= GATES["short_variable_C_min_mean_wc_fraction"]
        and min(u["wc_gu_fraction"] for u in per_unit) >= GATES["short_variable_C_min_unit_wc_gu_fraction"])
    if not metrics["short_variable_C_model_supported"]:
        reasons.append("short_variable_C_model_under_supported")
    if (metrics["mean_wc_fraction"] < GATES["min_mean_wc_fraction"]
            or metrics["mean_wc_gu_fraction"] < GATES["min_mean_wc_gu_fraction"]):
        reasons.append("arm_sequence_pairing_weak")
    # Low diversity in one guide is not absence of that guide role. Keep the
    # high-tier reasons and ambiguous boundaries; only the structural tier can
    # use this compensating-evidence route. Both invariant guides still fail.
    strong_roles = [name for name in ("spacer1", "spacer2")
                    if metrics[name]["distinct_count"] >= 4
                    and metrics[name]["effective_count"] >= 3
                    and metrics[name]["variable_columns"] >= 3
                    and metrics[name]["box_entropy_contrast"] >= .75]
    weak = next((name for name in ("spacer1", "spacer2") if name not in strong_roles), None)
    asym = (len(strong_roles) == 1 and weak is not None
            and metrics[weak]["mean_sequence_entropy"] >= 1.2
            and metrics["distinct_core_count"] >= 4
            and metrics["distinct_arm_pairs"] >= 3
            and metrics["box_core_mean_identity"] >= .95
            and metrics["shared_box_role_identity"] >= .95
            and metrics["leave_one_distinct_unit_out_box_identity"] >= .9
            and all(metrics[n]["modal_length_fraction"] == 1 for n in ("spacer1", "spacer2"))
            and metrics["mean_wc_fraction"] >= .85
            and min(u["wc_gu_fraction"] for u in per_unit) >= .95
            and min(u["arm_length"] for u in per_unit) >= 7
            and ((comparable and internal_length >= 3 and internal_identity >= .75)
                 or internal_structure["supported"]))
    metrics["asymmetric_spacer_support"] = {
        "supported": bool(asym), "low_diversity_role": weak if asym else None,
        "interpretation": "compensating scaffold evidence;structural tier only;spacer boundary uniqueness unresolved"}
    if asym:
        metrics["selection_information_units"] = (len(distinct_parts)
            * min(.5, metrics[strong_roles[0]]["box_entropy_contrast"] / 2)
            * metrics["shared_box_role_identity"])
        metrics["selection_information_method"] = "asymmetric_guides_compensated_by_variable_paired_arms_and_shared_scaffold"
    structure_reasons = _structure_blockers(metrics, integrity_reasons)
    evaluate_ensemble = not reasons or not structure_reasons
    metrics["structure_method"] = "ViennaRNA partition function; mean probability left arm pairs to right arm"
    metrics["structure_status"] = "evaluated" if evaluate_ensemble else "not_evaluated_prior_gate_failed"
    metrics["auxiliary_flags"] = []
    metrics["ensemble_interpretation"] = "free RNA only;low support does not exclude a protein-bound fold and does not gate either tier"
    if evaluate_ensemble:
        for u, p, core in zip(per_unit, parts, cores):
            u.update(_ensemble_arm_support(core, len(p["left_arm"]), len(p["right_arm"])))
        metrics["mean_arm_probability"] = mean(u["mean_arm_probability"] for u in per_unit)
        metrics["arm_probability_supported_units_fraction"] = mean(
            u["mean_arm_probability"] >= ENSEMBLE_AUXILIARY_THRESHOLDS["unit_arm_probability_support"] for u in per_unit)
        metrics["mfe_arm_below_half_units"] = sum(u["mfe_arm_fraction"] < 0.5 for u in per_unit)
        if (metrics["mean_arm_probability"] < ENSEMBLE_AUXILIARY_THRESHOLDS["min_mean_arm_probability"]
                or metrics["arm_probability_supported_units_fraction"] < ENSEMBLE_AUXILIARY_THRESHOLDS["min_units_arm_probability_supported_fraction"]):
            metrics["auxiliary_flags"].append("free_RNA_ensemble_arm_support_weak")
        if metrics["distinct_arm_pairs"] == 1 and metrics["mean_arm_probability"] < ENSEMBLE_AUXILIARY_THRESHOLDS["min_fixed_arm_probability"]:
            metrics["auxiliary_flags"].append("fixed_arm_with_weak_ensemble")
    model.update(start=call["start"], end=call["end"], strand=call["strand"],
                 sequence_forward=sequence[call["start"]:call["end"]],
                 units=[{"start": u["start"], "end": u["end"], "segments": deepcopy(u["segments"])} for u in call["units"]])
    for unit, actual_parts, evidence in zip(model["units"], parts, per_unit):
        unit["evidence"] = {"local_family_support": deepcopy(evidence["local_family_support"])}
        for name in _NAMES:
            unit["segments"][name]["sequence"] = actual_parts[name]
    return {"eligible": not reasons, "reasons": sorted(set(reasons)),
            "structure_supported": not structure_reasons, "structure_reasons": structure_reasons,
            "metrics": metrics, "box_model": model}
