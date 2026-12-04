"""Combine explicit sequence/structure checks; do not manufacture probabilities."""
from tigrarraysearcher.record_copy import clone_record as deepcopy
from tigrarraysearcher.unit_geometry import evidence_units, intersection_length, merge_intervals

from .stem_validation import propose_stem_validation


# Identifier recorded in validation evidence for this frozen method.
VALIDATION_METHOD_VERSION = "0.5.1.dev7"


def assess(call):
    flags = []
    units = call["units"]
    # Union CDS spans so overlapping annotations cannot double-count bases.
    intervals = merge_intervals((a['start'], a['end']) for a in call.get('cds_context', []))
    core_units, core_source = evidence_units(call)
    cores = merge_intervals((u['start'], u['end']) for u in core_units)
    overlap = intersection_length(cores, intervals)
    core_nt = sum(b-a for a,b in cores)
    overlap_fraction = overlap / core_nt if core_nt else 0
    if overlap_fraction > 0.5:
        flags.append("majority_of_unit_cores_overlap_supplied_cds")
    if len(units) == 2:
        flags.append("only_two_stem_units")
    if call.get("touches_search_boundary"):
        flags.append("search_boundary_may_truncate_array")
    context = call.get("cds_context", [])
    call["review_flags"] = flags
    call["support_level"] = "review" if flags else "supported"
    call["support_meaning"] = "sequence organization only; heuristic review categories, not validated probabilities"
    call["cds_core_overlap_fraction"] = round(overlap_fraction, 4)
    call["cds_core_source"] = core_source
    call["context_status"] = ("not_supplied" if not context else "near_supplied_cds" if
                              context[0]["distance_nt"] <= 5000 else "distant_from_supplied_cds")
    return call


def validate_structure(call, sequence):
    result = propose_stem_validation(call, sequence)
    result["method_version"] = VALIDATION_METHOD_VERSION
    result["probability_calibrated"] = False
    call["validation"] = result
    return call


def assign_confidence(call, *, for_selection=False):
    result = call["validation"]
    reasons = list(result["reasons"])
    context_reasons = []
    location_notes = []
    if call.get("cds_core_overlap_fraction", 0) > 0.5:
        location_notes.append("majority_of_unit_cores_overlap_supplied_cds")
    coding = call.get("coding_context", {})
    if coding.get("status") != "ok":
        context_reasons.append("coding_context_not_evaluated")
    elif coding["overlap_fraction"] > 0.5:
        location_notes.append("majority_of_unit_cores_overlap_predicted_cds")
    # Coding prediction and weak competing discoveries cannot disprove an RNA
    # organization. They qualify the highest tier, not erase structural support.
    structure_supported = result.get("structure_supported", result["eligible"])
    if result["eligible"] and not reasons and not context_reasons:
        tier = "high_confidence"
    elif structure_supported:
        tier = "structure_supported"
    else:
        tier = "review"
    call["context_reasons"] = context_reasons
    call["location_notes"] = location_notes
    call["confidence_reasons"] = list(dict.fromkeys(reasons + context_reasons))
    call["confidence_tier"] = tier
    call['confidence_tier_scope'] = 'selection_time' if for_selection else 'final_report'
    if for_selection:
        call['selection_tier'] = tier
        call['selection_policy'] = 'Stem structural evidence ranking;Dual retains coding-context priority'
        call['selection_scope'] = 'local_candidate_competition'
    call["support_level"] = call["confidence_tier"]
    call["support_meaning"] = "Explicit sequence/structure criteria; not a calibrated probability or functional confirmation"
    model = result.get('box_model', {})
    call['evidence_dimensions'] = {
        'array_organization': 'supported' if structure_supported else 'unresolved',
        'box_pairing': result.get('metrics', {}).get('box_pairing_status', 'local_sequence_and_arm_model'),
        'guide_phase': model.get('role_status', 'not_assessed'),
        'boundary_status': model.get('boundary_status', 'ambiguous' if model.get('boundary_ambiguous') else 'not_assessed'),
        'processing_boundary': 'unresolved',
        'family_context': call.get('context_status', 'not_supplied'),
        'coding_location': 'majority_CDS_overlap' if location_notes else 'not_flagged',
        'coding_competition': 'not_inferred_from_overlap',
        'ordinary_repeat_competition': 'present' if any('periodic_repeat' in r or 'copy' in r for r in reasons) else 'not_flagged'}
    if 'boundary_evidence' in call:
        call['evidence_dimensions']['segmentation_competition'] = call['boundary_evidence']['status']
        call['evidence_dimensions']['spacer_length_model'] = (
            'noncanonical' if call['boundary_evidence']['lengths']['noncanonical_model'] else
            'within_8_10' if call['boundary_evidence']['lengths']['complete_spacer_annotation'] else 'not_assessed')
        alternatives=call['boundary_evidence']['competing_segmentations']
        supported=[a for a in alternatives if a['confidence_tier'] in ('high_confidence','structure_supported')]
        compared=[a['sensitivity'] for a in supported if 'ranking_changes_over_checked_weights' in a.get('sensitivity',{})]
        call['evidence_dimensions']['length_prior_sensitivity'] = (
            'pairwise_ranking_sensitive' if any(a['ranking_changes_over_checked_weights'] for a in compared) else
            'no_pairwise_switch_in_checked_range' if compared else 'not_assessed')
        _, unit_source = evidence_units(call)
        model_strand = (model.get('strand', call.get('strand', '.'))
                        if unit_source.startswith('validation.') else call.get('strand', '.'))
        call['evidence_dimensions']['supported_direction_competition'] = (
            'present' if any(a['segmentation']['strand'] != model_strand for a in supported) else 'not_observed')
    return call


def refined_output(call):
    """Use supported box-guided units and preserve original discovery geometry."""
    output = deepcopy(call)
    model = output["validation"].get("box_model", {})
    if model.get("units"):
        output["discovery_interval"] = {"start": output["start"], "end": output["end"]}
        output["discovery_units"] = output["units"]
        output["discovery_strand"] = output.get("strand", ".")
        output['period_units'] = model.get('period_units', [])
        output["units"] = model.get('guide_units') or model["units"]
        output["strand"] = model["strand"]
        output["start"] = model["start"]
        output["end"] = model["end"]
        output["sequence_forward"] = model["sequence_forward"]
        output["boundary_kind"] = "paired_arm_core"
        output["boundary_ambiguous"] = model.get("boundary_ambiguous", model.get("ambiguous"))
        output['phase_status'] = model.get('role_status', 'not_assessed')
        output['boundary_status'] = model.get('boundary_status', 'ambiguous' if output['boundary_ambiguous'] else 'not_assessed')
    return output
