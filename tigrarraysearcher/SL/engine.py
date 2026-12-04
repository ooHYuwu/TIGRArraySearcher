"""Assemble and rank stem-loop candidates in one input DNA window."""
from tigrarraysearcher.boundary import configuration, annotate_lengths, record_competitor
from tigrarraysearcher.coding_context import annotate_coding_context
from tigrarraysearcher.record_copy import clone_record as deepcopy
from tigrarraysearcher.unit_geometry import (
    evidence_units, intersection_length, merge_intervals, physical_unit_blocks,
)

from .confidence import assess, assign_confidence, refined_output, validate_structure
from .stem import DEFAULT_CONFIG, scan_stem
from .stem_families import consolidate_selected_stems


def annotate_competition_scopes(calls, physical_block_gap=800):
    for call in calls:
        if call['architecture'] != 'stem':
            continue
        blocks = physical_unit_blocks(call, physical_block_gap)
        scope = 'gapped_family' if len(blocks) > 1 else 'local_array'
        call['hypothesis_scope'] = scope
        call['competition_scope'] = scope
        if call.get('selection_scope') in ('local_candidate_competition', 'gapped_family_competition'):
            call['selection_scope'] = ('gapped_family_competition' if scope == 'gapped_family'
                                       else 'local_candidate_competition')
        call.setdefault('evidence', {}).update(
            physical_blocks=blocks, physical_block_gap=physical_block_gap,
            model_is_single_local_array=len(blocks) <= 1)


def select_validated_candidates(calls, boundary_config=None, physical_block_gap=800):
    """Compete local arrays separately from multi-block family hypotheses.

    Scope follows actual validated member geometry for every Stem source;
    neither version, nomination route, motif, nor reference labels are used.
    Alternative geometry within each physical scope still competes normally.
    """
    annotate_competition_scopes(calls, physical_block_gap)
    selected = []
    for scope in ('local_array', 'gapped_family'):
        subset = [c for c in calls if c.get('competition_scope', 'local_array') == scope]
        selected.extend(_select_within_physical_scope(subset, boundary_config))
    return sorted(selected, key=lambda c: (c['start'], c['end'], c['architecture']))


def _select_within_physical_scope(calls, boundary_config=None):
    """Resolve same-architecture duplicates after evaluating their evidence.

    Use unit-core intersections, not the bounding span across long linkers.
    A large rejected model cannot erase a smaller supported explanation.
    """
    tiers = {'high_confidence': 2, 'structure_supported': 1, 'review': 0}
    def geometry(call):
        units, _ = evidence_units(call)
        spans = merge_intervals((u['start'], u['end']) for u in units)
        return spans, sum(b-a for a,b in spans)
    def information(call):
        metrics = call.get('validation', {}).get('metrics', {})
        if 'selection_information_units' in metrics:
            return metrics['selection_information_units'] * metrics.get('mean_wc_fraction', 1)
        return len(call.get('validation', {}).get('box_model', {}).get('guide_units') or call['units'])
    boundary_config = configuration(boundary_config)
    adjusted = {id(c): annotate_lengths(c, information(c), boundary_config) for c in calls}
    ranking_tiers = {id(c): tiers.get(c.get('confidence_tier'), 0) for c in calls}
    # An independently revalidated exact-member extension can retain the
    # competition priority of its unchanged anchor. This never promotes its
    # reported confidence tier, nor allows a changed strand/register to win.
    def registers(call, anchors_only=False):
        return {tuple(u['segments'][n]['start'] for n in ('C1','D1','C2','D2'))
                for u in call['units'] if not anchors_only or u.get('evidence', {}).get('family_recovery_anchor')}
    stem_registers = {id(c): registers(c) for c in calls if c['architecture'] == 'stem'
                      and all(all(n in u.get('segments', {}) for n in ('C1','D1','C2','D2')) for u in c['units'])}
    def represented_members(call):
        units, source = evidence_units(call)
        model = call.get('validation', {}).get('box_model', {})
        strand = model.get('strand', call.get('strand', '.')) if source.startswith('validation.') else call.get('strand', '.')
        if not all(all(n in u.get('segments', {}) for n in ('C1','D1','C2','D2')) for u in units):
            return set()
        return {(strand, tuple((n,u['segments'][n]['start'],u['segments'][n]['end'])
                               for n in ('C1','D1','C2','D2'))) for u in units}
    family_members = {id(c): represented_members(c) for c in calls
                      if c.get('competition_scope') == 'gapped_family'}
    for call in calls:
        if (call.get('evidence', {}).get('grouping_method') != 'supported_anchor_with_revalidated_exact_members'
                or not ranking_tiers[id(call)]):
            continue
        anchors = registers(call, anchors_only=True)
        for other in calls:
            if (other['architecture'] == 'stem' and other.get('strand') == call.get('strand')
                    and stem_registers.get(id(other)) == anchors):
                ranking_tiers[id(call)] = max(ranking_tiers[id(call)], tiers.get(other.get('confidence_tier'), 0))
        call['selection_context'] = 'unchanged anchor priority; added exact members jointly revalidated; reported tier unchanged'
    selected = []
    geometries = {}
    base_key = lambda c: (-ranking_tiers[id(c)],
                         -information(c), -c['score'], c['start'], c['end'])
    prior_key = lambda c: (-ranking_tiers[id(c)],
                          -adjusted[id(c)], -c['score'], c['start'], c['end'])
    ranked = sorted(calls, key=prior_key if boundary_config['prior_scope']=='global' else base_key)
    if boundary_config['prior_scope']=='same_strand' and boundary_config['spacer_prior_weight']:
        # Only reorder comparable interpretations within their original rank
        # slots. Length preference must not directly rank one strand over the
        # other, or promote a different locus/short island into the anchor slot.
        visited=set()
        for i,anchor in enumerate(list(ranked)):
            if i in visited or anchor['architecture']!='stem':continue
            spans,size=geometry(anchor)
            indices=[i]
            for j in range(i+1,len(ranked)):
                other=ranked[j]
                if j in visited or (other['architecture'],other.get('strand'),other.get('confidence_tier')) != (
                        'stem',anchor.get('strand'),anchor.get('confidence_tier')):continue
                other_spans,other_size=geometry(other)
                if min(size,other_size) and intersection_length(spans,other_spans)>=.8*max(size,other_size):
                    indices.append(j)
            alternatives=sorted((ranked[j] for j in indices),key=prior_key)
            for j,alternative in zip(indices,alternatives):ranked[j]=alternative
            visited.update(indices)
    for call in ranked:
        spans, size = geometry(call)
        competing = None
        for other in selected:
            if call['architecture'] != other['architecture']:
                continue
            if call.get('competition_scope') == 'gapped_family':
                # A partially overlapping family can carry unique distant
                # members. Accumulated information is not a reason to erase
                # those members. Only exact same-direction four-box member
                # containment establishes redundancy of a whole family model.
                represented = family_members[id(call)]
                if represented and represented <= family_members[id(other)]:
                    competing = other
                    break
                continue
            other_spans, other_size = geometries[id(other)]
            if min(size, other_size) and intersection_length(spans, other_spans) > .5 * min(size, other_size):
                competing = other
                break
        if competing is None:
            selected.append(call)
            geometries[id(call)] = spans, size
        else:
            record_competitor(competing, call)
            competing.setdefault('alternative_candidates', []).append({
                'start': call['start'], 'end': call['end'], 'strand': call.get('strand', '.'),
                'confidence_tier': call.get('confidence_tier', 'not_assessed'),
                'confidence_tier_scope': 'selection_time',
                'selection_tier': call.get('confidence_tier', 'not_assessed'),
                'reasons': call.get('confidence_reasons', []),
                'unit_count': len(call['units']), 'selection': ('all_same_direction_four_box_members_represented'
                    if call.get('competition_scope') == 'gapped_family' else 'same-architecture core overlap after validation')})
            # A strong local stem model may supersede an overextended proposal.
            # Keep its unsupported peripheral members reviewable without adding
            # them to the supported array or allowing them to inherit its tier.
            if (call['architecture'] == 'stem' and call.get('confidence_tier') == 'review'
                    and competing.get('confidence_tier') in ('high_confidence', 'structure_supported')):
                model_units = call.get('validation', {}).get('box_model', {}).get('units') or call['units']
                for unit in model_units:
                    member = unit.get('evidence', {}).get('local_family_support', {})
                    if member.get('status') != 'review':
                        continue
                    overlap = intersection_length([(unit['start'], unit['end'])], geometries[id(competing)][0])
                    if overlap >= .5 * (unit['end'] - unit['start']):
                        continue
                    saved = competing.setdefault('review_member_candidates', [])
                    strand = call.get('strand', '.')
                    if any((u['start'], u['end'], u['strand']) == (unit['start'], unit['end'], strand) for u in saved):
                        continue
                    saved.append(dict(deepcopy(unit), strand=strand,
                                      proposal_interval={'start': call['start'], 'end': call['end']},
                                      interpretation='peripheral member requires review;excluded from supported unit count'))
    return sorted(selected, key=lambda c: (c['start'], c['end'], c['architecture']))


def recover_supported_remainders(calls, sequence):
    """Revalidate peripheral subarrays before a high-tier island wins selection.

    A broad supported model is not evidence that arbitrary subsets are valid.
    Each contiguous remainder must independently pass the existing validator.
    """
    recovered = []
    high = [c for c in calls if c.get('confidence_tier') == 'high_confidence']
    for call in calls:
        if call.get('confidence_tier') != 'structure_supported':
            continue
        blockers = []
        for other in high:
            if other['architecture'] != call['architecture']:
                continue
            model = other['validation'].get('box_model', {})
            units = model.get('guide_units') or model.get('units') or other['units']
            blockers.extend((u['start'], u['end']) for u in units)
        blockers = merge_intervals(blockers)
        mask = [intersection_length([(u['start'], u['end'])], blockers)
                >= .5 * (u['end']-u['start']) for u in call['units']]
        if not any(mask):
            continue
        groups = []
        for i, blocked in enumerate(mask):
            if blocked:
                continue
            if groups and groups[-1][-1] == i-1:
                groups[-1].append(i)
            else:
                groups.append([i])
        for group in groups:
            if len(group) < 2:
                continue
            subset = deepcopy(call)
            subset['units'] = [deepcopy(call['units'][i]) for i in group]
            subset['start'] = min(u['start'] for u in subset['units'])
            subset['end'] = max(u['end'] for u in subset['units'])
            subset['sequence_forward'] = sequence[subset['start']:subset['end']]
            subset['recovery'] = {'method': 'independently_revalidated_peripheral_subarray',
                                  'parent_start': call['start'], 'parent_end': call['end']}
            validate_structure(subset, sequence)
            if not subset['validation'].get('structure_supported'):
                continue
            _update_cds_distances(subset)
            assess(subset)
            annotate_coding_context([subset], sequence)
            assign_confidence(subset, for_selection=True)
            recovered.append(subset)
    return calls + recovered


def geometry_signature(call):
    # Review units are exported unchanged; a hidden validation interpretation
    # cannot suppress an independently visible unit with different geometry.
    units, origin = ((call['units'], 'exported_review_units') if call.get('confidence_tier') == 'review'
                     else evidence_units(call))
    strand = (call.get('validation', {}).get('box_model', {}).get('strand', call.get('strand', '.'))
              if origin.startswith('validation.') else call.get('strand', '.'))
    def parts(unit):
        return (unit.get('segments') or {name: part for name, part in unit.items()
                if isinstance(part, dict) and 'start' in part and 'end' in part and 'sequence' in part})
    return (call['architecture'], strand,
            tuple((u['start'], u['end'], tuple(sorted(
                (name, part['start'], part['end']) for name, part in parts(u).items()
                if isinstance(part, dict) and 'start' in part and 'end' in part))) for u in units))


def merge_alternatives(selected, retained):
    result = list(selected)
    seen = {geometry_signature(call) for call in result}
    for call in retained:
        assign_confidence(call)
        signature = geometry_signature(call)
        if signature in seen:
            continue
        seen.add(signature)
        call.update(hypothesis_scope='alternative_model',
            confidence_tier_scope='independently_assessed_model',
            recovery_route='retained_preselection',
            interpretation='Competing sequence-derived model; its evidence tier does not resolve alternative architectures, phases or boundaries.')
        result.append(call)
    # The validator can propose a real box partition while leaving the model
    # at review. Export that interpretation explicitly, alongside its original
    # discovery geometry, so units.tsv and FASTA contain the recovered members.
    for original in selected + retained:
        if original.get('confidence_tier') != 'review':
            continue
        if not original.get('validation', {}).get('box_model', {}).get('units'):
            continue
        call = refined_output(original)
        signature = geometry_signature(call)
        if signature in seen:
            continue
        seen.add(signature)
        call.update(model_kind='review_box_model_alternative',
            hypothesis_scope='alternative_model',
            confidence_tier_scope='independently_assessed_model',
            recovery_route='retained_review_box_model',
            interpretation='Explicit alternative box partition from an unresolved review model; no confidence promotion.')
        _update_cds_distances(call)
        context = call['cds_context']
        call['context_status'] = ('not_supplied' if not context else 'near_supplied_cds'
                                  if context[0]['distance_nt'] <= 5000 else 'distant_from_supplied_cds')
        region = call['search_region']
        call['touches_search_boundary'] = call['start'] <= region['start'] or call['end'] >= region['end']
        result.append(call)
    return result


def _update_cds_distances(call):
    for annotation in call['cds_context']:
        annotation['distance_nt'] = max(annotation['start'] - call['end'], call['start'] - annotation['end'], 0)
        annotation['overlap_nt'] = max(0, min(annotation['end'], call['end']) - max(annotation['start'], call['start']))
    call['cds_context'].sort(key=lambda a: a['distance_nt'])


def _detach_parts(value):
    """Give each segment its own mutable annotation, including aliased discovery parts."""
    if isinstance(value, dict):
        return {key: _detach_parts(part) for key, part in value.items()}
    if isinstance(value, list):
        return [_detach_parts(part) for part in value]
    return deepcopy(value)


def scan_record(source, record_id, sequence, annotations):
    """Generate the complete pool of SL candidates submitted to M1."""
    options = dict(DEFAULT_CONFIG, _expanded_boxed_discovery=True)
    results = []
    for raw in scan_stem(sequence, options, keep_competing=True):
        validate_structure(raw, sequence)
        call = _detach_parts(raw)
        call.update(source_file=source, fasta_id=record_id,
                    coordinate_system="0-based half-open",
                    sequence_forward=sequence[call["start"]:call["end"]],
                    search_region={"start": 0, "end": len(sequence)},
                    interpretation="sequence-supported TIGR candidate; function untested",
                    cds_context=[dict(annotation) for annotation in annotations])
        _update_cds_distances(call)
        call["touches_search_boundary"] = call["start"] <= 0 or call["end"] >= len(sequence)
        results.append(assess(call))

    results.sort(key=lambda call: (call["start"], call["end"], call["architecture"]))
    annotate_coding_context(results, sequence)
    for call in results:
        assign_confidence(call, for_selection=True)
    candidates = recover_supported_remainders(results, sequence)
    retained = deepcopy(candidates)
    physical_block_gap = DEFAULT_CONFIG.get("locus_gap", 800)
    results = select_validated_candidates(candidates, physical_block_gap=physical_block_gap)
    results = consolidate_selected_stems(results, sequence, dict(DEFAULT_CONFIG))
    merged = [call for call in results if call.get("family_consolidated")]
    for call in merged:
        validate_structure(call, sequence)
        _update_cds_distances(call)
        call["touches_search_boundary"] = call["start"] <= 0 or call["end"] >= len(sequence)
        assess(call)
    annotate_coding_context(merged, sequence)
    for call in results:
        if "boundary_evidence" not in call:
            # Newly consolidated families did not compete in the boundary ranking.
            annotate_lengths(call, 0.0, configuration())
            call["boundary_evidence"]["selection"]["scope"] = "consolidated output;not ranked by this prior"
        assign_confidence(call)
    results = merge_alternatives(results, retained)
    annotate_competition_scopes(results, physical_block_gap)
    return results
