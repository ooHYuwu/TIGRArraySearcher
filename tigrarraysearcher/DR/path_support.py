"""DNA-only admission by local complete-unit paths and within-array profiles.

This module uses only the Python standard library. No reference ID, coordinate,
annotation, learned label, or external file is read at inference. The finite
mechanism choice was selected on development data; it is not independently
validated biological precision or Evo-PIN inference.
"""
from collections import Counter
from tigrarraysearcher.record_copy import clone_record as deepcopy
from tigrarraysearcher.nucleotides import UPPERCASE_DNA_COMPLEMENT as COMPLEMENT, shannon_entropy as entropy

DEFAULT_CONFIG = {
    'version': 'dual_local_complete_unit_path_v3',
    'local_core_gap': 10,
    'minimum_path_members': 2,
    'two_member_path_requires_exact_boxes': True,
    'profile_length_frequency': .1,
    'rescue_max_box_mismatches': 1,
    'rescue_max_loop_hamming': 1,
    'minimum_array_members': 4,
    'minimum_spacer_distinct': 3,
    'subarray_gap': 800,
}


def _configuration(config):
    result = dict(DEFAULT_CONFIG if config is None else config)
    if result != DEFAULT_CONFIG:
        raise ValueError('Unsupported local path configuration: use the frozen V3 configuration')
    return result


def _units(call):
    result = []
    cbox, dbox = call['C_consensus'], call['D_consensus']
    for i, unit in enumerate(call['units']):
        segments = unit['segments']
        mismatch = 0
        for role in ('C1', 'D1', 'C2', 'D2'):
            observed = segments[role]['sequence']
            expected = cbox if role.startswith('C') else dbox
            mismatch += sum(a != b for a, b in zip(observed, expected)) + abs(len(observed) - len(expected))
        result.append(dict(index=i, start=unit['start'], end=unit['end'],
                           core_start=unit['guide_core']['start'], core_end=unit['guide_core']['end'],
                           box_mismatch=mismatch, s1=segments['spacer1']['sequence'],
                           s2=segments['spacer2']['sequence'], loop=segments['connection2']['sequence']))
    result.sort(key=lambda u: (u['core_start'], u['core_end']))
    if any(a['core_end'] > b['core_start'] for a, b in zip(result, result[1:])):
        raise ValueError('Local path refinement requires nonoverlapping member cores')
    return result


def _blocks(units, gap):
    result = []
    for unit in units:
        if not result or unit['core_start'] - result[-1][-1]['core_end'] > gap:
            result.append([])
        result[-1].append(unit)
    return result


def choose_members(call, config=None):
    """Return original member indices and explicit, DNA-only admission evidence."""
    cfg = _configuration(config)
    units = _units(call)
    paths = _blocks(units, cfg['local_core_gap'])
    supported_paths = [p for p in paths if len(p) >= cfg['minimum_path_members'] and
                       (len(p) > 2 or any(u['box_mismatch'] == 0 for u in p))]
    supported = [u for path in supported_paths for u in path]
    reasons = {u['index']: 'local_complete_unit_path' for u in supported}
    counts = {role: Counter(len(u[role]) for u in supported) for role in ('s1', 's2', 'loop')}
    common_lengths = {role: sorted(length for length, count in cc.items()
                                  if count >= max(1, cfg['profile_length_frequency'] * len(supported)))
                      for role, cc in counts.items()}
    loops = sorted({u['loop'] for u in supported if u['box_mismatch'] <= cfg['rescue_max_box_mismatches']})
    for unit in units:
        if unit['index'] in reasons or not supported:
            continue
        shape = all(len(unit[role]) in common_lengths[role] for role in common_lengths)
        loop_match = any(len(loop) == len(unit['loop']) and
                         sum(a != b for a, b in zip(loop, unit['loop'])) <= cfg['rescue_max_loop_hamming']
                         for loop in loops)
        if unit['box_mismatch'] <= cfg['rescue_max_box_mismatches'] and shape and loop_match:
            reasons[unit['index']] = 'within_array_role_profile_rescue'
    retained = [u for u in units if u['index'] in reasons]
    passes = (len(retained) >= cfg['minimum_array_members'] and
              all(len({u[role] for u in retained}) >= cfg['minimum_spacer_distinct'] for role in ('s1', 's2')))
    if not passes:
        retained, reasons = [], {}
    return [u['index'] for u in retained], dict(
        method=cfg['version'], labels_used_at_inference=False,
        local_core_gap_nt=cfg['local_core_gap'],
        two_member_path_requires_exact_boxes=True,
        initial_supported_paths=[[u['index'] for u in path] for path in supported_paths],
        profile_length_counts={role: dict(sorted(cc.items())) for role, cc in counts.items()},
        profile_accepted_lengths=common_lengths, profile_loop_strings=loops,
        member_admission_reasons={str(i): reasons[i] for i in sorted(reasons)},
        rejected_member_indices0=[u['index'] for u in units if u['index'] not in reasons],
        array_survives_fresh_diversity_checks=passes,
        profile_policy='One pass: profile learned from local complete-unit paths only; rescued units do not train or propagate support',
        reference_free_mechanism=True,
    )


def _sequence_profile(strings):
    width = min(map(len, strings)) if strings else 0
    return dict(copies=len(strings), distinct=len(set(strings)),
                distinct_fraction=len(set(strings)) / max(1, len(strings)),
                lengths=sorted({len(s) for s in strings}),
                mean_site_entropy=sum(entropy(''.join(s[j] for s in strings)) for j in range(width)) / max(1, width),
                mean_sequence_entropy=sum(map(entropy, strings)) / max(1, len(strings)))


def refine_calls(sequence, selected_v2_calls, config=None):
    """Refine actual V2 calls; return one flat set of arrays with unchanged units.

    Coordinates are 0-based half-open in the original input DNA. Both strands
    use actual unit cores for undirected local adjacency. Distinct separated
    supported blocks remain in one parent array, with explicit observed gaps.
    """
    cfg = _configuration(config)
    sequence = sequence.upper().replace('U', 'T')
    result = []
    for parent in selected_v2_calls:
        indices, admission = choose_members(parent, cfg)
        if not indices:
            continue
        units = [deepcopy(parent['units'][i]) for i in indices]
        strand = parent['strand']
        start, end = min(u['start'] for u in units), max(u['end'] for u in units)
        if start < 0 or end > len(sequence):
            raise ValueError('Member interval falls outside input DNA')
        def segment(a, b):
            text = sequence[a:b]
            return dict(start=a, end=b, sequence=text if strand == '+' else text.translate(COMPLEMENT)[::-1])
        interruptions = [dict(**segment(a['end'], b['start']), kind='observed_unannotated_gap', inferred_missing_guides=0)
                         for a, b in zip(units, units[1:]) if b['start'] > a['end']]
        old = parent.get('selection_provenance', {})
        source = old.get('source_unit_indices', list(range(len(parent['units']))))
        source_kept = [source[i] for i in indices]
        subarrays = []
        for output_i, (unit, source_i) in enumerate(zip(units, source_kept)):
            core = unit['guide_core']
            if not subarrays or core['start'] - subarrays[-1]['core_end0'] > cfg['subarray_gap']:
                subarrays.append(dict(start=unit['start'], end=unit['end'], core_start0=core['start'], core_end0=core['end'], unit_indices0=[], source_unit_indices0=[]))
            block = subarrays[-1]
            block['end'] = max(block['end'], unit['end'])
            block['core_end0'] = core['end']
            block['unit_indices0'].append(output_i)
            block['source_unit_indices0'].append(source_i)
        actual = _units(dict(parent, units=units))
        gaps = [b['core_start'] - a['core_end'] for a, b in zip(actual, actual[1:])]
        new_evidence = dict(reference_labels_used=False, retained_unit_count=len(units),
                            C_consensus=parent['C_consensus'], D_consensus=parent['D_consensus'],
                            box_mismatch_count=sum(u['box_mismatch'] for u in actual),
                            exact_box_unit_count=sum(u['box_mismatch'] == 0 for u in actual),
                            independent_spacers={role: _sequence_profile([u['segments'][role]['sequence'] for u in units]) for role in ('spacer1', 'spacer2')},
                            observed_core_gaps_nt=gaps, local_block_count=len(subarrays),
                            local_path_admission=admission,
                            fresh_array_checks=dict(minimum_units=len(units) >= cfg['minimum_array_members'],
                                                    spacer1_distinct=len({u['s1'] for u in actual}) >= cfg['minimum_spacer_distinct'],
                                                    spacer2_distinct=len({u['s2'] for u in actual}) >= cfg['minimum_spacer_distinct'],
                                                    actual_neighbor_pair=any(g <= cfg['local_core_gap'] for g in gaps),
                                                    nonoverlapping_cores=all(g >= 0 for g in gaps)))
        reasons = admission['member_admission_reasons']
        provenance = dict(source_model_index=old.get('source_model_index'), source_unit_indices=source_kept,
                          parent_priority=old.get('parent_priority'),
                          priority_basis='V1 upstream array-selection order only; not remaining-array quality and not cross-architecture calibrated',
                          source_v2_unit_indices0=indices,
                          removed_source_unit_indices=sorted(set(old.get('removed_source_unit_indices', [])) | {source[i] for i in admission['rejected_member_indices0']}),
                          local_path_removed_source_unit_indices=[source[i] for i in admission['rejected_member_indices0']],
                          member_admission_reasons=[reasons[str(i)] for i in indices],
                          reference_used_at_inference=False, score_is_probability=False)
        # These earlier scores are explicitly upstream evidence, not recast as
        # a freshly fitted post-trimming quality or a probability.
        for key in ('member_scores_at_admission', 'member_scores_recalculated_in_remaining_context'):
            if key in old:
                provenance['upstream_v2_' + key] = [old[key][i] for i in indices]
        call = dict(architecture='dual', strand=strand, model_kind='final_array_annotation',
                    start=start, end=end, units=units, interruptions=interruptions, subarrays=subarrays,
                    sequence_forward=sequence[start:end], C_consensus=parent['C_consensus'], D_consensus=parent['D_consensus'],
                    evidence=new_evidence, selection_provenance=provenance,
                    annotation_method=cfg['version'])
        if parent.get('array_id'):
            call['array_id'] = parent['array_id']
        result.append(call)
    return result
