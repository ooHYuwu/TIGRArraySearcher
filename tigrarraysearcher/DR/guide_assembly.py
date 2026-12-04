"""Construct nonoverlapping guides from local dual-repeat paths."""
from tigrarraysearcher.record_copy import clone_record as deepcopy

from ..nucleotides import DNA_COMPLEMENT
from tigrarraysearcher.DR.dual_interval_discovery import _part, _reverse


BOX_ROLES = ('C1', 'D1', 'C2', 'D2')
ARRAY_OPEN_COST = 10.0


def _oriented_unit(unit, strand, length):
    value = deepcopy(unit)
    if strand == '-':
        _reverse(value, length)
    return value


def _nodes(sequence, hypotheses):
    """Coalesce spacer/gap modes, retaining distinct complete internal roles."""
    length = len(sequence)
    unique = {}
    for call in hypotheses:
        evidence = call['evidence']
        family = (call['strand'], evidence['C_consensus'], evidence['D_consensus'])
        for unit in call['units']:
            parts = unit['segments']
            if call['strand'] == '-':
                role_key = tuple((name, length - parts[name]['end'], length - parts[name]['start'])
                                 for name in BOX_ROLES)
            else:
                role_key = tuple((name, parts[name]['start'], parts[name]['end'])
                                 for name in BOX_ROLES)
            key = (family, role_key)
            if key not in unique:
                # Coordinate reversal leaves role DNA unchanged. Equivalent
                # occurrences add spacing modes. Copy the first unit once.
                oriented = _oriented_unit(unit, call['strand'], length)
                mismatch = sum(sum(a != b for a, b in zip(parts[name]['sequence'],
                               family[1] if name.startswith('C') else family[2]))
                               for name in BOX_ROLES)
                # Physical core coordinates are used for compatibility on both
                # strands. Unit roles/sequences remain in array orientation.
                core = unit['guide_core']
                unique[key] = dict(family=family, unit=oriented,
                    start=core['start'], end=core['end'],
                    box_mismatches=mismatch, score=10 - 2 * mismatch,
                    modes=set())
            node = unique[key]
            node['modes'].add((evidence['spacer_seed_length'], evidence['connector_seed_length']))
    for node in unique.values():
        # Short edge alternatives are reconstruction conventions, not rank
        # evidence. Repartition observed inter-guide DNA only after selection.
        node['tie_key'] = (node['unit']['guide_core']['sequence'],
            tuple(node['unit']['segments'][role]['sequence'] for role in BOX_ROLES),
            node['family'][1:])
    return sorted(unique.values(), key=lambda n: (n['end'], n['start'], n['tie_key'], n['family']))


def _materialize(sequence, selected, *, copy_units=True):
    length = len(sequence)
    family = selected[0]['family']
    strand, c, d = family
    assert all(n['family'] == family for n in selected)
    # Work in array orientation when partitioning edges and recording gaps.
    selected = selected if strand == '+' else selected[::-1]
    seq = sequence if strand == '+' else sequence.translate(DNA_COMPLEMENT)[::-1]
    # Callers owning fresh oriented units can transfer them. Reused DAG nodes
    # retain the default copy so edge repartitioning never mutates hypotheses.
    units = [deepcopy(n['unit']) if copy_units else n['unit'] for n in selected]
    interruptions = []
    for i, (left, right) in enumerate(zip(units, units[1:])):
        le = left['guide_core']['end']; rs = right['guide_core']['start']
        gap = rs - le
        normal = max(selected[i]['normal_connector'], selected[i+1]['normal_connector'])
        if gap <= normal:
            middle = le + gap // 2
            left['segments']['right_edge'] = _part(seq, le, middle)
            right['segments']['left_edge'] = _part(seq, middle, rs)
        else:
            # Preserve bounded observed edge flanks and show all remaining DNA
            # explicitly as an interruption, never stretch it into a guide.
            lext = min(len(left['segments']['right_edge']['sequence']), gap // 2)
            rext = min(len(right['segments']['left_edge']['sequence']), gap - lext)
            left['segments']['right_edge'] = _part(seq, le, le+lext)
            right['segments']['left_edge'] = _part(seq, rs-rext, rs)
            interruptions.append(dict(_part(seq, le+lext, rs-rext),
                kind='observed_interruption', inferred_missing_guides=0,
                biological_continuity='unresolved'))
    for unit in units:
        parts = unit['segments']
        a, b = parts['left_edge']['start'], parts['right_edge']['end']
        unit.update(start=a, end=b, sequence=seq[a:b])
        unit.setdefault('evidence', {}).update(assembly_selected=True,
            phase_scope='guide-specific roles; complete intervals never reused',
            edge_policy='repartition only selected neighboring guide flanks')
    call = dict(architecture='dual', strand=strand, model_kind='assembled_local_array',
        start=units[0]['start'], end=units[-1]['end'], units=units,
        interruptions=interruptions, confidence_tier='review',
        evidence=dict(C_consensus=c, D_consensus=d,
            learned_spacing_modes=sorted({mode for n in selected for mode in n['modes']}),
            box_mismatch_count=sum(n['box_mismatches'] for n in selected),
            phase_policy='global nonoverlapping complete-guide selection; skipped intervals allowed',
            assembly_selection='sequence-only exact DAG objective; one selected solution',
            reference_labels_used=False, biological_continuity='unresolved',
            array_open_cost=ARRAY_OPEN_COST),
        interpretation='Development assembly; uncalibrated ranking; no transcription or functional claim')
    if strand == '-':
        _reverse(call, length)
    return call
