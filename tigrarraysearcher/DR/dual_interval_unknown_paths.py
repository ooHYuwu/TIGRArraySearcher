"""Additional local paths retaining observed unknown box bases as mismatches.

The position-first six-rule traversal is adapted from TIGRFinder commit 2f0c3a7,
tigrfinder/dual_repeat.py, Copyright 2026 Lawrence Y Long, MIT. The notice is
included in the root LICENSE. Its motif list and annotation IDs are
not used. Families require the unchanged exact ACGT sequence-only seed learner.

Every prior v8 hypothesis remains an unchanged prefix. Added hypotheses are
actual contiguous interval chains containing an observed IUPAC box symbol.
Each such symbol consumes one mismatch; it is never resolved or exact support.
"""
from functools import lru_cache

from ..nucleotides import DNA_COMPLEMENT
from tigrarraysearcher.DR import dual_interval_discovery as interval
from tigrarraysearcher.DR import dual_interval_paths as paths
from tigrarraysearcher.DR import dual_interval_path_api as original_api


UNKNOWN_STRATEGY = 'TIGRFinder_MIT_six_rule_observed_unknown_mismatch_adapted'
IUPAC = frozenset('ACGTRYSWKMBDHVN')


def _try_rule(sequence, pos, c, d, spacer, rule):
    match = paths._match_rule(sequence, pos, c, d, spacer, rule, IUPAC)
    if match is None:
        return None
    start, spacer_length, cm, dm = match
    item = interval._interval(sequence, start, spacer_length)
    item['extension'] = dict(
        C_mismatches=cm, D_mismatches=dm, rule=rule,
        C_unknown_count=sum(b not in 'ACGT' for b in item['C']['sequence']),
        D_unknown_count=sum(b not in 'ACGT' for b in item['D']['sequence']),
        unknown_is_exact_match=False, unknown_base_resolved=False,
        discovery=UNKNOWN_STRATEGY)
    return item


def _stepper(sequence, c, d, spacer, gap):
    allowed_gaps = {g for g in (gap, gap + 1)
                    if interval.DEFAULTS['connector_min'] <= g <= interval.DEFAULTS['connector_max']}
    reach = spacer + 6 + max(allowed_gaps)

    @lru_cache(maxsize=None)
    def step(side, endpoint):
        positions = (range(max(0, endpoint - reach), endpoint) if side == 'left'
                     else range(endpoint + 1, endpoint + reach + 1))
        for pos in positions:
            for rule in range(1, 7):
                item = _try_rule(sequence, pos, c, d, spacer, rule)
                if item is None:
                    continue
                actual_gap = endpoint - item['end'] if side == 'left' else item['start'] - endpoint
                if actual_gap in allowed_gaps:
                    return item
        return None
    return step


def _unknown_positions(unit, strand):
    positions = []
    for role in ('C1', 'D1', 'C2', 'D2'):
        part = unit['segments'][role]
        for offset, symbol in enumerate(part['sequence']):
            if symbol in 'ACGT':
                continue
            coordinate = part['start'] + offset if strand == '+' else part['end'] - 1 - offset
            positions.append(dict(role=role, offset0=offset, observed_symbol=symbol,
                                  start=coordinate, end=coordinate + 1))
    return positions


def supplement_from_existing(sequence, original, *, seed_intervals=4):
    """Add unknown-box chain hypotheses; never mutate or reclassify old calls."""
    sequence = sequence.upper().replace('U', 'T')
    if not (set(sequence) & (IUPAC - set('ACGT'))):
        return list(original)
    length = len(sequence)
    seen = {original_api.role_geometry_key(m) for m in original}
    extra = []
    for strand, c, d, spacer, gap in sorted(original_api._learned_family_modes(sequence, seed_intervals=seed_intervals)):
        seq = sequence if strand == '+' else sequence.translate(DNA_COMPLEMENT)[::-1]
        step = _stepper(seq, c, d, spacer, gap)
        chains = {}
        for seed in paths._exact_chains(seq, c, d, spacer, gap):
            chain = paths._upstream_extend(seed, step)
            unknown = sum(b not in 'ACGT' for node in chain
                          for b in node['C']['sequence'] + node['D']['sequence'])
            if len(chain) < 2 or not unknown:
                continue
            signature = tuple((node['start'], node['end']) for node in chain)
            trace = dict(strategy=UNKNOWN_STRATEGY,
                seed_interval_coordinates_oriented0=[[n['start'], n['end']] for n in seed],
                extension_ambiguities_oriented0=[])
            if signature not in chains:
                chains[signature] = (chain, [], unknown)
            chains[signature][1].append(trace)
        for signature in sorted(chains):
            chain, traces, unknown = chains[signature]
            provenance = dict(seed_interval_count=None, variant_extension=True,
                extension_ambiguities=[], local_path_strategies=[UNKNOWN_STRATEGY],
                path_seed_provenance=traces, learned_within_same_input=True, reference_labels_used=False,
                upstream_algorithm_attribution=dict(project='TIGRFinder', commit='2f0c3a7',
                    source='tigrfinder/dual_repeat.py', license='MIT', copyright='2026 Lawrence Y Long'),
                transcriptional_continuity='unresolved',
                assembly_scope='one contiguous interval chain; observed unknown box symbols retained',
                phase_policy='both phases independently retained',
                path_selection='one additional deterministic unknown-aware strategy from every exact seed component; not exhaustive paths',
                interval_box_unknown_count=unknown,
                unknown_policy='each non-ACGT IUPAC box symbol consumes one mismatch; no symbol imputation',
                unknown_base_resolved=False, unknown_is_exact_box_support=False)
            for model in interval._models(seq, chain, c, d, spacer, gap, provenance):
                model['model_kind'] = 'local_interval_chain'
                model['evidence']['discovery_route'] = 'input_learned_local_interval_path_observed_unknown'
                if strand == '-':
                    interval._reverse(model, length)
                    model['evidence']['interval_coordinates0'] = [[length - b, length - a]
                        for a, b in model['evidence']['interval_coordinates0']]
                model['strand'] = strand
                for unit in model['units']:
                    observed = _unknown_positions(unit, strand)
                    unit['evidence'].update(box_unknown_count=len(observed), box_unknown_positions=observed,
                        complete_known_box_sequence=not observed, unknown_base_resolved=False,
                        unknown_is_exact_box_support=False)
                key = original_api.role_geometry_key(model)
                if key not in seen:
                    # As in v8, equivalent models from different learned family
                    # modes keep separate provenance until the integration layer
                    # binds their full metadata during geometric deduplication.
                    extra.append(model)
    return list(original) + extra


def scan_local_paths(sequence, record_id=None, *, seed_intervals=4):
    """Sequence-only entrypoint. No reference, coordinate or ID influences inference."""
    return supplement_from_existing(sequence, original_api.scan_local_paths(sequence, record_id, seed_intervals=seed_intervals), seed_intervals=seed_intervals)


def scan_local_path_pools(sequence, *, local_seed_intervals=3):
    """Preserve four-seed initial calls, including their unknown-box provenance."""
    initial, local = original_api.scan_local_path_pools(sequence, local_seed_intervals=local_seed_intervals)
    # Separate unknown supplements preserve the initial pool's original dedup
    # scope even when an additional three-seed family has equivalent geometry.
    initial = supplement_from_existing(sequence, initial, seed_intervals=4)
    local = supplement_from_existing(sequence, local, seed_intervals=local_seed_intervals)
    return initial, local
