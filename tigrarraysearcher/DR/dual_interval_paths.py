"""Research supplement: local interval chains with both guide phases retained.

The six-rule position-first traversal is adapted from TIGRFinder, commit
2f0c3a7, tigrfinder/dual_repeat.py (Copyright 2026 Lawrence Y Long, MIT).
The upstream copyright notice and MIT terms are in the root LICENSE. Its fixed motif
list, one-family selection, phase selection and overlap removal are NOT used.
Motifs/spacing come only from families already learned within this input.
The independent native unique-best strategy is retained as another hypothesis.

Each model is one actual monotone chain, never a union of disconnected blocks.
These are review hypotheses, not evidence of transcription or functional guides.
The supplement_from_existing adapter preserves its supplied prefix unchanged.
"""
from tigrarraysearcher.record_copy import clone_record as deepcopy
from functools import lru_cache

from ..nucleotides import DNA_COMPLEMENT
from tigrarraysearcher.DR import dual_interval_discovery as interval


UPSTREAM_STRATEGY = 'TIGRFinder_MIT_six_rule_position_first_adapted'
NATIVE_STRATEGY = 'TIGR_AS_unique_best_ambiguity_stop'


def _exact_chains(sequence, c, d, spacer, gap):
    """All exact fixed-width connected components, including singletons."""
    starts = set()
    start = sequence.find(c)
    while start >= 0:
        end = start + spacer + 5
        if end <= len(sequence) and sequence[end - 2:end] == d:
            starts.add(start)
        start = sequence.find(c, start + 1)
    step = spacer + 5 + gap
    for start in sorted(starts):
        if start - step in starts:
            continue
        chain = []
        while start in starts:
            chain.append(interval._interval(sequence, start, spacer))
            start += step
        yield chain


def _match_rule(sequence, pos, c, d, spacer, rule, alphabet):
    """Return the first interval matching the given box alphabet and six-rule order."""
    width = spacer + 5
    if rule in (1, 3):
        attempts = ((pos, width),)
    elif rule in (2, 4):
        if pos + width + 1 > len(sequence):
            return None
        attempts = ((pos, width), (pos + 1, width))
    else:
        attempts = tuple((pos, s + 5) for s in (spacer - 1, spacer, spacer + 1)
                         if interval.DEFAULTS['spacer_min'] <= s <= interval.DEFAULTS['spacer_max'])
    mismatch_limit = 0 if rule in (1, 2, 5) else 1
    for start, length in attempts:
        end = start + length
        if not 0 <= start < end <= len(sequence):
            continue
        observed_c, observed_d = sequence[start:start + 3], sequence[end - 2:end]
        if not alphabet.issuperset(observed_c + observed_d):
            continue
        cm = sum(a != b for a, b in zip(observed_c, c))
        dm = sum(a != b for a, b in zip(observed_d, d))
        if cm > mismatch_limit or dm > mismatch_limit:
            continue
        return start, length - 5, cm, dm
    return None


_KNOWN_BOX_BASES = frozenset('ACGT')


def _try_rule(sequence, pos, c, d, spacer, rule):
    match = _match_rule(sequence, pos, c, d, spacer, rule, _KNOWN_BOX_BASES)
    if match is None:
        return None
    start, spacer_length, cm, dm = match
    item = interval._interval(sequence, start, spacer_length)
    item['extension'] = dict(C_mismatches=cm, D_mismatches=dm, rule=rule,
                             discovery=UPSTREAM_STRATEGY)
    return item


def _upstream_stepper(sequence, c, d, spacer, gap):
    """Memoize deterministic endpoint choices; no path or candidate top-K."""
    allowed_gaps = {g for g in (gap, gap + 1)
                    if interval.DEFAULTS['connector_min'] <= g <= interval.DEFAULTS['connector_max']}
    reach = spacer + 6 + max(allowed_gaps)
    widths={s+5 for s in (spacer-1,spacer,spacer+1)
            if interval.DEFAULTS['spacer_min']<=s<=interval.DEFAULTS['spacer_max']}
    widths.add(spacer+5)
    # A rule's interval starts at pos or pos+1. Only positions from which
    # some such interval can have an allowed gap can ever be returned. Keep
    # their original ascending order and evaluate every rule unchanged there.
    left_offsets=sorted({-g-w-shift for g in allowed_gaps for w in widths for shift in (0,1)})
    right_offsets=sorted({g-shift for g in allowed_gaps for shift in (0,1)})

    @lru_cache(maxsize=None)
    def step(side, endpoint):
        if side=='left':
            positions=(endpoint+offset for offset in left_offsets if max(0,endpoint-reach)<=endpoint+offset<endpoint)
        else:
            positions=(endpoint+offset for offset in right_offsets if endpoint+1<=endpoint+offset<=endpoint+reach)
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


def _upstream_extend(seed, step):
    """Upstream-first traversal; every added interval is outside the chain."""
    chain = deepcopy(seed)
    while True:
        item = step('left', chain[0]['start'])
        if item is None:
            break
        chain.insert(0, deepcopy(item))
    while True:
        item = step('right', chain[-1]['end'])
        if item is None:
            break
        chain.append(deepcopy(item))
    return chain


def supplement_from_existing(sequence, original):
    """Append local path models to frozen v4 hypotheses without changing them."""
    sequence = sequence.upper().replace('U', 'T')
    length = len(sequence)
    families = {(m['strand'], m['evidence']['C_consensus'], m['evidence']['D_consensus'],
                 m['evidence']['spacer_seed_length'], m['evidence']['connector_seed_length'])
                for m in original}
    extra = []
    for strand, c, d, spacer, gap in sorted(families):
        seq = sequence if strand == '+' else sequence.translate(DNA_COMPLEMENT)[::-1]
        step = _upstream_stepper(seq, c, d, spacer, gap)
        paths = {}
        for seed in _exact_chains(seq, c, d, spacer, gap):
            strategies = [
                (UPSTREAM_STRATEGY, _upstream_extend(seed, step), []),
            ]
            native, ambiguities = interval._extend(seq, seed, c, d, spacer, gap, interval.DEFAULTS)
            strategies.append((NATIVE_STRATEGY, native, ambiguities))
            for strategy, chain, ambiguous in strategies:
                if len(chain) < 2:
                    continue  # An exact singleton is an anchor, not a guide.
                signature = tuple((node['start'], node['end']) for node in chain)
                trace = dict(strategy=strategy, seed_interval_coordinates_oriented0=
                             [[node['start'], node['end']] for node in seed],
                             extension_ambiguities_oriented0=ambiguous)
                if signature not in paths:
                    paths[signature] = (chain, [])
                paths[signature][1].append(trace)
        for signature in sorted(paths):
            chain, traces = paths[signature]
            provenance = dict(seed_interval_count=None, variant_extension=True,
                extension_ambiguities=[], local_path_strategies=sorted({t['strategy'] for t in traces}),
                path_seed_provenance=traces, learned_within_same_input=True, reference_labels_used=False,
                upstream_algorithm_attribution=dict(project='TIGRFinder', commit='2f0c3a7',
                    source='tigrfinder/dual_repeat.py', license='MIT', copyright='2026 Lawrence Y Long'),
                transcriptional_continuity='unresolved',
                assembly_scope='one contiguous interval chain; no distant-family union',
                phase_policy='both phases independently retained',
                path_selection='two deterministic strategies from every exact seed component; not exhaustive paths')
            for model in interval._models(seq, chain, c, d, spacer, gap, provenance):
                model['model_kind'] = 'local_interval_chain'
                model['evidence']['discovery_route'] = 'input_learned_local_interval_path'
                if strand == '-':
                    interval._reverse(model, length)
                    model['evidence']['interval_coordinates0'] = [[length - b, length - a]
                        for a, b in model['evidence']['interval_coordinates0']]
                model['strand'] = strand
                extra.append(model)
    return original + extra
