"""Construct strand-aware DR intervals, extend chains and assign paired guide roles."""
from collections import Counter
from tigrarraysearcher.record_copy import clone_record as deepcopy

DEFAULTS = dict(spacer_min=6, spacer_max=14, connector_min=2, connector_max=10)


def _part(seq, a, b):
    return dict(start=a, end=b, sequence=seq[a:b])


def _interval(seq, start, spacer):
    end = start + spacer + 5
    return dict(start=start, end=end, C=_part(seq, start, start+3),
                spacer=_part(seq, start+3, end-2), D=_part(seq, end-2, end))


def _extend(seq, chain, c, d, spacer, gap, cfg):
    """Locally learned defects only. Stop rather than choose tied boundaries."""
    result = deepcopy(chain)
    ambiguities = []
    for side in ('left', 'right'):
        while True:
            endpoint = result[0]['start'] if side == 'left' else result[-1]['end']
            matches = {}
            for actual_gap in range(max(cfg['connector_min'], gap-1),
                                    min(cfg['connector_max'], gap+1)+1):
                for actual_spacer in range(max(cfg['spacer_min'], spacer-1),
                                           min(cfg['spacer_max'], spacer+1)+1):
                    width = actual_spacer+5
                    start = endpoint-actual_gap-width if side == 'left' else endpoint+actual_gap
                    end = start+width
                    if not 0 <= start < end <= len(seq):
                        continue
                    observed = seq[start:start+3]+seq[end-2:end]
                    if set(observed)-set('ACGT'):
                        continue
                    cm = sum(a != b for a, b in zip(observed[:3], c))
                    dm = sum(a != b for a, b in zip(observed[3:], d))
                    if cm > 1 or dm > 1:
                        continue
                    rank = (cm+dm, abs(actual_spacer-spacer), abs(actual_gap-gap))
                    matches[(start, end)] = (rank, actual_spacer, cm, dm)
            if not matches:
                break
            best_rank = min(item[0] for item in matches.values())
            best = [(coords, item) for coords, item in matches.items() if item[0] == best_rank]
            if len(best) != 1:
                ambiguities.append(dict(side=side, alternatives=[list(p) for p, _ in best]))
                break
            (start, end), (_, actual_spacer, cm, dm) = best[0]
            item = _interval(seq, start, actual_spacer)
            item['extension'] = dict(C_mismatches=cm, D_mismatches=dm,
                                     discovery='unique_local_interval_extension')
            if side == 'left':
                result.insert(0, item)
            else:
                result.append(item)
    return result, ambiguities


def _models(seq, chain, c, d, spacer, gap, provenance):
    """Keep both edge/loop phases; split only observed connecting DNA once."""
    connectors = [seq[a['end']:b['start']] for a, b in zip(chain, chain[1:])]
    for phase in (0, 1):
        # Connections between paired guides have the opposite parity to loops.
        edge_strings = [s for i, s in enumerate(connectors) if i % 2 != phase]
        counts = Counter(edge_strings)
        consensus = max(counts, key=lambda x: (counts[x], x)) if counts else None
        units = []
        for i in range(phase, len(chain)-1, 2):
            a, b = chain[i:i+2]
            left, right = a['start'], b['end']
            terminal_evidence = []
            if i:
                previous_end = chain[i-1]['end']
                left = previous_end+(a['start']-previous_end)//2
            elif consensus and left >= len(consensus) and seq[left-len(consensus):left] == consensus:
                left -= len(consensus)-len(consensus)//2
                terminal_evidence.append('left_observed_exact_learned_connector')
            if i+2 < len(chain):
                right += (chain[i+2]['start']-right)//2
            elif consensus and seq[right:right+len(consensus)] == consensus:
                right += len(consensus)//2
                terminal_evidence.append('right_observed_exact_learned_connector')
            parts = dict(left_edge=_part(seq, left, a['start']), C1=a['C'],
                         spacer1=a['spacer'], D1=a['D'],
                         connection2=_part(seq, a['end'], b['start']), C2=b['C'],
                         spacer2=b['spacer'], D2=b['D'], right_edge=_part(seq, b['end'], right))
            units.append(dict(start=left, end=right, sequence=seq[left:right], segments=parts,
                guide_core=_part(seq, a['start'], b['end']),
                evidence=dict(intervals_exact=not(a.get('extension') or b.get('extension')),
                              terminal_evidence=terminal_evidence,
                              interval_variant_evidence=[a.get('extension'), b.get('extension')])))
        if not units:
            continue
        yield deepcopy(dict(architecture='dual', strand='+', start=units[0]['start'], end=units[-1]['end'],
            units=units, score=0.0, confidence_tier='review',
            validation=dict(eligible=False, structure_supported=False,
                            reasons=['independent_interval_hypothesis_not_validated'], box_model={}),
            evidence=dict(discovery_route='input_learned_complete_interval_chain',
                          C_consensus=c, D_consensus=d, spacer_seed_length=spacer,
                          connector_seed_length=gap, phase=phase,
                          interval_count=len(chain), interval_coordinates0=[[x['start'],x['end']] for x in chain],
                          connector_sequences=connectors, **provenance),
            interpretation='research candidate; alternative phase retained; no functional or support claim'))


def _reverse(value, length):
    if isinstance(value, dict):
        if 'start' in value and 'end' in value:
            value['start'], value['end'] = length-value['end'], length-value['start']
        for child in value.values():
            if isinstance(child, (dict, list)):
                _reverse(child, length)
    elif isinstance(value, list):
        for child in value:
            if isinstance(child, (dict, list)):
                _reverse(child, length)
