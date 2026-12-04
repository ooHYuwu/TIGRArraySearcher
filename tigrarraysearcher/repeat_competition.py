"""Conservative sequence-based competition with ordinary tandem repeats.

No case identifier, author annotation, gene location or learned sequence is
consulted. A rejection is an alternative ordinary-repeat interpretation,
not a CRISPR classification. All coordinates are 0-based half-open.
"""
from collections import Counter
from functools import lru_cache
import math
from statistics import median

from tigrarraysearcher.nucleotides import UPPERCASE_DNA_COMPLEMENT as COMP

VERSION = 'ordinary_tandem_repeat_competition_v1'
CONFIG = {
    'minimum_units': 4,
    'close_gap_maximum_nt': 3,
    'minimum_close_gap_fraction': .8,
    'minimum_full_core_identity': .9,
    'minimum_full_repeat_spacer_identity': .75,
    'minimum_full_repeat_support_fraction': .8,
    'minimum_half_repeat_identity': .85,
    'minimum_half_repeat_support_fraction': .8,
    'minimum_half_spacer_median_identity': .8,
    'minimum_half_repeat_intervals': 6,
}

@lru_cache(maxsize=8192)
def edit_distance(a, b):
    """Exact unit-cost Levenshtein distance (bit-vector recurrence)."""
    if a == b: return 0
    if not a: return len(b)
    if not b: return len(a)
    if len(a) > len(b): a, b = b, a
    masks = {}
    for i, c in enumerate(a): masks[c] = masks.get(c, 0) | (1 << i)
    pv, mv, score, high = ~0, 0, len(a), 1 << (len(a)-1)
    for c in b:
        eq = masks.get(c, 0)
        xv = eq | mv
        xh = (((eq & pv) + pv) ^ pv) | eq
        ph, mh = mv | ~(xh | pv), pv & xh
        score += bool(ph & high) - bool(mh & high)
        ph, mh = (ph << 1) | 1, mh << 1
        pv, mv = mh | ~(xv | ph), ph & xv
    return score

def profile(values):
    counts = Counter(values)
    medoid = min(counts, key=lambda a: (sum(edit_distance(a,b)*v for b,v in counts.items()), a))
    distances = [edit_distance(medoid,b) for b in values]
    identities = [1-d/max(len(medoid),len(b),1) for b,d in zip(values,distances)]
    return {'medoid':medoid, 'distances':distances, 'identities':identities,
            'median_identity':median(identities), 'distinct_sequences':len(counts)}

def inspect_call(sequence, call):
    """Return rejection decision and auditable observed-DNA evidence.

    `sequence` is the complete forward input record. Inputs/annotations are
    never modified. Conservative abstention covers other architectures,
    insufficient support, ambiguous DNA and gapped/noncompact arrays.
    """
    evidence = {'version':VERSION, 'reject':False, 'reason':None,
                'reference_labels_used':False, 'classification':'ordinary_repeat_competition'}
    if call['architecture'] != 'dual':
        return dict(evidence, applicable=False, abstention='architecture_not_dual')
    units = sorted(call['units'],key=lambda u:(u['start'],u['end']))
    n = len(units)
    if n < CONFIG['minimum_units']:
        return dict(evidence, applicable=False, abstention='insufficient_units')
    gaps = [b['start']-a['end'] for a,b in zip(units,units[1:])]
    close = sum(0 <= g <= CONFIG['close_gap_maximum_nt'] for g in gaps)/len(gaps)
    evidence.update(applicable=True,units=n,unit_gaps_nt=gaps,close_gap_fraction=close)
    if close < CONFIG['minimum_close_gap_fraction']:
        return dict(evidence, abstention='noncompact_array')
    observed = sequence[call['start']:call['end']].upper()
    if any(b not in 'ACGT' for b in observed):
        return dict(evidence, abstention='ambiguous_nucleotides')
    if call['strand']=='-':observed = observed.translate(COMP)[::-1]
    s1 = profile([u['segments']['spacer1']['sequence'] for u in units])
    s2 = profile([u['segments']['spacer2']['sequence'] for u in units])
    evidence.update(spacer1=s1,spacer2=s2)
    full_repeat = False
    half_repeat = False
    if min(s1['median_identity'],s2['median_identity']) >= CONFIG['minimum_full_repeat_spacer_identity']:
        core = profile([u['guide_core']['sequence'] for u in units])
        support = [i+1 for i,(a,b,z) in enumerate(zip(s1['identities'],s2['identities'],core['identities']))
                   if a >= CONFIG['minimum_full_repeat_spacer_identity'] and b >= CONFIG['minimum_full_repeat_spacer_identity']
                   and z >= CONFIG['minimum_full_core_identity']]
        full_repeat = len(support) >= max(CONFIG['minimum_units'], math.ceil(CONFIG['minimum_full_repeat_support_fraction']*n))
        evidence['full_unit_repeat'] = dict(core, supported=full_repeat,
            supporting_units_input_order_1based=support, support_fraction=len(support)/n)
    if min(s1['median_identity'],s2['median_identity']) >= CONFIG['minimum_half_spacer_median_identity']:
        starts = sorted((u['segments'][role]['start']-call['start'] if call['strand']=='+'
                         else call['end']-u['segments'][role]['end'])
                        for u in units for role in ('C1','C2'))
        fragments = [observed[a:b] for a,b in zip(starts,starts[1:])]
        half = profile(fragments)
        support = [i+1 for i,v in enumerate(half['identities']) if v >= CONFIG['minimum_half_repeat_identity']]
        half_repeat = len(support) >= max(CONFIG['minimum_half_repeat_intervals'], math.ceil(CONFIG['minimum_half_repeat_support_fraction']*len(fragments)))
        evidence['half_unit_repeat'] = dict(half, supported=half_repeat,
            observed_fragments=fragments, supporting_intervals_oriented_1based=support,
            support_fraction=len(support)/len(fragments), period_nt=len(half['medoid']))
    reasons = []
    if full_repeat:reasons.append('near_identical_full_units_and_both_spacers')
    if half_repeat:reasons.append('near_identical_observed_half_periods')
    evidence.update(reject=bool(reasons), reason='+'.join(reasons) or None)
    return evidence
