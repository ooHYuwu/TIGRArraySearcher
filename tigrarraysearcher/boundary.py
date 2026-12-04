"""Descriptive boundary evidence and an optional, uncalibrated length prior.

This layer does not validate function, invent alternative coordinates, or remove
noncanonical discoveries. The prior only ranks already-assessed Stem candidates.
"""
from collections import Counter
from tigrarraysearcher.unit_geometry import evidence_units


DEFAULT_CONFIG = {"spacer_prior_weight": 0.0, "prior_scope": "same_strand"}


def configuration(overrides=None):
    return dict(DEFAULT_CONFIG, **(overrides or {}))


def model_units(call):
    return evidence_units(call)[0]


def length_evidence(call):
    distributions = {}
    units = model_units(call)
    for role in ('spacer1', 'spacer2', 'connection2', 'internal', 'left_arm', 'right_arm'):
        lengths = []
        for unit in units:
            part = unit.get('segments', {}).get(role) or unit.get(role)
            if part is not None:
                lengths.append(part['end'] - part['start'])
        if not lengths:
            continue
        counts = Counter(lengths)
        maximum = max(counts.values())
        modes = sorted(n for n, count in counts.items() if count == maximum)
        distributions[role] = dict(n=len(lengths), counts=dict(sorted(counts.items())),
            modes=modes, modal_fraction=maximum/len(lengths), minimum=min(lengths), maximum=max(lengths))
    spacers = [n for role in ('spacer1','spacer2') for n,count in
               distributions.get(role, {}).get('counts', {}).items() for _ in range(count)]
    complete = all(distributions.get(role, {}).get('n', 0)==len(units) for role in ('spacer1','spacer2')) and bool(units)
    return dict(roles=distributions, complete_spacer_annotation=complete,
        spacer_mean_absolute_deviation_from_9=sum(abs(n-9) for n in spacers)/len(spacers) if spacers else None,
        spacer_outside_8_10_fraction=sum(not 8<=n<=10 for n in spacers)/len(spacers) if spacers else None,
        noncanonical_model=any(any(not 8<=n<=10 for n in distributions.get(role, {}).get('modes', []))
                              for role in ('spacer1','spacer2')),
        interpretation='descriptive length evidence;canonical ranges are priors,not biological validity labels')


def annotate_lengths(call, base_information, config):
    evidence = length_evidence(call)
    weight = config['spacer_prior_weight'] if call['architecture']=='stem' else 0.0
    deviation = evidence['spacer_mean_absolute_deviation_from_9']
    factor = 1/(1+weight*deviation) if evidence['complete_spacer_annotation'] else 1.0
    metrics=call.get('validation',{}).get('metrics',{})
    call['boundary_evidence'] = dict(lengths=evidence,
        supporting_metrics={k:metrics[k] for k in (
            'box_core_mean_identity','mean_wc_fraction','mean_wc_gu_fraction',
            'leave_one_distinct_unit_out_box_identity','local_family_review_unit_count',
            'distinct_core_count','unit_box_support_fraction','spacer1','spacer2') if k in metrics},
        selection=dict(base_information=base_information, prior_weight=weight,
                       prior_factor=factor, adjusted_information=base_information*factor,
                       formula='base_information/(1+weight*mean_abs_spacer_length_minus_9)',
                       scope=config['prior_scope'],
                       interpretation='within existing confidence tiers;Stem only;not a probability'),
        competing_segmentations=[], supported_alternative_count=0,
        status='not_assessed', functional_boundary='unresolved',
        search_scope='retained discovery candidates only;absence of alternatives does not establish uniqueness')
    return base_information*factor


def segmentation(call):
    """Minimal complete coordinate model, avoiding nested candidate snapshots."""
    units, source = evidence_units(call)
    model = call.get('validation', {}).get('box_model', {})
    uses_model_strand = source.startswith('validation.') and 'strand' in model
    return dict(strand=model['strand'] if uses_model_strand else call.get('strand', '.'),
        strand_source='validation.box_model.strand' if uses_model_strand else 'call.strand',
        discovery_strand=call.get('discovery_strand', call.get('strand', '.')), unit_source=source,
        units=[dict(start=u['start'], end=u['end'],
        segments={k:dict(start=v['start'],end=v['end']) for k,v in u.get('segments',{}).items()
                  if isinstance(v,dict) and 'start' in v and 'end' in v}) for u in units])


def record_competitor(winner, other):
    first, second = segmentation(winner), segmentation(other)
    if (first['strand'], first['units']) == (second['strand'], second['units']):
        return
    evidence = winner['boundary_evidence']
    snapshot = dict(start=other['start'],end=other['end'],architecture=other['architecture'],
        confidence_tier=other.get('confidence_tier','review'), segmentation=second,
        confidence_tier_scope='selection_time', selection_tier=other.get('confidence_tier','review'),
        length_evidence=other['boundary_evidence']['lengths'],
        selection=other['boundary_evidence']['selection'],
        validation_reasons=other.get('validation',{}).get('reasons',[]),
        relationship='same-architecture unit-support overlap;membership and boundaries may both differ')
    # Report why a model can be fragile without calling the alternative true.
    # This analytic comparison is a sensitivity diagnostic, not a new gate.
    x=evidence['selection']['base_information']
    y=snapshot['selection']['base_information']
    dx=evidence['lengths']['spacer_mean_absolute_deviation_from_9']
    dy=snapshot['length_evidence']['spacer_mean_absolute_deviation_from_9']
    same_tier=winner.get('confidence_tier')==other.get('confidence_tier')
    both_complete=(evidence['lengths']['complete_spacer_annotation'] and
                   snapshot['length_evidence']['complete_spacer_annotation'])
    diagnostic=dict(same_evidence_tier=same_tier, evidence_tier_scope='selection_time',
                    different_direction=first['strand']!=second['strand'],
                    different_member_count=len(first['units'])!=len(second['units']),
                    interpretation='pairwise information sensitivity;not a biological probability or full-pipeline forecast')
    if winner['architecture']=='stem' and same_tier and both_complete:
        denominator=y*dx-x*dy
        crossover=(x-y)/denominator if denominator else None
        preferences=[x/(1+w*dx)>=y/(1+w*dy) for w in (0,.15,.30)]
        diagnostic.update(checked_weights=[0,.15,.30],
                          ranking_changes_over_checked_weights=len(set(preferences))>1,
                          positive_crossover_weight=crossover if crossover is not None and crossover>0 else None)
    snapshot['sensitivity']=diagnostic
    if any((x['segmentation']['strand'], x['segmentation']['units']) == (second['strand'], second['units'])
           and x['confidence_tier']==snapshot['confidence_tier']
           for x in evidence['competing_segmentations']):
        return
    evidence['competing_segmentations'].append(snapshot)
    if snapshot['confidence_tier'] in ('high_confidence','structure_supported'):
        evidence['supported_alternative_count'] += 1
        evidence['status']='supported_competing_segmentations'
    elif evidence['status']=='not_assessed':
        evidence['status']='only_review_alternatives_observed'
