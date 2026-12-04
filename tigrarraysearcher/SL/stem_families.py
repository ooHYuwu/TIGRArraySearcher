"""Consolidate supported stem families without a hard inter-unit distance."""
from collections import Counter, defaultdict
from tigrarraysearcher.record_copy import clone_record as deepcopy
from difflib import SequenceMatcher

from tigrarraysearcher.SL.stem_evidence import internal_stem
from tigrarraysearcher.unit_geometry import physical_unit_blocks


def _connector_compatible(first, second, shared_proximal=False):
    if len(first) == len(second) and len(first) >= 3:
        if sum(a == b for a, b in zip(first, second)) / len(first) >= (.5 if shared_proximal or len(first) == 4 else .75):
            return True
        a, b = internal_stem(first), internal_stem(second)
        return a["pair_count"] >= 4 and a["pair_offsets"] == b["pair_offsets"]
    return False


def merge_supported_arrays(sequence, arrays, config):
    """Consolidate compatible supported member models with a common scaffold.

    Local blocks and gapped families have already competed in their own scopes.
    Actual member coordinates are deduplicated and jointly revalidated here;
    physical gaps do not forbid co-membership. The strand/register cannot change.
    """
    if config.get('grouping') != 'family':
        return []
    from tigrarraysearcher.SL.stem_validation import propose_stem_validation
    from tigrarraysearcher.SL.stem import _arrays
    buckets = defaultdict(list)
    for array in arrays:
        if array['evidence'].get('distance_determines_membership') is False:
            continue
        check = propose_stem_validation(array, sequence)
        if not check['structure_supported']:
            continue
        m = check['metrics']; model = check['box_model']
        key = (tuple(model[n]['consensus'][:2] for n in ('C1','D1','C2','D2')),
               m['spacer1']['modal_length'],m['spacer2']['modal_length'])
        connector = Counter(u['segments']['internal']['sequence'] for u in array['units']).most_common(1)[0][0]
        buckets[key].append((array,connector))
    result=[]
    for bucket in buckets.values():
        frequency=Counter(u['segments']['internal']['sequence'] for a,_ in bucket for u in a['units'])
        # Choose tied representatives from the shared evidence, rather than
        # whichever member happened to be first in genomic coordinates.
        bucket=[(a,max(Counter(u['segments']['internal']['sequence'] for u in a['units']).items(),
                       key=lambda item:(item[1],frequency[item[0]],item[0]))[0]) for a,_ in bucket]
        groups=[]
        for array,connector in sorted(bucket,key=lambda x:(-frequency[x[1]],-len(x[0]['units']),x[0]['start'],x[1])):
            matches=[g for g in groups if _connector_compatible(connector,g[0][1],True)
                     or (min(len(connector),len(g[0][1]))>=3 and max(len(connector),len(g[0][1]))<=5
                         and SequenceMatcher(None,connector,g[0][1],autojunk=False).ratio()>=.5)]
            if len(matches)==1:matches[0].append((array,connector))
            else:groups.append([(array,connector)])
        for group in groups:
            unique={tuple(u['segments'][n]['start'] for n in ('C1','D1','C2','D2')):u
                    for array,_ in group for u in array['units']}
            if len(group)<2 or len(unique)<=max(len(a['units']) for a,_ in group):continue
            units=sorted(unique.values(),key=lambda u:u['segments']['C1']['start'])
            if any(a['segments']['D2']['end']>b['segments']['C1']['start'] for a,b in zip(units,units[1:])):continue
            # Build metadata without forcing repeated asymmetric D roles into
            # a symmetric seed label. The validator checks the actual bases.
            proposals=deepcopy(units)
            seed_c=proposals[0]['box_C'];seed_d=proposals[0]['box_D']
            for u in proposals:u.update(box_C=seed_c,box_D=seed_d)
            for merged in _arrays(sequence,proposals,dict(config,locus_gap=len(sequence))):
                observed={tuple(u['segments'][n]['start'] for n in ('C1','D1','C2','D2')) for u in merged['units']}
                if observed!=set(unique):continue
                if not propose_stem_validation(merged,sequence)['structure_supported']:continue
                merged['evidence'].update(grouping_method='jointly_revalidated_supported_member_models',
                    distance_determines_membership=False,transcriptional_continuity='unresolved',
                    supported_member_models=len(group),
                    supported_input_local_models=sum(len(physical_unit_blocks(a, config.get('locus_gap',800)))<=1 for a,_ in group),
                    supported_input_gapped_models=sum(len(physical_unit_blocks(a, config.get('locus_gap',800)))>1 for a,_ in group))
                result.append(merged)
    return result


def consolidate_selected_stems(calls, sequence, config):
    """Merge after local competition, preserving selected strand and register."""
    if config.get('grouping') != 'family':return calls
    from tigrarraysearcher.SL.stem import _reverse_coordinates, _rc
    from tigrarraysearcher.SL.stem_validation import propose_stem_validation
    result=list(calls)
    groups=defaultdict(list)
    for call in calls:
        if call['architecture']!='stem':continue
        if call.get('confidence_tier')=='review':continue
        region=call.get('search_region',{'start':0,'end':len(sequence)})
        groups[(call['strand'],region['start'],region['end'])].append(call)
    geometry=lambda c:{tuple(u['segments'][n]['start'] for n in ('C1','D1','C2','D2')) for u in c['units']}
    for (strand,_,_), local in groups.items():
        oriented=deepcopy(local)
        text=sequence if strand=='+' else _rc(sequence)
        if strand=='-':
            for c in oriented:
                _reverse_coordinates(c,len(sequence));c['strand']='+'
        for merged in sorted(merge_supported_arrays(text,oriented,config),key=lambda c:-len(c['units'])):
            if strand=='-':_reverse_coordinates(merged,len(sequence))
            keys=geometry(merged)
            members=[c for c in local if geometry(c)<=keys and any(c is x for x in result)]
            if len(members)<2 or set().union(*(geometry(c) for c in members))!=keys:continue
            output=deepcopy(members[0]);output.update(merged)
            output['validation']=propose_stem_validation(output,sequence)
            if not output['validation']['structure_supported']:continue
            output['family_consolidated']=True
            # A new jointly validated family must not inherit the first
            # member's schedule kind/scope or claim its nomination algorithm.
            blocks=physical_unit_blocks(output, config.get('locus_gap',800))
            output['model_kind']='jointly_revalidated_stem_family'
            output['hypothesis_scope']='gapped_family' if len(blocks)>1 else 'local_array'
            output['competition_scope']=output['hypothesis_scope']
            output['subarrays']=blocks
            output['evidence'].update(assembly_algorithm='supported_local_block_revalidation',
                physical_blocks=blocks,physical_block_gap=config.get('locus_gap',800),
                subarray_split_gap=config.get('locus_gap',800),model_is_single_local_array=len(blocks)==1)
            output['consolidated_from']=[dict(start=c['start'],end=c['end'],strand=c['strand'],unit_count=len(c['units'])) for c in members]
            selection_fields = ('selection_tier', 'selection_policy', 'selection_scope',
                                'selection_context', 'selection_anchor_priority')
            output['member_selection_evidence'] = [dict(
                start=c['start'], end=c['end'], strand=c['strand'], unit_count=len(c['units']),
                confidence_tier=c.get('confidence_tier'),
                confidence_tier_scope=c.get('confidence_tier_scope', 'not_recorded'),
                model_kind=c.get('model_kind'),hypothesis_scope=c.get('hypothesis_scope'),
                competition_scope=c.get('competition_scope'),
                schedule_role=c.get('evidence',{}).get('schedule_role'),
                **{field: deepcopy(c[field]) for field in selection_fields if field in c}) for c in members]
            for field in selection_fields:
                output.pop(field, None)
            output['selection_scope'] = 'consolidated_array_not_independently_ranked'
            output['confidence_tier_scope'] = 'inherited_member_pending_final_report'
            output['sequence_forward']=sequence[output['start']:output['end']]
            for stale in ('alternative_candidates','review_member_candidates','discovery_interval','discovery_units','boundary_evidence'):
                output.pop(stale,None)
            if any('boundary_evidence' in c for c in members):
                output['boundary_member_evidence'] = [dict(start=c['start'],end=c['end'],
                    strand=c['strand'],evidence=deepcopy(c['boundary_evidence']))
                    for c in members if 'boundary_evidence' in c]
            for field in ('alternative_candidates','review_member_candidates'):
                evidence=[];seen=set()
                for c in members:
                    for item in c.get(field,[]):
                        key=(item.get('start'),item.get('end'),item.get('strand'),item.get('confidence_tier'))
                        if key not in seen:
                            evidence.append(deepcopy(item));seen.add(key)
                if evidence:output[field]=evidence
            result=[c for c in result if not any(c is m for m in members)]
            result.append(output)
    return sorted(result,key=lambda c:(c['start'],c['end'],c['architecture']))
