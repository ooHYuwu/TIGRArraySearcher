"""Score members of M2-selected arrays and revalidate their local geometry.

In the released configuration, the M3 scores are recorded for each member.
Member retention uses the structural criteria specified in config.json.
Array coordinates, internal gaps and support measurements use the retained members.
"""
from tigrarraysearcher.record_copy import clone_record as deepcopy
from functools import lru_cache
import json,math,pathlib,statistics
from tigrarraysearcher.nucleotides import UPPERCASE_DNA_COMPLEMENT as COMPLEMENT, shannon_entropy as entropy
import numpy as np
from ..M2.selection import annotate as annotate_v1
from ..M2.candidates import compact_call
from .features import feature_rows,revalidate_members
from .scoring import infer

HERE = pathlib.Path(__file__).resolve().parent

@lru_cache(maxsize=4)
def load_package(model_path=None):
    return json.loads(pathlib.Path(model_path or HERE/'parameters.json').read_text(encoding='utf-8'))

def member_scores(compact,package):
    pairs=feature_rows(compact)
    x=np.array([[f[k] for k in package['feature_names']] for u,f in pairs],dtype=float)
    values=infer(x,package['full_model'])
    return {u[9]:float(score) for (u,f),score in zip(pairs,values)}

def _profile(strings):
    if not strings:return dict(copies=0,distinct=0,mean_site_entropy=0.,mean_sequence_entropy=0.)
    width=min(map(len,strings))
    return dict(copies=len(strings),distinct=len(set(strings)),distinct_fraction=len(set(strings))/len(strings),
                lengths=sorted({len(s) for s in strings}),mean_site_entropy=sum(entropy(''.join(s[j] for s in strings)) for j in range(width))/max(1,width),
                mean_sequence_entropy=sum(entropy(s) for s in strings)/len(strings))

def cleanup_selected(sequence,selected_calls,config=None,model_path=None):
    """Score and revalidate members of the initial dual-repeat array calls."""
    config=config or json.loads((HERE/'config.json').read_text(encoding='utf-8'));package=load_package(model_path);out=[]
    frozen={'one_pass':True,'recalculate_remaining_context_for_audit':True,
            'minimum_array_members':4,'minimum_spacer_distinct':3,'at_least_one_neighbor_pair_gap':100,
            'parent_array_priority_is_not_post_filter_quality':True}
    for key,value in frozen.items():
        if config.get(key)!=value:raise ValueError('Unsupported nonfrozen V2 configuration: '+key)
    gate=config.get('member_agreement_threshold')
    if not isinstance(gate,(int,float)) or isinstance(gate,bool) or not math.isfinite(gate):
        raise ValueError('Invalid model-selected member agreement threshold')
    if not isinstance(config.get('subarray_gap'),int) or config['subarray_gap']<0:raise ValueError('Invalid subarray gap')
    sequence=sequence.upper().replace('U','T')
    for parent_number,parent in enumerate(selected_calls):
        c=compact_call(parent,parent_number);before=member_scores(c,package)
        proposed=[u for u in c['units'] if not config.get('member_score_gate_enabled', True) or before[u[9]]>=config['member_agreement_threshold']]
        kept=revalidate_members(c,proposed)
        if not kept:continue
        kept_ids=[u[9] for u in kept];removed=[u[9] for u in c['units'] if u[9] not in set(kept_ids)]
        remaining=deepcopy(c);remaining['units']=kept;after=member_scores(remaining,package)
        units=[deepcopy(parent['units'][i]) for i in kept_ids];units.sort(key=lambda u:(u['guide_core']['start'],u['guide_core']['end']))
        start=min(u['start'] for u in units);end=max(u['end'] for u in units);strand=parent['strand']
        def segment(a,b):
            text=sequence[a:b];return dict(start=a,end=b,sequence=text if strand=='+' else text.translate(COMPLEMENT)[::-1])
        interruptions=[]
        for a,b in zip(units,units[1:]):
            if b['start']>a['end']:interruptions.append(dict(**segment(a['end'],b['start']),kind='observed_unannotated_gap',inferred_missing_guides=0))
        subarrays=[]
        for output_i,u in enumerate(units):
            core=u['guide_core']
            if not subarrays or core['start']-subarrays[-1]['core_end0']>config['subarray_gap']:
                subarrays.append(dict(start=u['start'],end=u['end'],core_start0=core['start'],core_end0=core['end'],unit_indices0=[],source_unit_indices0=[]))
            block=subarrays[-1];block['end']=u['end'];block['core_end0']=core['end'];block['unit_indices0'].append(output_i);block['source_unit_indices0'].append(kept_ids[output_i])
        gaps=[b['guide_core']['start']-a['guide_core']['end'] for a,b in zip(units,units[1:])]
        evidence=dict(reference_labels_used=False,retained_unit_count=len(units),C_consensus=c['C'],D_consensus=c['D'],
                      box_mismatch_count=sum(u[4] for u in kept),exact_box_unit_count=sum(u[4]==0 for u in kept),
                      independent_spacers={role:_profile([u['segments'][role]['sequence'] for u in units]) for role in ('spacer1','spacer2')},
                      observed_core_gaps_nt=gaps,local_block_count=len(subarrays),
                      one_pass_member_threshold=(gate if config.get('member_score_gate_enabled', True) else None),member_score_gate_enabled=config.get('member_score_gate_enabled', True),member_score_is_probability=False,
                      minimum_retained_member_score_after_context_recalculation=min(after.values()),
                      median_retained_member_score_after_context_recalculation=statistics.median(after.values()),
                      retained_below_gate_after_context_recalculation=(sum(v<gate for v in after.values()) if config.get('member_score_gate_enabled', True) else 0),
                      score_recalculation_policy='Audit after one-pass admission; no recursive additional threshold or hidden tuning',
                      fresh_array_checks=dict(minimum_units=len(units)>=4,spacer1_distinct=len({u['segments']['spacer1']['sequence'] for u in units})>=3,
                                              spacer2_distinct=len({u['segments']['spacer2']['sequence'] for u in units})>=3,
                                              actual_neighbor_pair=any(g<=100 for g in gaps),nonoverlapping_cores=all(g>=0 for g in gaps)))
        original=parent.get('selection_provenance',{});priority=original.get('agreement_score',original.get('score'))
        source_indices=original.get('source_unit_indices',list(range(len(parent['units']))))
        provenance=dict(source_model_index=original.get('source_model_index',parent_number),source_unit_indices=[source_indices[i] for i in kept_ids],
                        removed_source_unit_indices=[source_indices[i] for i in removed],parent_priority=priority,
                        priority_basis='V1 upstream array-selection order only; not remaining-array quality and not cross-architecture calibrated',
                        member_scores_at_admission=[before[i] for i in kept_ids],member_scores_recalculated_in_remaining_context=[after[i] for i in kept_ids],
                        reference_used_at_inference=False,score_is_probability=False)
        final=dict(architecture='dual',strand=strand,model_kind='final_array_annotation',start=start,end=end,units=units,interruptions=interruptions,subarrays=subarrays,
                   sequence_forward=sequence[start:end],C_consensus=c['C'],D_consensus=c['D'],evidence=evidence,selection_provenance=provenance,
                   annotation_method='dual_final_annotation_v2_weak_member_cleanup')
        if parent.get('array_id'):final['array_id']=parent['array_id']
        out.append(final)
    return out

def annotate_v2(sequence,raw_v4_calls,config=None,model_path=None):
    """Select initial M2 arrays and score their members with M3."""
    return cleanup_selected(sequence,annotate_v1(sequence,raw_v4_calls),config,model_path)
