"""Single-set Dual array annotation from automatic, reference-free competition.

Ranking weights are separately developed on grouped reference annotation agreement.
Inference consumes only model features and geometry; it accepts zero or multiple
spatially independent arrays. No tier, reference IDs, or annotation coordinates.
"""
from tigrarraysearcher.record_copy import clone_record as deepcopy
from bisect import bisect_left
import json
from pathlib import Path
from .candidates import compact_call
from .feature_stats import blocks
from .features import features
from .scoring import infer
import numpy as np


def ranking_scores(compact_calls,model):
    if not compact_calls:return []
    fs=[features(c) for c in compact_calls]
    for key in ('n','score','anchor','dense','exact'):
        best=max(f[key] for f in fs)
        for f in fs:f[key+'_relative']=f[key]/max(1,best)
    x=np.array([[f[k] for k in model['feature_names']] for f in fs])
    return infer(x,model['full_model']).tolist()


def select_compact(calls,scores,config):
    """Return whole models that do not conflict with previously accepted cores.

    No member trimming, bounding-span competition, global top-one cap, or
    multi-tier output. Occupied intervals are a union index only; original
    annotation unit intervals and memberships are never merged or changed.
    """
    selected=[];occupied=[]
    def intersects(a,b):
        i=bisect_left(occupied,(a,-1))
        return (i>0 and occupied[i-1][1]>a) or (i<len(occupied) and occupied[i][0]<b)
    order=sorted(range(len(calls)),key=lambda i:(-scores[i],-calls[i]['anchor_intervals'],calls[i]['strand'],calls[i]['C'],calls[i]['D'],calls[i]['phase'],i))
    for i in order:
        c=calls[i]
        if scores[i]<config['minimum_agreement_score']:continue
        if min(len({u[k] for u in c['units']}) for k in (5,6))<config.get('minimum_spacer_distinct',3):continue
        if config.get('whole_models_only',True):
            if any(intersects(u[2],u[3]) for u in c['units']):continue
            us=list(c['units'])
        else:
            raise ValueError('Residual member pruning has not been independently revalidated')
        pieces=blocks(us,config['local_support_gap'])
        if not any(len(b)>=config['minimum_local_members'] for b in pieces):continue
        if len(us)<config['minimum_array_members']:continue
        if config.get('split_local_arrays',False):raise ValueError('Split blocks require independent reranking')
        groups=[us]
        for group in groups:
            selected.append(dict(source_model_index=c['index'],source_unit_indices=[u[9] for u in group],
                                 score=scores[i],strand=c['strand'],C=c['C'],D=c['D'],units=group))
            indexed=sorted(occupied+[(u[2],u[3]) for u in group]);occupied=[]
            for a,b in indexed:
                if occupied and a<=occupied[-1][1]:occupied[-1]=(occupied[-1][0],max(b,occupied[-1][1]))
                else:occupied.append((a,b))
    return selected


def select_final_calls(sequence,calls,model,config):
    compact=[compact_call(c,i) for i,c in enumerate(calls)]
    selected=select_compact(compact,ranking_scores(compact,model),config);answer=[]
    for result in selected:
        old=calls[result['source_model_index']]
        units=[deepcopy(old['units'][i]) for i in result['source_unit_indices']]
        units.sort(key=lambda u:(u['guide_core']['start'],u['guide_core']['end']))
        subarrays=[dict(start=b[0][2],end=b[-1][3],source_unit_indices0=[u[9] for u in b]) for b in blocks(result['units'],config['local_support_gap'])]
        start=min(u['start'] for u in units);end=max(u['end'] for u in units)
        final=deepcopy(old)
        final.update(start=start,end=end,units=units,subarrays=subarrays,sequence_forward=sequence[start:end],
                     annotation_method='dual_reference_agreement_competition_v1',
                     selection_provenance=dict(source_model_index=result['source_model_index'],source_unit_indices=result['source_unit_indices'],
                                               agreement_score=result['score'],score_is_probability=False,reference_used_at_inference=False),
                     C_consensus=result['C'],D_consensus=result['D'])
        for k in ('confidence_tier','review_tier','tier'):final.pop(k,None)
        answer.append(final)
    return answer


def annotate(sequence,calls,config=None,model_path=None):
    """New-DNA API; defaults are frozen fitted weights and one fixed gate."""
    here=Path(__file__).resolve().parent
    model=json.loads(Path(model_path or here/'parameters.json').read_text(encoding='utf-8'))
    if config is None:config=json.loads((here/'config.json').read_text(encoding='utf-8'))
    return select_final_calls(sequence,calls,model,config)
