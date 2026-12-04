"""DNA-derived local arrays with profile-consistent joined-array alternatives.

No reference, input identifier, gene distance or genomic annotation is read.
The fitted selector is development annotation agreement, never probability.
"""
from __future__ import annotations
from collections import Counter,defaultdict
from tigrarraysearcher.record_copy import clone_record as deepcopy
from pathlib import Path
import hashlib,json,math,statistics

from tigrarraysearcher.nucleotides import UPPERCASE_DNA_COMPLEMENT as COMP, shannon_entropy as _entropy

ROLES=('C1','spacer1','D1','connection2','C2','spacer2','D2')
CONFIG=dict(minimum_units=4,profile_length_tolerance=1,profile_loop_edit_limit=1,
            minimum_joined_path_units=2,minimum_profile_matching_fraction=.75,
            agreement_gate=.65,minimum_distinct_spacers=2,maximum_extension_ratio=1.0,
            feature_decimal_places=12,version='dual_local_profile_anchored_v2')

def _key(unit):return tuple((r,unit['segments'][r]['start'],unit['segments'][r]['end']) for r in ROLES)
def _path_order(call,length):
    units=sorted(call['units'],key=lambda u:u['guide_core']['start'],reverse=call['strand']=='-')
    convert=lambda a,b:(a,b) if call['strand']=='+' else (length-b,length-a)
    return (_family(call)[1:],tuple(u['guide_core']['sequence'] for u in units),tuple(tuple((r,*convert(u['segments'][r]['start'],u['segments'][r]['end'])) for r in ROLES) for u in units))
def _family(call):
    e=call.get('evidence',{})
    return call['strand'],call.get('C_consensus',e.get('C_consensus')),call.get('D_consensus',e.get('D_consensus'))
def _mismatch(unit,c,d):
    return sum(sum(a!=b for a,b in zip(unit['segments'][r]['sequence'],c if r.startswith('C') else d)) for r in ('C1','D1','C2','D2'))
def _mode(values):
    cc=Counter(values);return min(cc,key=lambda x:(-cc[x],x))
def _edit1(a,b):
    if abs(len(a)-len(b))>1:return False
    if len(a)==len(b):return sum(x!=y for x,y in zip(a,b))<=1
    if len(a)>len(b):a,b=b,a
    return any(b[:i]+b[i+1:]==a for i in range(len(b)))
def _profile(call):
    us=call['units'];lens=[_mode([len(u['segments'][r]['sequence']) for u in us]) for r in ('spacer1','spacer2')]
    loops=Counter(u['segments']['connection2']['sequence'] for u in us)
    common=sorted(s for s,n in loops.items() if n>=max(1,.1*len(us)))
    return lens,common
def _fits(unit,profile):
    lens,loops=profile;s=unit['segments']
    return all(abs(len(s[r]['sequence'])-w)<=CONFIG['profile_length_tolerance'] for r,w in zip(('spacer1','spacer2'),lens)) and any(_edit1(s['connection2']['sequence'],t) for t in loops)
def _overlap(a,b):return min(a['guide_core']['end'],b['guide_core']['end'])>max(a['guide_core']['start'],b['guide_core']['start'])
def _normalize(sequence,units,family,origins):
    """Materialize roles and observed intervening DNA, assigning edges once."""
    from tigrarraysearcher.DR.guide_assembly import _oriented_unit,_materialize
    strand,c,d=family;nodes=[]
    ordered=sorted(units,key=lambda u:(u['guide_core']['start'],u['guide_core']['end']))
    if any(a['guide_core']['end']>b['guide_core']['start'] for a,b in zip(ordered,ordered[1:])):raise ValueError('Candidate cores overlap before materialization')
    for u in ordered:
        mismatch=_mismatch(u,c,d)
        nodes.append(dict(family=family,unit=_oriented_unit(u,strand,len(sequence)),start=u['guide_core']['start'],end=u['guide_core']['end'],normal_connector=10,typical_period=len(u['sequence']),box_mismatches=mismatch,score=10-2*mismatch,source_model_count=1,modes=set()))
    call=_materialize(sequence,nodes,copy_units=False)
    call['units'].sort(key=lambda u:(u['guide_core']['start'],u['guide_core']['end']))
    call.update(C_consensus=c,D_consensus=d,architecture='dual',model_kind='local_profile_array',sequence_forward=sequence[call['start']:call['end']])
    for name in ('confidence_tier','review_tier','tier','interpretation'):call.pop(name,None)
    signature=(family,tuple(_key(u) for u in call['units']))
    call['candidate_id']='DLP_'+hashlib.sha256(repr(signature).encode()).hexdigest()[:20]
    call['evidence']=dict(C_consensus=c,D_consensus=d,origins=sorted(set(origins)),reference_labels_used=False)
    call['selection_provenance']=dict(candidate_id=call['candidate_id'],reference_used_at_inference=False,score_is_probability=False)
    return call

def build_candidates(sequence,baseline_calls=(),*,local_paths=None):
    """Bounded whole-path alternatives, before annotation-agreement selection."""
    sequence=sequence.upper().replace('U','T')
    if local_paths is None:
        from tigrarraysearcher.DR.dual_interval_unknown_paths import scan_local_paths
        local_paths=scan_local_paths(sequence)
    unique={}
    for p in local_paths:
        if len(p['units'])<CONFIG['minimum_joined_path_units']:continue
        family=_family(p);geometry=(family[0],tuple(_key(u) for u in p['units']))
        score=(sum(_mismatch(u,*family[1:]) for u in p['units']),family)
        if geometry not in unique or score<unique[geometry][0]:unique[geometry]=(score,p)
    grouped=defaultdict(list)
    for score,p in unique.values():grouped[_family(p)].append(p)
    maximal=[]
    for family,paths in sorted(grouped.items()):
        accepted=[]
        for p in sorted(paths,key=lambda p:(-len(p['units']),_path_order(p,len(sequence)))):
            keys=frozenset(_key(u) for u in p['units'])
            if not any(keys<=old for old in accepted):accepted.append(keys);maximal.append(p)
    candidates={}
    def add(units,family,origin):
        if len(units)<CONFIG['minimum_units']:return
        call=_normalize(sequence,units,family,[origin]);key=call['candidate_id']
        if key in candidates:candidates[key]['evidence']['origins']=sorted(set(candidates[key]['evidence']['origins']+[origin]))
        else:candidates[key]=call
    for p in maximal:
        if len(p['units'])>=CONFIG['minimum_units']:add(p['units'],_family(p),'maximal_local_path')
    # Identical seed profiles ask the same question of every path in a family.
    # Cache only these pure computations; retain the original stable path order,
    # frozen seed profile, candidate materialization and selection policy.
    maximal_by_family=defaultdict(list)
    for p in maximal:maximal_by_family[_family(p)].append(p)
    profile_partners={};profile_fits={};path_sort_keys={}
    # Invert repeated per-profile/per-path/member comparisons. Each feature
    # stores path occurrence counts, preserving repeated members' multiplicity.
    family_features={};loop_neighborhoods={};profile_loops={}
    alphabet=set(sequence)
    def edit_neighbors(text):
        if text not in loop_neighborhoods:
            variants={text}
            for i in range(len(text)):
                variants.add(text[:i]+text[i+1:])
                variants.update(text[:i]+base+text[i+1:] for base in alphabet)
            for i in range(len(text)+1):
                variants.update(text[:i]+base+text[i:] for base in alphabet)
            loop_neighborhoods[text]=variants
        return loop_neighborhoods[text]
    def loop_matches(profile_key,profile):
        if profile_key not in profile_loops:
            profile_loops[profile_key]=set().union(*(edit_neighbors(text) for text in profile[1]))
        return profile_loops[profile_key]
    def feature_index(family):
        if family not in family_features:
            features=defaultdict(lambda:defaultdict(list))
            for i,path in enumerate(maximal_by_family[family]):
                counts=Counter((len(u['segments']['spacer1']['sequence']),len(u['segments']['spacer2']['sequence']),u['segments']['connection2']['sequence']) for u in path['units'])
                for (a,b,loop),count in counts.items():
                    features[a,b][loop].append((i,count))
            family_features[family]=features
        return family_features[family]
    def fits_cached(unit,profile,values):
        s=unit['segments'];key=(len(s['spacer1']['sequence']),len(s['spacer2']['sequence']),s['connection2']['sequence'])
        if key not in values:
            lens,loops=profile
            values[key]=(abs(key[0]-lens[0])<=CONFIG['profile_length_tolerance'] and
                         abs(key[1]-lens[1])<=CONFIG['profile_length_tolerance'] and
                         key[2] in allowed_loops)
        return values[key]
    def partner_sort_key(path,family,fit_count):
        key=id(path)
        if key not in path_sort_keys:
            path_sort_keys[key]=(sum(_mismatch(u,*family[1:]) for u in path['units']),_path_order(path,len(sequence)))
        return (-fit_count,*path_sort_keys[key])
    # Every seed is a whole actual local path. No input-wide exact seed is forced.
    # Whole compatible source paths are added once; no rescued member retrains profile.
    for seed in maximal:
        if len(seed['units'])<CONFIG['minimum_units']:continue
        family=_family(seed);profile=_profile(seed);selected=list(seed['units']);keys={_key(u) for u in selected}
        profile_key=(family,tuple(profile[0]),tuple(profile[1]))
        allowed_loops=loop_matches(profile_key,profile)
        values=profile_fits.setdefault(profile_key,{})
        if profile_key not in profile_partners:
            partners=[]
            counts=Counter()
            for (a,b),loops in feature_index(family).items():
                if abs(a-profile[0][0])>CONFIG['profile_length_tolerance'] or abs(b-profile[0][1])>CONFIG['profile_length_tolerance']:
                    continue
                for text in allowed_loops:
                    for i,count in loops.get(text,()):counts[i]+=count
            for i,p in enumerate(maximal_by_family[family]):
                count=counts[i]
                if count/len(p['units'])>=CONFIG['minimum_profile_matching_fraction']:
                    partners.append((p,count))
            partners.sort(key=lambda item:partner_sort_key(item[0],family,item[1]))
            profile_partners[profile_key]=[p for p,count in partners]
        partners=profile_partners[profile_key]
        for p in partners:
            if p is seed:continue
            additions=[u for u in p['units'] if _key(u) not in keys]
            if not additions:continue
            if any(_overlap(u,v) for u in additions for v in selected):continue
            if any(not fits_cached(u,profile,values) for u in additions):continue
            selected.extend(additions);keys.update(_key(u) for u in additions)
        if len(selected)>len(seed['units']):add(selected,family,'profile_joined_local_paths')
    for call in baseline_calls:
        if len(call['units'])>=CONFIG['minimum_units']:add(call['units'],_family(call),'frozen_v3_array')
    result=sorted(candidates.values(),key=lambda c:c['candidate_id'])
    for c in result:c['selection_provenance']['input_length_nt']=len(sequence)
    audit=dict(local_paths=len(local_paths),unique_multimember_paths=len(unique),maximal_multimember_paths=len(maximal),candidate_arrays=len(result),candidate_units=sum(len(c['units']) for c in result),baseline_arrays=len(baseline_calls),reference_labels_used=False)
    return result,audit

def _strings_features(values):
    n=len(values);width=min(map(len,values),default=0);lengths=[len(s) for s in values]
    return dict(distinct=len(set(values)),distinct_fraction=len(set(values))/max(1,n),site_entropy=sum(_entropy(''.join(s[i] for s in values)) for i in range(width))/max(1,width),sequence_entropy=sum(map(_entropy,values))/max(1,n),length_mean=statistics.mean(lengths) if n else 0.,length_sd=statistics.pstdev(lengths) if n else 0.,mode_fraction=max(Counter(lengths).values(),default=0)/max(1,n),gc=sum(s.count('G')+s.count('C') for s in values)/max(1,sum(lengths)))

def features(sequence,call):
    us=sorted(call['units'],key=lambda u:(u['guide_core']['start'],u['guide_core']['end']));strand,c,d=_family(call);n=len(us);gaps=[b['guide_core']['start']-a['guide_core']['end'] for a,b in zip(us,us[1:])]
    box=[_mismatch(u,c,d) for u in us];span=us[-1]['guide_core']['end']-us[0]['guide_core']['start'];out={}
    out.update(n_log=math.log1p(n),core_density=sum(u['guide_core']['end']-u['guide_core']['start'] for u in us)/max(1,span),span_log=math.log1p(span),box_mismatch_mean=statistics.mean(box),box_mismatch_max=max(box),box_exact_fraction=box.count(0)/n,box_weak_fraction=sum(x>=3 for x in box)/n)
    for limit in (10,100,800):
        blocks=[1]
        for g in gaps:
            if g>limit:blocks.append(1)
            else:blocks[-1]+=1
        out.update({f'blocks_{limit}_log':math.log1p(len(blocks)),f'largest_block_{limit}_fraction':max(blocks)/n,f'singleton_{limit}_fraction':blocks.count(1)/n,f'connection_{limit}_fraction':sum(g<=limit for g in gaps)/max(1,len(gaps))})
    out['max_gap_log']=math.log1p(max(gaps,default=0))
    for role in ('spacer1','spacer2','connection2'):
        out.update({role+'_'+k:v for k,v in _strings_features([u['segments'][role]['sequence'] for u in us]).items()})
    edge=[]
    for a,b in zip(us,us[1:]):
        start,end=a['guide_core']['end'],b['guide_core']['start']
        if end-start<=10:
            s=sequence[start:end];edge.append(s if strand=='+' else s.translate(COMP)[::-1])
    out.update({'edge_'+k:v for k,v in _strings_features(edge).items()})
    loops=[u['segments']['connection2']['sequence'] for u in us]
    def pairing(ss):return sum(len(s)>=2 and s[0]+s[-1] in ('AT','TA','CG','GC','GT','TG') for s in ss)/max(1,len(ss))
    out['edge_outer_pair_fraction']=pairing(edge);out['loop_outer_pair_fraction']=pairing(loops);out['pairing_asymmetry']=pairing(edge)-pairing(loops)
    out['spacer_length_asymmetry']=abs(out['spacer1_length_mean']-out['spacer2_length_mean']);out['loop_edge_entropy_asymmetry']=out['connection2_site_entropy']-out['edge_site_entropy']
    for role,seq in (('C',c),('D',d)):
        for i,base in enumerate(seq):
            for b in 'ACGT':out[f'{role}{i}_{b}']=float(base==b)
    for role,strings in [('loop',loops),('edge',edge)]:
        for i in range(6):
            den=sum(len(s)>i for s in strings)
            for b in 'ACGT':out[f'{role}{i}_{b}']=sum(len(s)>i and s[i]==b for s in strings)/max(1,den)
    out['background_gc']=(sequence.count('G')+sequence.count('C'))/max(1,sum(sequence.count(b) for b in 'ACGT'))
    return {k:round(float(v),CONFIG['feature_decimal_places']) for k,v in out.items()}

JOINT_SELECTION_POLICY='joint_local_rank_v1'
ANCHORED_SELECTION_POLICY='frozen_anchors_phase_v3'


def select_free_candidates(calls,scores,gate):
    """Greedy whole-array competition under one common local ranker.

    Initial-branch anchors and local alternatives have equal standing. This is
    a deterministic greedy selection, not globally optimal interval packing.
    """
    _validate_scores(calls,scores,gate)
    selected=[];decisions=[]
    order=sorted(range(len(calls)),key=lambda i:(-scores[i],-len(calls[i]['units']),_path_order(calls[i],calls[i]['selection_provenance'].get('input_length_nt',calls[i]['end'])),calls[i]['candidate_id']))
    for i in order:
        c=calls[i];blockers=[old['candidate_id'] for old in selected if any(_overlap(u,v) for u in c['units'] for v in old['units'])]
        reason=('agreement_score' if scores[i]<gate else
                'independent_spacer_variation' if not _independent_spacers(c) else
                'actual_core_overlap' if blockers else 'accepted')
        decisions.append(dict(candidate_id=c['candidate_id'],score=scores[i],members=len(c['units']),first_failure=reason,blocker_candidate_ids=blockers,origins=c['evidence']['origins']))
        if reason!='accepted':continue
        c=deepcopy(c)
        c['annotation_method']=JOINT_SELECTION_POLICY;c['selection_provenance'].update(selection_score=float(scores[i]),parent_priority=float(scores[i]),selection_route='joint_local_rank',priority_basis='Common local annotation-agreement ranker for anchors and alternatives; not probability',candidate_origins=c['evidence']['origins'],reference_used_at_inference=False,score_is_probability=False)
        selected.append(c)
    return selected,dict(selected_arrays=len(selected),selected_units=sum(len(c['units']) for c in selected),selected=[c['selection_provenance'] for c in selected],decisions=decisions,selection_policy=JOINT_SELECTION_POLICY,selection_optimality='deterministic greedy; no global optimality claim')

def _validate_scores(calls,scores,gate):
    if len(calls)!=len(scores):raise ValueError('One finite selection score per candidate is required')
    if not math.isfinite(float(gate)) or any(not math.isfinite(float(s)) for s in scores):raise ValueError('Selection scores and gate must be finite')
    ids=[c['candidate_id'] for c in calls]
    if len(ids)!=len(set(ids)):raise ValueError('Candidate IDs must be unique')
    for c in calls:
        if not c.get('units'):raise ValueError('Empty candidate')
        cores=sorted((u['guide_core']['start'],u['guide_core']['end']) for u in c['units'])
        if any(b<=a for a,b in cores) or any(b>c for (a,b),(c,d) in zip(cores,cores[1:])):raise ValueError('Candidate cores must be positive and mutually disjoint')

def _independent_spacers(c):
    return all(len({u['segments'][r]['sequence'] for u in c['units']})>=CONFIG['minimum_distinct_spacers'] for r in ('spacer1','spacer2'))

def _bounded_extension(new,old):
    if _family(new)!=_family(old):return False
    oldkeys={_key(u) for u in old['units']};newkeys={_key(u) for u in new['units']}
    if not oldkeys<newkeys:return False
    additions=[u for u in new['units'] if _key(u) not in oldkeys]
    if len(additions)>len(old['units'])*CONFIG['maximum_extension_ratio']:return False
    profile=_profile(old)
    if any(not _fits(u,profile) for u in additions):return False
    # Added members need a neighbouring complete member within the native local
    # connector range; a remote isolated match cannot extend a frozen anchor.
    for u in additions:
        a,b=u['guide_core']['start'],u['guide_core']['end']
        if not any(v is not u and 0<=max(a-v['guide_core']['end'],v['guide_core']['start']-b)<=10 for v in new['units']):return False
    return True

def _select_anchored_candidates(calls,scores,gate,*,allow_extensions=True,baseline_calls=()):
    """Preserve frozen V3 anchors; admit supported nonconflicting whole arrays.

    Frozen anchors are an explicit route, independent of the new agreement gate.
    An anchor may be extended once, preserving every seven-role old member.
    Phase replacements and merges of multiple anchors are deliberately absent.
    """
    _validate_scores(calls,scores,gate)
    selected=[];decisions=[];anchor_ids=set();extended=set()
    original={(_family(c)[0],frozenset(_key(u) for u in c['units'])):c for c in baseline_calls}
    def accept(c,s,route):
        c=deepcopy(c);c['annotation_method']=CONFIG['version']
        c['selection_provenance'].update(selection_score=float(s),parent_priority=float(s),selection_route=route,priority_basis='Development annotation agreement; frozen V3 anchors retained independently of this score',candidate_origins=c['evidence']['origins'])
        if route=='frozen_v3_anchor':
            old=original.get((_family(c)[0],frozenset(_key(u) for u in c['units'])))
            if old is not None:
                provenance=deepcopy(old.get('selection_provenance',{}));priority=float(provenance.get('parent_priority',s))
                c['selection_provenance'].update(selection_score=priority,parent_priority=priority,agreement_score=float(s),frozen_anchor_provenance=provenance,priority_basis='Original frozen V3 parent priority retained for unchanged anchor; new agreement score is diagnostic')
        return c
    for c,s in zip(calls,scores):
        if 'frozen_v3_array' in c['evidence']['origins']:
            selected.append(accept(c,s,'frozen_v3_anchor'));anchor_ids.add(c['candidate_id'])
    order=sorted(range(len(calls)),key=lambda i:(-float(scores[i]),-len(calls[i]['units']),_path_order(calls[i],calls[i]['selection_provenance'].get('input_length_nt',calls[i]['end']))))
    for i in order:
        c=calls[i];cid=c['candidate_id'];score=float(scores[i]);blockers=[];extension=None
        if cid in anchor_ids:reason='frozen_v3_anchor'
        elif score<gate:reason='agreement_score'
        elif not _independent_spacers(c):reason='independent_spacer_variation'
        else:
            blockers=[old for old in selected if any(_overlap(u,v) for u in c['units'] for v in old['units'])]
            if not blockers:reason='accepted_nonconflicting'
            elif allow_extensions and len(blockers)==1 and blockers[0]['candidate_id'] in anchor_ids and blockers[0]['candidate_id'] not in extended and _bounded_extension(c,blockers[0]):
                reason='accepted_bounded_extension';extension=blockers[0]
            else:reason='actual_core_overlap'
        decisions.append(dict(candidate_id=cid,score=score,members=len(c['units']),first_failure=reason,blocker_candidate_ids=[b['candidate_id'] for b in blockers],origins=c['evidence']['origins']))
        if reason=='accepted_nonconflicting':selected.append(accept(c,score,reason))
        elif reason=='accepted_bounded_extension':
            selected.remove(extension);extended.add(extension['candidate_id']);new=accept(c,score,reason)
            priority=max(score,extension['selection_provenance']['parent_priority'])
            new['selection_provenance'].update(preserved_anchor_id=extension['candidate_id'],preserved_anchor_units=len(extension['units']),added_units=len(c['units'])-len(extension['units']),selection_score=priority,parent_priority=priority,agreement_score=score,frozen_anchor_provenance=extension['selection_provenance'].get('frozen_anchor_provenance',{}),priority_basis='Maximum of accepted extension agreement score and original frozen V3 parent priority; not cross-architecture calibrated')
            selected.append(new)
    return selected,dict(selected_arrays=len(selected),selected_units=sum(len(c['units']) for c in selected),selected=[c['selection_provenance'] for c in selected],decisions=decisions,selection_policy='frozen_v3_anchor_with_nonconflicting_additions_and_one_bounded_role_exact_extension',anchor_arrays=len(anchor_ids),extended_anchor_arrays=len(extended))

def annotate_with_audit(sequence,baseline_calls=(),*,model=None,local_paths=None):
    if model is None:model=json.loads(Path(__file__).with_name('parameters.json').read_text())
    import numpy as np
    from ..M3.scoring import infer
    calls,audit=build_candidates(sequence,baseline_calls,local_paths=local_paths)
    if not calls:return [],dict(audit,selected_arrays=0,selected_units=0,selected=[])
    fs=[features(sequence,c) for c in calls];x=np.array([[f[k] for k in model['feature_names']] for f in fs]);scores=infer(x,model['full_model']).tolist()
    model_config=model.get('config',{})
    gate=model.get('agreement_gate',model_config.get('agreement_gate',CONFIG['agreement_gate']))
    policy=model.get('selection_policy',model_config.get('selection_policy',JOINT_SELECTION_POLICY))
    selected,selection=select_candidates(calls,scores,gate,baseline_calls=baseline_calls,selection_policy=policy);audit.update(selection)
    return selected,audit

def annotate(sequence,baseline_calls=(),*,model=None,local_paths=None):return annotate_with_audit(sequence,baseline_calls,model=model,local_paths=local_paths)[0]


# Fixed after the disclosed development audit; not biological activity evidence.
PHASE_CONFIG={'minimum_score_margin': 0.15, 'minimum_corresponding_new_fraction': 0.75, 'minimum_corresponding_old_half_fraction': 0.75, 'minimum_corresponding_units': 3, 'minimum_edge_pair_fraction': 0.75, 'minimum_edge_pair_gain': 0.4, 'minimum_pairing_asymmetry_gain': 0.75, 'maximum_local_block_loss': 1, 'maximum_total_member_loss': 1, 'require_box_mismatch_nonincrease': True, 'tolerance_nt': 2}
CONFIG.update(version='dual_local_profile_anchored_phase_v3',allow_extensions=False,phase_config=PHASE_CONFIG,selection_policy='preserved anchors, nonconflicting additions, bounded joint-DNA phase replacement')

def phase_correspondence(new,old,tolerance=2):
    if new['strand']!=old['strand']:return dict(matched_new_units=0,new_fraction=0.,old_half_fraction=0.,exact_units=0)
    halves=(('C1','spacer1','D1'),('C2','spacer2','D2'))
    ous=sorted(old['units'],key=lambda u:u['guide_core']['start'],reverse=old['strand']=='-');lookup=[defaultdict(list),defaultdict(list)]
    def boundaries(u,roles):return tuple(int(u['segments'][r][k]) for r in roles for k in ('start','end'))
    for j,u in enumerate(ous):
        for h,roles in enumerate(halves):
            v=boundaries(u,roles);lookup[h][v[0]].append((j,v))
    covered=set();matched=exact=0
    for u in new['units']:
        hits=[]
        for h,roles in enumerate(halves):
            v=boundaries(u,roles);possible=[]
            for start in range(v[0]-tolerance,v[0]+tolerance+1):
                for j,w in lookup[1-h].get(start,[]):
                    diffs=[abs(a-b) for a,b in zip(v,w)]
                    if max(diffs)<=tolerance:possible.append((j,max(diffs),sum(diffs)))
            hits.append(possible)
        pairs=[(a,b) for a in hits[0] for b in hits[1] if b[0]==a[0]+1]
        if pairs:
            a,b=min(pairs,key=lambda p:(p[0][2]+p[1][2],p[0][0]));matched+=1;exact+=a[1]==b[1]==0;covered.update(((a[0],1),(b[0],0)))
    return dict(matched_new_units=matched,new_fraction=matched/max(1,len(new['units'])),old_half_fraction=len(covered)/max(1,2*len(old['units'])),exact_units=exact)

def phase_evidence(new,old,new_features,old_features,new_score,old_score,gate):
    p=PHASE_CONFIG
    if new_score<gate or new_score-old_score<p['minimum_score_margin']:return None
    if not _independent_spacers(new):return None
    if len(new['units'])<len(old['units'])-p['maximum_total_member_loss']:return None
    nf,of=new_features,old_features
    if nf['edge_outer_pair_fraction']<p['minimum_edge_pair_fraction']:return None
    if nf['edge_outer_pair_fraction']-of['edge_outer_pair_fraction']<p['minimum_edge_pair_gain']:return None
    if nf['pairing_asymmetry']-of['pairing_asymmetry']<p['minimum_pairing_asymmetry_gain']:return None
    if p['require_box_mismatch_nonincrease'] and nf['box_mismatch_mean']>of['box_mismatch_mean']+1e-12:return None
    new_block=round(nf['largest_block_10_fraction']*len(new['units']));old_block=round(of['largest_block_10_fraction']*len(old['units']))
    if new_block<old_block-p['maximum_local_block_loss']:return None
    phase=phase_correspondence(new,old,p['tolerance_nt'])
    if phase['matched_new_units']<p['minimum_corresponding_units'] or phase['new_fraction']<p['minimum_corresponding_new_fraction'] or phase['old_half_fraction']<p['minimum_corresponding_old_half_fraction']:return None
    return dict(**phase,score_margin=float(new_score-old_score),edge_pair_fraction=nf['edge_outer_pair_fraction'],edge_pair_gain=nf['edge_outer_pair_fraction']-of['edge_outer_pair_fraction'],pairing_asymmetry_gain=nf['pairing_asymmetry']-of['pairing_asymmetry'],box_mismatch_change=nf['box_mismatch_mean']-of['box_mismatch_mean'],new_local_block=new_block,old_local_block=old_block)

def _phase_metrics(call):
    """Only actual call DNA and role geometry; same rounded fields as features."""
    units=sorted(call['units'],key=lambda u:u['guide_core']['start']);strand,c,d=_family(call);blocks=[1];edge=[]
    for a,b in zip(units,units[1:]):
        start,end=a['guide_core']['end'],b['guide_core']['start']
        if end-start>10:blocks.append(1)
        else:
            blocks[-1]+=1;s=call['sequence_forward'][start-call['start']:end-call['start']]
            edge.append(s if strand=='+' else s.translate(COMP)[::-1])
    loops=[u['segments']['connection2']['sequence'] for u in units]
    def pairing(ss):return sum(len(s)>=2 and s[0]+s[-1] in ('AT','TA','CG','GC','GT','TG') for s in ss)/max(1,len(ss))
    raw=dict(edge_outer_pair_fraction=pairing(edge),pairing_asymmetry=pairing(edge)-pairing(loops),box_mismatch_mean=statistics.mean(_mismatch(u,c,d) for u in units),largest_block_10_fraction=max(blocks)/len(units))
    return {k:round(float(v),CONFIG['feature_decimal_places']) for k,v in raw.items()}

def select_anchored_candidates(calls,scores,gate,*,allow_extensions=None,baseline_calls=()):
    """Flat final arrays with optional phase replacement; labels are unavailable."""
    if allow_extensions is None:allow_extensions=CONFIG['allow_extensions']
    selected,audit=_select_anchored_candidates(calls,scores,gate,allow_extensions=allow_extensions,baseline_calls=baseline_calls)
    byid={c['candidate_id']:i for i,c in enumerate(calls)};replacements=[];metrics={}
    def phase_metrics(call):
        key=call['candidate_id']
        if key not in metrics:metrics[key]=_phase_metrics(call)
        return metrics[key]
    order=sorted(range(len(calls)),key=lambda i:(-float(scores[i]),-len(calls[i]['units']),_path_order(calls[i],calls[i]['selection_provenance'].get('input_length_nt',calls[i]['end']))))
    for i in order:
        if float(scores[i])<gate:continue
        new=calls[i]
        if new['candidate_id'] in {c['candidate_id'] for c in selected}:continue
        blockers=[c for c in selected if any(_overlap(u,v) for u in new['units'] for v in c['units'])]
        if len(blockers)!=1:continue
        old=blockers[0]
        if old['selection_provenance']['selection_route']!='frozen_v3_anchor':continue
        j=byid[old['candidate_id']]
        if float(scores[i]-scores[j])<PHASE_CONFIG['minimum_score_margin']:continue
        evidence=phase_evidence(new,old,phase_metrics(new),phase_metrics(old),float(scores[i]),float(scores[j]),gate)
        if evidence is None:continue
        new=deepcopy(new);new['annotation_method']=CONFIG['version']
        new['selection_provenance'].update(selection_route='bounded_phase_replacement',selection_score=float(scores[i]),parent_priority=float(scores[i]),priority_basis='Development annotation agreement plus bounded joint DNA phase evidence; not biological activity',replaced_anchor_id=old['candidate_id'],replaced_anchor_units=len(old['units']),phase_evidence=evidence,reference_used_at_inference=False,score_is_probability=False)
        selected.remove(old);selected.append(new);replacements.append(dict(new_candidate_id=new['candidate_id'],old_candidate_id=old['candidate_id'],**evidence))
    initial_decisions=audit.pop('decisions')
    audit.update(selected_arrays=len(selected),selected_units=sum(len(c['units']) for c in selected),selected=[c['selection_provenance'] for c in selected],initial_anchor_stage_decisions=initial_decisions,phase_replacements=replacements,final_selected_candidate_ids=[c['candidate_id'] for c in selected],selection_policy=CONFIG['selection_policy'],allow_extensions=bool(allow_extensions),phase_config=PHASE_CONFIG)
    return selected,audit


def select_candidates(calls,scores,gate,*,allow_extensions=None,baseline_calls=(),selection_policy=JOINT_SELECTION_POLICY):
    """Use a declared policy; keep the historical anchor policy for ablation."""
    if selection_policy==JOINT_SELECTION_POLICY:
        return select_free_candidates(calls,scores,gate)
    if selection_policy in (ANCHORED_SELECTION_POLICY, CONFIG['selection_policy']):
        return select_anchored_candidates(calls,scores,gate,allow_extensions=allow_extensions,baseline_calls=baseline_calls)
    raise ValueError('Unknown local selection policy: '+str(selection_policy))
