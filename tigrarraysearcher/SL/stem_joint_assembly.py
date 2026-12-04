"""Bounded Stem family schedules, with explicit competing interpretations.

The sequential variant admission design is adapted from TIGRFinder
stem_loop.extend_search_with_variants (MIT, Copyright 2026 Lawrence Y Long).
The upstream module is tigrfinder/stem_loop.py in https://github.com/oohs/TIGRFinder.
The upstream copyright notice and MIT terms are in the root LICENSE.
TIGR-AS learns every C/D family from DNA, uses its actual arm register evidence,
and retains at most two explicitly competing full schedules plus exact-seed
and local-block support hypotheses. Reference labels are not accepted.
"""
from collections import Counter

from tigrarraysearcher.SL import stem_boxed_family as b


def _signature(p):
    return p[0][0],p[0][1],p[1][0],p[1][1],p[2]

def _precedes(p,q):
    """Monotone guide order, allowing partial core overlap.

    Both boxes-with-spacer intervals must remain distinct: the intersection may
    not contain a COMPLETE C-spacer-D interval of either member. This prevents
    same-member phase/boundary variants from being counted as extra members,
    while permitting different overlapping guides. No global biological claim
    that different guides must have disjoint RNA/DNA coordinates is made.
    """
    return p[1][0] < q[0][0] and p[1][1] < q[0][1]

def _compete(p,q):
    return not (_precedes(p,q) or _precedes(q,p))

def _joint_variants(proposals,seeds,c,d):
    """Maximum cardinality compatible extension, then family consistency.

    Integer lexicographic objectives avoid a fitted arbitrary tradeoff between
    counts and matching evidence. The objective is fixed before label scoring.
    """
    candidates=sorted((p for p in proposals if not any(_compete(p,s) for s in seeds)),key=lambda p:(p[1][1],p[0][0],_signature(p)))
    if not candidates:return []
    expected_internal=Counter(p[1][0]-p[0][1] for p in seeds).most_common(1)[0][0]
    dp=[]
    for i,p in enumerate(candidates):
        predecessors=[dp[j] for j,q in enumerate(candidates[:i]) if _precedes(q,p)]
        base,path=max(predecessors,key=lambda x:x[0],default=((0,0,0,0,0),()))
        box_mismatches=sum(x!=y for h in p[:2] for observed,expected in ((h[2],c),(h[3],d)) for x,y in zip(observed,expected))
        # Spacer lengths define the guide interval; loop length is a weaker
        # family feature, especially when only two exact seeds disagree.
        spacer_indels=sum(abs(h[4]-9) for h in p[:2])
        paired_support_quarters=round(4*p[2]*p[3])
        weight=(1,-box_mismatches,-spacer_indels,paired_support_quarters,-abs(p[1][0]-p[0][1]-expected_internal))
        use=(tuple(a+b for a,b in zip(base,weight)),path+(i,))
        # Stable tie-break preserves one schedule; alternatives stay auditable
        # in input evidence rather than multiplying complete model outputs.
        dp.append(use)
    return [candidates[i] for i in max(dp,key=lambda x:x[0])[1]]


def phase_schedule(sequence,index,cache,c,d,initial=None,all_proposals=None):
    """Reconsider the whole current schedule at each admission stage.

    Selection is deterministic longest-arm-first core scheduling (a heuristic,
    NOT a claimed global optimum). Previously selected members are not fixed.
    Unselected exact hits are not silently admitted into later variant classes.
    Each phase admits novel hits, then pairs only unused hits; this prevents the
    same C-spacer-D hit from supplying two phase members in one schedule.
    """
    if initial is None:
        initial=list(b._pairs_v3(sequence,index.get((c,d,9),()),cache,(c,d)))
    selected=b._select(initial);hits={h for p in selected for h in p[:2]};history=[]
    phases=[('C_substitution',b._variants(c)-{c},{d},(9,),8),
            ('D_substitution',{c},b._variants(d)-{d},(9,),8),
            ('C_and_D_substitution',b._variants(c)-{c},b._variants(d)-{d},(9,),13),
            ('spacer_indel',{c},{d},(8,10),13)]
    for name,cs,ds,lengths,minimum_arm in phases:
        new={h for cc in cs for dd in ds for sl in lengths for h in index.get((cc,dd,sl),())}-hits
        hits.update(new)
        used={h for p in selected for h in p[:2]}
        if new:
            available=hits-used
            if all_proposals is None:
                proposals=[p for p in b._pairs_v3(sequence,available,cache,(c,d)) if p[2]>=minimum_arm]
            else:
                # The complete family pair list is already in the same sorted
                # first/second-hit order. Each phase only restricts membership;
                # no pairing geometry or arm class changes between phases.
                proposals=[p for p in all_proposals if p[0] in available and p[1] in available and p[2]>=minimum_arm]
        else:
            proposals=[]
        before=len(selected)
        if proposals:selected=b._select(selected+proposals)
        history.append(dict(phase=name,new_hits=len(new),paired_proposals=len(proposals),members_before=before,members_after=len(selected),minimum_paired_arm=minimum_arm))
    return selected,history

def local_blocks(pairs,gap):
    blocks=[]
    for p in sorted(pairs,key=lambda p:p[0][0]):
        if not blocks or p[0][0]-p[2]-max(q[1][1]+q[2] for q in blocks[-1])>gap:blocks.append([p])
        else:blocks[-1].append(p)
    return blocks

def assemble_oriented(sequence,cfg=None):
    cfg=cfg or {};sequence=sequence.upper().replace('U','T');index=b._index(sequence,(8,9,10));cache=b.PairedArmCache(sequence,index);result=[];seen=set()
    for c,d,_ in sorted(k for k in index if k[2]==9):
        initial=list(b._pairs_v3(sequence,index[c,d,9],cache,(c,d)))
        seeds=b._select(initial)
        if not seeds or len(seeds)>1 and min(b._spacer_diversity_v3(sequence,seeds))<2:continue
        if hasattr(cache,'_family_pairs'):
            proposals=list(b._pairs_v3(sequence,None,cache,(c,d)))
        else:
            hits=[h for cc in sorted(b._variants(c)) for dd in sorted(b._variants(d)) for sl in (8,9,10) for h in index.get((cc,dd,sl),())]
            proposals=list(b._pairs_v3(sequence,hits,cache,(c,d)))
        phased,history=phase_schedule(sequence,index,cache,c,d,initial,proposals)
        anchored=sorted(seeds+_joint_variants(proposals,seeds,c,d),key=lambda p:p[0][0])
        schedules=[(phased,'sequential_admission_arm_schedule','primary'),(anchored,'exact_seed_conditional_DAG_schedule','competing_alternative'),(seeds,'independent_exact_seed_schedule','support_hypothesis')]
        for pairs,origin,role in list(schedules)[:2]:
            blocks=local_blocks(pairs,cfg.get('locus_gap',800))
            if len(blocks)>1:
                schedules.extend((block,origin+'_local_block','local_support_hypothesis') for block in blocks if len(block)>=3)
        for selected,origin,role in schedules:
            if len(selected)<3 or min(b._spacer_diversity_v3(sequence,selected))<2:continue
            selected=sorted(selected,key=lambda p:p[0][0]);key=tuple(_signature(p) for p in selected)
            if key in seen:continue
            seen.add(key)
            retained_seeds=[p for p in selected if all(h[2]==c and h[3]==d and h[4]==9 for h in p[:2])]
            call=b._call_v3(sequence,selected,c,d,retained_seeds,proposals,cfg,origin,cache)
            call.update(model_kind='jointly_assembled_stem_hypothesis',confidence_tier='review',hypothesis_scope=role)
            call['evidence'].update(assembly_algorithm='bounded_sequential_and_seed_conditional_schedules_v2',nomination_revision='joint_assembly_v2',
                family_bootstrap='DNA_observed_exact_seed_family_and_actual_paired_variant_members',
                schedule_role=role,competing_extended_schedule_limit_per_family=2,
                independent_exact_seed_model_limit_per_family=1,
                family_discovery_exact_seed_count=len(seeds),retained_exact_member_count=len(retained_seeds),
                additional_local_support_models='one per >=3-member physical block of each extended schedule; identical member geometries deduplicated',
                phase_history=history if origin.startswith('sequential') else [],
                seed_selection='longest_observed_arm_first_nonoverlapping_core_schedule',
                optimization_scope='sequential_whole_schedule_greedy_competition' if origin.startswith('sequential') else 'variant_DAG_optimum_conditional_on_fixed_seed_schedule' if origin.startswith('exact_seed') else 'independent_exact_seed_schedule',
                reference_labels_used=False,unit_overlap_policy='Within-unit roles partition DNA; partial overlap may occur only in seed-conditional alternative; competing schedules remain separate',
                alternative_processing='unresolved',model_is_single_local_array=len(call['subarrays'])==1,
                upstream_adaptation='TIGRFinder stem_loop.extend_search_with_variants (MIT)')
            call['evidence']['assembly_edges']=[dict(previous_core=dict(start=p[0][0],end=p[1][1]),next_core=dict(start=q[0][0],end=q[1][1]),
                guide_core_overlap_nt=max(0,p[1][1]-q[0][0]),whole_unit_overlap_nt=max(0,p[1][1]+p[2]-(q[0][0]-q[2])),
                unannotated_gap_nt=max(0,q[0][0]-q[2]-p[1][1]-p[2]),complete_guide_interval_reused=bool(set(p[:2])&set(q[:2])),
                edge_basis='actual_members_in_one_scheduled_family',transcriptional_continuity='unknown',alternative_processing='unresolved') for p,q in zip(selected,selected[1:])]
            result.append(call)
    return result
