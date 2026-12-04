"""Score guide transitions using loop and edge profiles from each seed phase."""
from collections import Counter, defaultdict
from functools import lru_cache
from math import log2
from tigrarraysearcher.native import solve_local as _native_solve

from . import family_assembly as base
from .guide_assembly import _nodes
from tigrarraysearcher.nucleotides import DNA_COMPLEMENT, shannon_entropy


def _connection_profile(strings):
    if not strings:
        return dict(copies=0, outer_pair_fraction=0., outer_pair_weight=0., paired_depth=0)
    pairs = {"AT", "TA", "GC", "CG", "GT", "TG"}
    maximum = min(map(len, strings)) // 2
    fractions = [sum(s[i] + s[-i-1] in pairs for s in strings) / len(strings)
                 for i in range(maximum)]
    depth = 0
    for fraction in fractions:
        if fraction < .7:
            break
        depth += 1
    return {"paired_depth": depth, "nested_pair_fractions": fractions,
            "outer_pair_fraction": fractions[0] if fractions else 0.,
            "outer_pair_weight": sum(1. if s[0] + s[-1] in {"AT", "TA", "CG", "GC"}
                                     else .5 if s[0] + s[-1] in {"GT", "TG"} else 0.
                                     for s in strings) / len(strings),
            "copies": len(strings)}


def spacer_profile(sequences):
    columns = list(zip(*sequences))
    entropies = [shannon_entropy(column) for column in columns]
    return {
        "copies": len(sequences), "distinct": len(set(sequences)),
        "distinct_fraction": len(set(sequences)) / len(sequences),
        "mean_site_entropy": sum(entropies) / len(columns) if columns else 0.0,
        "informative_sites": sum(h >= .7 for h in entropies),
        "mean_sequence_entropy": sum(map(shannon_entropy, sequences)) / len(sequences),
        "identity": sum(max(Counter(c).values()) / len(c) for c in columns) / len(columns) if columns else 0.0,
        "consensus": "".join(Counter(c).most_common(1)[0][0] for c in columns),
        "lengths": sorted(set(map(len, sequences))),
    }


def audit_spacers(model):
    """Record the same spacer checks before and after terminal completion."""
    profiles = {}
    reasons = []
    for name in ('spacer1', 'spacer2'):
        texts = [u['segments'][name]['sequence'] for u in model['units']]
        audit = spacer_profile(texts)
        audit['unknown_base_count'] = sum(base not in 'ACGT' for text in texts for base in text)
        passed = (audit['distinct'] >= 3 and audit['distinct_fraction'] >= .4
                  and audit['informative_sites'] >= 3 and audit['mean_site_entropy'] >= .65
                  and audit['mean_sequence_entropy'] >= 1.2)
        audit['passes_existing_general_spacer_subcheck'] = passed
        if not passed:
            reasons.append(name + '_insufficient_independent_sequence_information')
        if audit['unknown_base_count']:
            reasons.append(name + '_contains_unresolved_bases')
        profiles[name] = audit
    return dict(profiles=profiles, reasons=reasons,
                source='tigrfinder.dual_validation general-route spacer subcheck only',
                used_to_filter_or_rank=False, full_validator_not_run=True)


def _profile(strings):
    width=len(strings[0]) if strings else 0
    assert all(len(s)==width for s in strings)
    columns=[]
    for i in range(width):
        counts={b:0.5 for b in 'ACGT'}
        for text in strings:
            if text[i] in counts:counts[text[i]]+=1
        total=sum(counts.values())
        columns.append({b:log2(v/total/.25) for b,v in counts.items()})
    return columns


def _alignment_score(text,profile):
    """Profile likelihood ratio with explicit 2-bit insertion/deletion cost.

    Observed IUPAC contributes zero emission information, never an imputed
    matching base. The exact seed learns equal-length connectors; this global
    alignment permits actual variants without requiring an exact gap mode.
    """
    previous=[-2.0*i for i in range(len(text)+1)]
    for column_index,column in enumerate(profile,1):
        current=[-2.0*column_index]
        for j,symbol in enumerate(text,1):
            current.append(max(previous[j-1]+column.get(symbol,0.0),
                               previous[j]-2.0,current[j-1]-2.0))
        previous=current
    return previous[-1]


def _learn(sequence,seed,phase,spacer,gap):
    connectors=[sequence[a['end']:b['start']] for a,b in zip(seed,seed[1:])]
    loops=[s for i,s in enumerate(connectors) if i%2==phase]
    edges=[s for i,s in enumerate(connectors) if i%2!=phase]
    lp,ep = _connection_profile(loops), _connection_profile(edges)
    asymmetry=ep['outer_pair_weight']-lp['outer_pair_weight']
    return dict(loop_profile=_profile(loops),edge_profile=_profile(edges),
        loop_strings=loops,edge_strings=edges,seed_spacer=spacer,seed_gap=gap,
        typical_period=2*(spacer+5+gap),loop_pairing=lp,edge_pairing=ep,
        pairing_asymmetry=asymmetry,
        pairing_supported_phase=ep['copies']>=3 and ep['outer_pair_fraction']>=.7 and asymmetry>=.3)


def _solve(nodes,forced,sequence,profile,use_profiles):
    forced=sorted(forced,key=lambda n:(n['start'],n['end']))
    forced_keys={base._role_key(n) for n in forced}
    optional=[n for n in nodes if base._role_key(n) not in forced_keys and
        not any(n['start']<f['end'] and f['start']<n['end'] for f in forced)]
    @lru_cache(maxsize=None)
    def emission(role_key):
        node=by_role[role_key]
        if not use_profiles:return node['score']
        parts=node['unit']['segments']
        length_penalty=sum(abs(len(parts[name]['sequence'])-profile['seed_spacer']) for name in ('spacer1','spacer2'))
        return node['score']+_alignment_score(parts['connection2']['sequence'],profile['loop_profile'])-length_penalty
    @lru_cache(maxsize=None)
    def connection(a_end,b_start):
        if not use_profiles:return 0.0
        gap=b_start-a_end
        if gap<=10:
            return _alignment_score(sequence[a_end:b_start],profile['edge_profile'])
        # The actual DNA is retained as an interruption. Its description cost
        # grows with length, but no threshold removes a reference or gap.
        return -log2(1.0+gap/profile['typical_period'])
    by_role={base._role_key(n):n for n in nodes}
    intervals=list(zip([None]+forced,forced+[None]))
    selected=list(forced)
    total=sum(emission(base._role_key(n)) for n in forced)
    for left,right in intervals:
        low=left['end'] if left else -1
        high=right['start'] if right else float('inf')
        local=sorted((n for n in optional if n['start']>=low and n['end']<=high),
                     key=lambda n:(n['end'],n['start'],n['tie_key']))
        if _native_solve is not None and use_profiles:
            scores=[emission(base._role_key(node)) for node in local]
            indices,best=_native_solve(local,scores,left,right,connection,profile['typical_period'])
            total+=best
            selected.extend(local[i] for i in indices)
            continue
        values=[];paths=[];frontier=[]
        for i,node in enumerate(local):
            score=emission(base._role_key(node))
            best=score+(connection(left['end'],node['start']) if left else 0.0)
            path=(i,)
            # For equal predecessor ends, every future connection has exactly
            # the same score. A state whose value is no greater than an
            # earlier state's cannot improve any later transition. Keep only
            # strictly increasing values at each end, in original index order.
            # This uses no epsilon approximation: the original transition
            # arithmetic and >best+1e-10 tie rule remain below unchanged.
            for j in frontier:
                old=local[j]
                if old['end']>node['start']:continue
                value=values[j]+score+connection(old['end'],node['start'])
                if value>best+1e-10:
                    best=value;path=paths[j]+(i,)
            values.append(best);paths.append(path)
            if not frontier or local[frontier[-1]]['end']!=node['end'] or best>values[frontier[-1]]:
                frontier.append(i)
        best=connection(left['end'],right['start']) if left and right else 0.0
        path=()
        for i,node in enumerate(local):
            score=values[i]+(connection(node['end'],right['start']) if right else 0.0)
            if score>best+1e-10:
                best=score;path=paths[i]
        total+=best
        selected.extend(local[i] for i in path)
    return sorted(selected,key=lambda n:(n['start'],n['end'])),total


def assemble_hypotheses(sequence,hypotheses,*,use_profiles=True,include_singletons=True):
    eligible=hypotheses if include_singletons else [m for m in hypotheses if len(m['units'])>=2]
    nodes=_nodes(sequence,eligible);groups=defaultdict(list)
    for node in nodes:groups[node['family']].append(node)
    calls=[];families=[]
    for family,physical in sorted(groups.items()):
        modes={mode for n in physical for mode in n['modes']}
        learned=base._best_seed(sequence,family,modes)
        if learned is None:continue
        seed,spacer,gap=learned
        strand=family[0]
        seq=sequence if strand=='+' else sequence.translate(DNA_COMPLEMENT)[::-1]
        local=[dict(n,start=n['unit']['guide_core']['start'],end=n['unit']['guide_core']['end']) for n in physical]
        by_role={base._role_key(n):n for n in local};physical_role={base._role_key(n):n for n in physical}
        outputs=[];seen=set();statuses=[]
        for phase in (0,1):
            keys=[base._seed_key(seed[i],seed[i+1]) for i in range(phase,len(seed)-1,2)]
            if not all(k in by_role for k in keys):
                statuses.append(dict(phase=phase,status='missing_required_seed_role_nodes'));continue
            profile=_learn(seq,seed,phase,spacer,gap)
            selected,score=_solve(local,[by_role[k] for k in keys],seq,profile,use_profiles)
            signature=tuple(base._role_key(n) for n in selected)
            if signature in seen or len(selected)<2:continue
            seen.add(signature)
            selected_physical=sorted((physical_role[base._role_key(n)] for n in selected),key=lambda n:n['start'])
            model=base._path_model(sequence,selected_physical,family,phase,seed,
                sum((m['strand'],m['evidence']['C_consensus'],m['evidence']['D_consensus'])==family for m in eligible))
            model['evidence'].update(joint_selection_score=score,
                score_definition=('box matches minus mismatches + learned loop/edge profile log2 odds vs uniform DNA - spacer length deviation - log2 interruption length cost' if use_profiles else 'box matches minus mismatches; singleton inclusion ablation'),
                conditional_optimization='exact additive DAG optimum given the longest exact-seed phase',
                profile_training=dict(loop_strings=profile['loop_strings'],edge_strings=profile['edge_strings'],
                    emission_pseudocount=.5,alignment_indel_cost_bits=2.,seed_spacer=spacer,seed_gap=gap),
                phase_pairing_evidence={k:profile[k] for k in ('edge_pairing','loop_pairing','pairing_asymmetry','pairing_supported_phase')},
                singleton_only_nodes_eligible=include_singletons,
                phase_ranking='native pairing-supported criterion first, then conditional objective; no functional claim')
            model['evidence']['independent_spacer_audit'] = audit_spacers(model)
            outputs.append(model)
        outputs.sort(key=lambda m:(-int(m['evidence']['phase_pairing_evidence']['pairing_supported_phase']),
                                   -m['evidence']['joint_selection_score'],m['evidence']['anchor_phase']))
        for rank,model in enumerate(outputs,1):model['evidence']['family_rank']=rank
        calls.extend(outputs)
        families.append(dict(family=family,node_count=len(local),output_models=len(outputs),phase_status=statuses))
    return dict(calls=calls,diagnostics=dict(path_hypotheses_generated=len(hypotheses),
        unique_guide_nodes=len(nodes),family_count=len(groups),selected_models=len(calls),max_per_family=2,
        include_singletons=include_singletons,use_anchor_profiles=use_profiles,families=families,
        reference_labels_used=False,limitations=['Anchor-phase conditional optimum, not joint optimum over all seeds',
            'Family and orientation selection remain unresolved','Profile objective is developmental and uncalibrated',
            'Input-wide compatible family model may contain separate local arrays']))
