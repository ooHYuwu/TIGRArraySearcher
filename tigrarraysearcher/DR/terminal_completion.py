"""One-pass completion of locally witnessed weak terminal guides.

The V2 model remains fixed. An omitted guide may enter only if an original
DNA-derived local path contains it immediately beside two consecutive guides
already selected in that model. Witnesses use exact box geometry, never path
counts. Added guides cannot witness further additions. A conditional DAG
maximizes the number of these bounded proposals, then the unchanged profile
objective. This is explicit weak evidence, not calibrated confidence.
"""
from collections import defaultdict
from tigrarraysearcher.record_copy import clone_record as deepcopy
from math import log2
import hashlib,json
from . import family_profile as p
from ..nucleotides import DNA_COMPLEMENT
from .family_assembly import _best_seed, _path_model, _role_key
from .guide_assembly import _nodes, _oriented_unit


def _source_triples(sequence,hypotheses):
    triples=defaultdict(dict)
    for call in hypotheses:
        e=call['evidence'];family=(call['strand'],e['C_consensus'],e['D_consensus'])
        # This witness index reads only coordinates. Reversing/copying whole
        # annotations and DNA for every occurrence is unnecessary. Project
        # exactly the same role/core coordinates without materializing units.
        entries=[]
        for unit in call['units']:
            parts=unit['segments'];core=unit['guide_core']
            if family[0]=='-':
                n=len(sequence)
                key=tuple((r,n-parts[r]['end'],n-parts[r]['start']) for r in ('C1','D1','C2','D2'))
                entries.append((n-core['end'],n-core['start'],key))
            else:
                key=tuple((r,parts[r]['start'],parts[r]['end']) for r in ('C1','D1','C2','D2'))
                entries.append((core['start'],core['end'],key))
        entries.sort(key=lambda item:item[0])
        keys=[entry[2] for entry in entries]
        origin=entries[0][0] if entries else 0
        normalized=[[(r,a-origin,b-origin) for r,a,b in key] for key in keys]
        source=dict(source_local_path_guide_count=len(entries),source_mode=[e['spacer_seed_length'],e['connector_seed_length']],
            source_local_path_core_span_oriented0=[entries[0][0],entries[-1][1]] if entries else [],
            source_local_path_relative_roles_sha256=hashlib.sha256(json.dumps(normalized,separators=(',',':')).encode()).hexdigest())
        for i in range(len(keys)-2):
            signature=tuple(keys[i:i+3])
            # Identical geometry has one vote, regardless of duplicated modes.
            previous=triples[family].get(signature)
            rank=lambda x:(-x['source_local_path_guide_count'],x['source_mode'],x['source_local_path_relative_roles_sha256'])
            if previous is None or rank(source)<rank(previous):
                triples[family][signature]=dict(role_keys=signature,**source)
    return triples


def _proposals(nodes,selected,triples):
    by_role={_role_key(n):n for n in nodes}
    selected=sorted(selected,key=lambda n:n['start'])
    chosen={_role_key(n) for n in selected}
    adjacent={(_role_key(a),_role_key(b)) for a,b in zip(selected,selected[1:])}
    admitted={}
    for triple,source in sorted(triples.items()):
        for candidate,anchors in ((triple[0],triple[1:]),(triple[2],triple[:2])):
            if candidate in chosen or anchors not in adjacent or candidate not in by_role:continue
            node=by_role[candidate]
            if any(node['start']<old['end'] and old['start']<node['end'] for old in selected):continue
            admitted.setdefault(candidate,[]).append(source)
    return [by_role[k] for k in sorted(admitted)],admitted


def _emission(node,profile):
    parts=node['unit']['segments']
    return node['score']+p._alignment_score(parts['connection2']['sequence'],profile['loop_profile'])-sum(abs(len(parts[r]['sequence'])-profile['seed_spacer']) for r in ('spacer1','spacer2'))


def _connection(a,b,sequence,profile):
    gap=b['start']-a['end']
    return (p._alignment_score(sequence[a['end']:b['start']],profile['edge_profile'])
            if gap<=10 else -log2(1+gap/profile['typical_period']))


def _completion_dag(proposed,original,sequence,profile):
    """Exact count/profile lexicographic optimum with original guides fixed."""
    original=sorted(original,key=lambda n:n['start']);additions=[]
    for left,right in zip([None]+original,original+[None]):
        candidates=sorted((n for n in proposed if (left is None or n['start']>=left['end']) and (right is None or n['end']<=right['start'])),key=lambda n:(n['end'],n['start'],n['tie_key']))
        values=[];paths=[]
        for i,node in enumerate(candidates):
            value=(1,_emission(node,profile)+(_connection(left,node,sequence,profile) if left else 0));path=(i,)
            for j,old in enumerate(candidates[:i]):
                if old['end']>node['start']:continue
                alternative=(values[j][0]+1,values[j][1]+_emission(node,profile)+_connection(old,node,sequence,profile))
                if alternative>value:value=alternative;path=paths[j]+(i,)
            values.append(value);paths.append(path)
        best=(0,_connection(left,right,sequence,profile) if left and right else 0);path=()
        for i,node in enumerate(candidates):
            value=(values[i][0],values[i][1]+(_connection(node,right,sequence,profile) if right else 0))
            if value>best:best=value;path=paths[i]
        additions.extend(candidates[i] for i in path)
    return sorted(original+additions,key=lambda n:n['start']),additions


def _score(nodes,sequence,profile):
    return sum(_emission(n,profile) for n in nodes)+sum(_connection(a,b,sequence,profile) for a,b in zip(nodes,nodes[1:]))


def assemble_hypotheses(sequence,hypotheses):
    result=p.assemble_hypotheses(sequence,hypotheses)
    triples=_source_triples(sequence,hypotheses);groups=defaultdict(list)
    for node in _nodes(sequence,hypotheses):groups[node['family']].append(node)
    total_proposals=total_added=0;outputs=[]
    for old in result['calls']:
        evidence=old['evidence'];family=(old['strand'],evidence['C_consensus'],evidence['D_consensus'])
        physical=groups[family];physical_role={_role_key(n):n for n in physical}
        nodes=[dict(n,start=n['unit']['guide_core']['start'],end=n['unit']['guide_core']['end']) for n in physical]
        by_role={_role_key(n):n for n in nodes}
        original=sorted((by_role[_role_key({'unit':_oriented_unit(u,family[0],len(sequence))})] for u in old['units']),key=lambda n:n['start'])
        proposed,witnesses=_proposals(nodes,original,triples[family]);total_proposals+=len(proposed)
        seed,spacer,gap=_best_seed(sequence,family,{mode for n in physical for mode in n['modes']})
        dna=sequence if family[0]=='+' else sequence.translate(DNA_COMPLEMENT)[::-1]
        profile=p._learn(dna,seed,evidence['anchor_phase'],spacer,gap)
        selected,added=_completion_dag(proposed,original,dna,profile);total_added+=len(added)
        if not added:
            outputs.append(old);continue
        selected_physical=sorted((physical_role[_role_key(n)] for n in selected),key=lambda n:n['start'])
        model=_path_model(sequence,selected_physical,family,evidence['anchor_phase'],seed,evidence['source_local_path_count'])
        # Preserve phase/profile metadata; recompute geometry- and members-based fields.
        geometry_fields=set(model['evidence'])
        model['evidence'].update({k:deepcopy(v) for k,v in evidence.items() if k not in geometry_fields})
        details=[]
        for node in added:
            key=_role_key(node);physical_node=physical_role[key]
            one=sorted(original+[node],key=lambda n:n['start'])
            details.append(dict(core_oriented0=[node['start'],node['end']],core_input0=[physical_node['start'],physical_node['end']],
                role_key_oriented0=key,box_score=node['score'],global_profile_emission=_emission(node,profile),
                global_profile_increment_if_added_alone=_score(one,dna,profile)-_score(original,dna,profile),
                witnesses_oriented0=witnesses[key],status='weak_terminal_guide_supported_by_two_original_selected_neighbors'))
        model['evidence'].update(terminal_completion=dict(iterations=1,recursive=False,original_members=len(original),proposals=len(proposed),added=len(added),
            objective='maximize witnessed nonconflicting completions; unchanged profile objective breaks ties',
            original_profile_score=_score(original,dna,profile),completed_profile_score=_score(selected,dna,profile),units=details),
            joint_selection_score=_score(selected,dna,profile),conditional_optimization='V2 selected guides fixed; one-pass witnessed terminal completion count then profile conditional DAG',
            score_definition=evidence['score_definition'],
            assembly_selection='V2 conditional profile DAG followed by one-pass two-neighbor witnessed terminal completion; at most two per strand/C/D family',
            phase_ranking='V2 phase ranking preserved before completion; completed profile score does not rerank phases',
            independent_spacer_audit=p.audit_spacers(model))
        outputs.append(model)
    result['calls']=outputs
    result['diagnostics'].update(terminal_completion_proposals=total_proposals,terminal_completion_added=total_added,
        selection_version='v4 one-pass two-neighbor local-path terminal completion; weak evidence; no labels')
    return result
