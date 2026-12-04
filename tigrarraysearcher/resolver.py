"""Sequence-only cross-architecture final-call resolution.

Identical complete guide-role geometries are one physical unit. Arrays can be
merged only if their shared roles agree and every distinct remaining guide core
is disjoint. Thus half-period phase alternatives are never silently unioned.
The returned ``mixed`` label means support from both structural routes; it is
not a new biological array class or a posterior probability.
"""
from __future__ import annotations

import hashlib
import heapq
import json
from collections import Counter, defaultdict
from tigrarraysearcher.record_copy import clone_record as deepcopy
from dataclasses import replace

from .annotations import Candidate, core_interval, unit_parts

VERSION = "compatible-guide-role-merge-v2-local-coherence-guard"
PRIORITY_DESCRIPTION = (
    "Shared DNA rule for incompatible explanations: largest local complete-unit "
    "path (neighbor whole-unit gaps -10..10 nt), exact duplicated C/D fraction, "
    "modal S1/S2 length fraction, then distinct S1/S2 count. These are explicit "
    "algorithmic evidence, not calibrated probabilities or branch ranker scores."
)

# Frozen before the all-competition replay. No fitted threshold, label, source
# identifier or legacy output is read by this rule.
GUARD_DESCRIPTION = (
    "Cross-architecture whole-array competition only: a larger local path may "
    "not remove an array with a strict majority of completely nonoverlapping "
    "cores when that array has strictly higher exact duplicated-box and modal "
    "two-spacer-length fractions, and no fewer distinct spacers. All remaining "
    "ranking and core-conflict decisions retain the original DNA rule."
)


def role_signature(unit, strand):
    parts = unit_parts(unit)
    connector = parts.get("internal", parts.get("connection2"))
    if connector is None:
        raise ValueError("Final guide unit lacks resolved connector geometry")
    ordered = [(role,parts[role]) for role in ("C1","spacer1","D1")]
    ordered += [("connector",connector)]
    ordered += [(role,parts[role]) for role in ("C2","spacer2","D2")]
    return strand,tuple((r,p["start"],p["end"],p["sequence"]) for r,p in ordered)


def overlaps(a,b):
    x,y = core_interval(a); z,w = core_interval(b)
    return min(y,w)-max(x,z)


def _family(call):
    c,d = Counter(),Counter()
    for u in call.units:
        p = unit_parts(u)
        c.update((p["C1"]["sequence"],p["C2"]["sequence"]))
        d.update((p["D1"]["sequence"],p["D2"]["sequence"]))
    return {k for k,v in c.items() if v==max(c.values())}, {k for k,v in d.items() if v==max(d.values())}


def _pair_relation(first,second):
    shared, phase_conflicts = [],[]
    if first.record_key != second.record_key:
        return dict(shared=[], phase_conflicts=[], mergeable=False)
    for i,u in enumerate(first.units):
        for j,v in enumerate(second.units):
            overlap = overlaps(u,v)
            if overlap <= 0: continue
            if role_signature(u,first.strand) == role_signature(v,second.strand):
                shared.append((i,j))
            else:
                phase_conflicts.append(dict(first_unit=i,second_unit=j,overlap_nt=overlap,
                                           first_core=core_interval(u),second_core=core_interval(v)))
    c,d = _family(first); e,f = _family(second)
    return dict(shared=shared,phase_conflicts=phase_conflicts,
                mergeable=bool(shared) and not phase_conflicts and first.strand==second.strand and bool(c&e) and bool(d&f))


def _dna_priority(candidate):
    units = sorted(candidate.units,key=lambda u:(u["start"],u["end"]))
    largest = current = 1
    for a,b in zip(units,units[1:]):
        current = current+1 if -10 <= b["start"]-a["end"] <= 10 else 1
        largest = max(largest,current)
    exact = 0
    profiles = Counter()
    s1,s2 = set(),set()
    for u in units:
        p = unit_parts(u)
        exact += p["C1"]["sequence"]==p["C2"]["sequence"] and p["D1"]["sequence"]==p["D2"]["sequence"]
        a,b = p["spacer1"]["sequence"],p["spacer2"]["sequence"]
        profiles[(len(a),len(b))] += 1
        s1.add(a);s2.add(b)
    priority = (float(largest),exact/len(units),max(profiles.values())/len(units),float(min(len(s1),len(s2))))
    return priority,dict(largest_local_complete_unit_path=largest, exact_duplicated_box_fraction=priority[1],
                        modal_two_spacer_length_fraction=priority[2], minimum_distinct_spacers=int(priority[3]))


def _oriented_key(candidate):
    """Deterministic tie geometry that transforms with RC, not '+' preference."""
    start = min(u["start"] for u in candidate.units)
    end = max(u["end"] for u in candidate.units)
    def bounds(a,b): return (a-start,b-start) if candidate.strand=="+" else (end-b,end-a)
    rows = []
    for u in candidate.units:
        parts = tuple(sorted((r,*bounds(p["start"],p["end"]),p["sequence"]) for r,p in unit_parts(u).items()))
        rows.append((*bounds(u["start"],u["end"]),parts))
    return candidate.architecture,tuple(sorted(rows))


def _local_coherence_guard(higher, lower):
    """Return evidence only for a narrow reversal of the original priority.

    `higher` precedes `lower` under the original DNA priority. The guard neither
    merges incompatible roles nor constructs residual units. It only prevents
    an unrelated local run from outweighing the other array's coherent,
    predominantly nonconflicting members.
    """
    if higher.record_key != lower.record_key or higher.architecture == lower.architecture:
        return None
    hp, he = _dna_priority(higher)
    lp, le = _dna_priority(lower)
    if not (hp[0] > lp[0] and lp[1] > hp[1] and lp[2] > hp[2] and lp[3] >= hp[3]):
        return None
    relation = _pair_relation(higher, lower)
    if relation["mergeable"]:
        return None
    nonconflicting = 0
    blocking_pairs = []
    for i, u in enumerate(lower.units):
        a, b = core_interval(u)
        any_overlap = False
        for j, v in enumerate(higher.units):
            x, y = core_interval(v)
            overlap = min(b, y) - max(a, x)
            if overlap > 0:
                any_overlap = True
                # Exactly the conflict criterion used by the original final
                # selection below, not reciprocal80 reference matching.
                if 2 * overlap >= min(b - a, y - x):
                    blocking_pairs.append(dict(protected_unit=i, other_unit=j,
                                               protected_core=(a, b), other_core=(x, y),
                                               overlap_nt=overlap))
        nonconflicting += not any_overlap
    if not blocking_pairs or 2 * nonconflicting <= len(lower.units):
        return None
    return dict(protected_candidate_id=lower.candidate_id,
                originally_higher_candidate_id=higher.candidate_id,
                protected_priority=list(lp), originally_higher_priority=list(hp),
                protected_evidence=le, originally_higher_evidence=he,
                protected_units=len(lower.units),
                protected_completely_nonoverlapping_units=nonconflicting,
                blocking_pairs=blocking_pairs)


def _guarded_order(ranked):
    """Stable topological order of the original ranking and narrow guard edges.

    Every added edge goes from a strictly larger exact-box fraction to a
    strictly smaller one (and also from a larger modal-length fraction).
    Therefore these edges cannot form a cycle. The heap preserves the original
    ranking among currently eligible candidates; without an edge it is exactly
    the old ranking.
    """
    successors = defaultdict(set)
    indegree = [0] * len(ranked)
    by_record = defaultdict(list)
    evidence = []
    for index, candidate in enumerate(ranked):
        for previous in by_record[candidate.record_key]:
            guard = _local_coherence_guard(ranked[previous], candidate)
            if guard is None:
                continue
            successors[index].add(previous)
            indegree[previous] += 1
            evidence.append(dict(candidate_id=candidate.candidate_id,
                                 source_file=candidate.record_key[0],
                                 fasta_id=candidate.record_key[1],
                                 decision="local_coherence_priority_guard",
                                 reasons=["majority_nonconflicting_members_and_strict_coherence_dominance"],
                                 guard_description=GUARD_DESCRIPTION,
                                 method=VERSION, **guard))
        by_record[candidate.record_key].append(index)
    ready = [i for i, n in enumerate(indegree) if n == 0]
    heapq.heapify(ready)
    ordered = []
    while ready:
        index = heapq.heappop(ready)
        ordered.append(ranked[index])
        for other in sorted(successors[index]):
            indegree[other] -= 1
            if indegree[other] == 0:
                heapq.heappush(ready, other)
    if len(ordered) != len(ranked):
        raise RuntimeError("Strict coherence priority constraints unexpectedly form a cycle")
    return ordered, evidence


def _merged(group):
    records = {c.record_key for c in group}; strands = {c.strand for c in group}
    if len(records)!=1 or len(strands)!=1: raise ValueError("Mixed merge requires one input record/strand")
    strand = group[0].strand
    choices = defaultdict(list)
    for c in group:
        for i,u in enumerate(c.units): choices[role_signature(u,strand)].append((c,i,u))
    units = []
    for values in choices.values():
        # Keep one complete geometry. Actual accepted Stem arms retain resolved
        # structure beyond the common core; no synthetic boundary is created.
        def preference(value):
            c,i,u = value; p = unit_parts(u)
            arm_nt = sum(len(p[x]["sequence"]) for x in ("left_arm","right_arm") if x in p)
            return (int("left_arm" in p and "right_arm" in p),arm_nt,u["end"]-u["start"],u.get("sequence",""))
        c,i,u = max(values,key=preference)
        u = deepcopy(u)
        u.pop("unit_index",None)
        u["geometry_architecture"] = c.architecture
        u["supporting_architectures"] = sorted({a.architecture for a,j,v in values})
        u["member_sources"] = sorted([dict(candidate_id=a.candidate_id,architecture=a.architecture,source_unit_index0=j) for a,j,v in values], key=lambda x:(x["architecture"],x["candidate_id"],x["source_unit_index0"]))
        units.append(u)
    units.sort(key=lambda u:(u["start"],u["end"]))
    for i,u in enumerate(units):
        if any(overlaps(u,v)>0 for v in units[:i]):
            raise ValueError("Incompatible/overlapping guide phases cannot coexist inside a mixed array")
    start,end = min(u["start"] for u in units),max(u["end"] for u in units)
    dna = [None]*(end-start)
    for c in group:
        payload = c.payload
        if "sequence_forward" not in payload: raise ValueError("Merge requires source DNA sequence_forward on every call")
        if len(payload["sequence_forward"]) != payload["end"]-payload["start"]: raise ValueError("Invalid source array DNA span")
        lo,hi = max(start,payload["start"]),min(end,payload["end"])
        for position in range(lo,hi):
            base = payload["sequence_forward"][position-payload["start"]]
            if dna[position-start] not in (None,base): raise ValueError("Conflicting source DNA in same-record merge")
            dna[position-start] = base
    if any(base is None for base in dna): raise ValueError("Incomplete DNA for merged array span")
    sequence = "".join(dna)
    blocks = []
    for index,u in enumerate(units):
        a,b = core_interval(u)
        if not blocks or a-blocks[-1]["core_end0"] > 800:
            blocks.append(dict(start=u["start"],end=u["end"],core_start0=a,core_end0=b,unit_indices0=[]))
        block = blocks[-1]
        block["end"] = max(block["end"],u["end"]);block["core_end0"] = max(block["core_end0"],b)
        block["unit_indices0"].append(index)
    gaps = []
    for a,b in zip(units,units[1:]):
        if a["end"] < b["start"]:
            gaps.append(dict(start=a["end"],end=b["start"],sequence_forward=sequence[a["end"]-start:b["start"]-start],
                             kind="observed_unannotated_gap",inferred_missing_guides=0))
    signature = json.dumps((strand,[role_signature(u,strand) for u in units]),separators=(",",":"))
    cid = "mixed:"+hashlib.sha256(signature.encode()).hexdigest()[:20]
    digests = {c.payload.get("input_sequence_sha256") for c in group}
    if len(digests)!=1: raise ValueError("Input content hashes disagree between branches")
    payload = dict(architecture="mixed",strand=strand,start=start,end=end,units=units,
                   sequence_forward=sequence,subarrays=blocks,interruptions=gaps,
                   input_sequence_sha256=next(iter(digests)),
                   supporting_architectures=sorted({c.architecture for c in group}),
                   architecture_interpretation="Both accepted structural routes support this one role-compatible physical array; mixed is not a new biological class.",
                   selection_provenance=dict(method=VERSION,source_candidates=sorted(c.candidate_id for c in group),
                                             raw_parent_units=sum(len(c.units) for c in group),deduplicated_units=len(units),
                                             unit_geometry_policy="Keep actual accepted Stem arm geometry for identical core roles; otherwise retain actual sole geometry.",
                                             all_distinct_guide_cores_disjoint=True))
    candidate = Candidate(cid,group[0].record_key,"mixed",strand,units,(0.,0.,0.,0.),payload=payload)
    priority,evidence = _dna_priority(candidate)
    payload["selection_provenance"]["shared_DNA_priority_evidence"] = evidence
    return replace(candidate,priority=priority)


def resolve_candidates(candidates):
    """Return one physical annotation set and explicit source/competition audit.

    Inputs must already be accepted branch calls. No references, learned label
    tables or branch score comparison are used here. Incompatible-phase arrays
    compete whole; we never export an unvalidated <4-member residual.
    """
    candidates = list(candidates)
    if any(not c.accepted for c in candidates): raise ValueError("Resolver expects admitted branch calls only")
    if len({(c.record_key,c.candidate_id) for c in candidates}) != len(candidates): raise ValueError("Duplicate input candidate IDs")
    adjacency = defaultdict(set); audit = []; by_record=defaultdict(list)
    for i,c in enumerate(candidates): by_record[c.record_key].append(i)
    for indices in by_record.values():
        for number,i in enumerate(indices):
            c=candidates[i]
            for j in indices[:number]:
                d=candidates[j]
                if c.architecture == d.architecture: continue
                relation = _pair_relation(c,d)
                if relation["mergeable"]: adjacency[i].add(j);adjacency[j].add(i)
                if relation["phase_conflicts"]:
                    audit.append(dict(candidate_id=c.candidate_id,source_file=c.record_key[0],fasta_id=c.record_key[1],
                                      decision="merge_blocked",other_candidate_id=d.candidate_id,
                                      reasons=["incompatible_partial_guide_phase_or_role_overlap"],
                                      shared_identical_role_units=len(relation["shared"]),phase_conflicts=relation["phase_conflicts"],method=VERSION))
    unseen = set(range(len(candidates))); groups=[]
    while unseen:
        seed = min(unseen); component={seed};pending=[seed];unseen.remove(seed)
        while pending:
            i=pending.pop()
            for j in adjacency[i]&unseen:
                unseen.remove(j);component.add(j);pending.append(j)
        # A transitive component may introduce incompatible nonadjacent calls.
        group = [candidates[i] for i in sorted(component)]
        bad = any(_pair_relation(c,d)["phase_conflicts"] for i,c in enumerate(group) for d in group[:i])
        groups.extend([[c] for c in group] if bad else [group])
    resolved=[]
    for group in groups:
        if len(group)>1:
            candidate = _merged(group)
            for c in group:
                audit.append(dict(candidate_id=c.candidate_id,source_file=c.record_key[0],fasta_id=c.record_key[1],
                                  decision="merged",selected_candidate_id=candidate.candidate_id,
                                  reasons=["identical_guide_role_anchor_and_disjoint_remaining_cores"],method=VERSION))
        else:
            c=group[0]; priority,evidence=_dna_priority(c)
            candidate=replace(c,priority=priority)
        resolved.append(candidate)
    ranked=sorted(resolved,key=lambda c:(c.record_key,tuple(-x for x in c.priority),_oriented_key(c),c.candidate_id))
    ranked,guard_audit=_guarded_order(ranked)
    audit.extend(guard_audit)
    selected=[]; retained_by_record=defaultdict(list)
    for c in ranked:
        blockers=[]
        for d in retained_by_record[c.record_key]:
            for u in c.units:
                for v in d.units:
                    overlap=overlaps(u,v);a,b=core_interval(u);x,y=core_interval(v)
                    if overlap>0 and 2*overlap>=min(b-a,y-x): blockers.append((d,(a,b),(x,y),overlap))
        priority,evidence=_dna_priority(c)
        row=dict(candidate_id=c.candidate_id,source_file=c.record_key[0],fasta_id=c.record_key[1],method=VERSION,
                 priority=list(priority),priority_basis=PRIORITY_DESCRIPTION,shared_DNA_priority_evidence=evidence)
        if blockers:
            d,a,b,overlap=blockers[0]
            row.update(decision="excluded",selected_candidate_id=d.candidate_id,reasons=["incompatible_phase_or_role_competition"],
                       conflicting_core_intervals=[a,b],overlap_nt=overlap,
                       discarded_nonconflicting_units=sum(not any(overlaps(u,v)>0 for blocker in retained_by_record[c.record_key] for v in blocker.units) for u in c.units))
        else:
            selected.append(c);retained_by_record[c.record_key].append(c);row.update(decision="selected",reasons=["accepted_role_compatible_array_without_selected_core_conflict"])
        audit.append(row)
    selected.sort(key=lambda c:(c.record_key,c.cores,c.geometry_key))
    return selected,audit
