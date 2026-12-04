"""Pair observed C/D-box hits and construct stem-loop family candidates.

Motifs are learned from this input, never a fixed biological motif whitelist.
The 5/8/13 paired-base compensation design was informed by the public
TIGRFinder Stem route and applies to observed C/D families.
No author annotations or reference coordinates are accepted by this module.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from statistics import mean, median
import numpy as np
from tigrarraysearcher.native import index_pairs as _native_pairs

_DNA=frozenset('ACGT')
_PAIR=frozenset(('AT','TA','CG','GC','GT','TG'))
_WC=frozenset(('AT','TA','CG','GC'))
_ROLES=('left_arm','C1','spacer1','D1','internal','C2','spacer2','D2','right_arm')


def _variants(word):
    return {word}|{word[:i]+b+word[i+1:] for i in range(len(word)) for b in 'ACGT' if b!=word[i]}


def _index(sequence, lengths):
    result=defaultdict(list)
    for length in lengths:
        for start in range(len(sequence)-length-4):
            c=sequence[start:start+3];d=sequence[start+3+length:start+5+length]
            if set(c+d)<=_DNA:
                result[c,d,length].append((start,start+5+length,c,d,length))
    return result



def _select(pairs):
    # Scheduling uses only real C1..D2 cores; outer arms may touch or overlap.
    selected=[]
    for p in sorted(pairs,key=lambda p:(-p[2],p[1][0]-p[0][1],p[0][0],p[1][1])):
        a,b=p[0][0],p[1][1]
        if not any(a<q[1][1] and b>q[0][0] for q in selected):selected.append(p)
    return sorted(selected,key=lambda p:(p[0][0],p[1][1]))


def _unit(sequence,pair,c,d,seed_keys):
    first,second,arm,support,wc,required=pair
    a,b=first[0],second[1]
    cuts=(a-arm,a,a+3,first[1]-2,first[1],second[0],second[0]+3,b-2,b,b+arm)
    parts={n:{'start':x,'end':y,'sequence':sequence[x:y]} for n,x,y in zip(_ROLES,cuts,cuts[1:])}
    mismatches=sum(x!=y for obs,exp in ((first[2],c),(second[2],c),(first[3],d),(second[3],d)) for x,y in zip(obs,exp))
    return {'start':a-arm,'end':b+arm,'segments':parts,'score':round(support+min(arm,10)*.025-mismatches*.02,4),
            'box_C':c,'box_D':d,'evidence':{'arm_length':arm,'pair_fraction':round(support,4),'wc_fraction':round(wc,4),
            'box_assignment':'sequence_learned_boxed_family','seed_length':0,'box_mismatches_to_consensus':mismatches,
            'box_variant_rescued':bool(mismatches),'discovery_route':'generic_boxed_family',
            'family_seed_member':(a,b) in seed_keys,'minimum_arm_for_variant_class':required,
            'arm_rule':'longest observed register with <=1 non-WC/GU pair; maximum 64 bases'}}


def _arm_v3(sequence, left, right, cache):
    key=(left,right)
    if key not in cache:
        length=misses=wc=gu=unknown=0
        for i in range(1,min(left,len(sequence)-right)+1):
            pair=sequence[left-i]+sequence[right+i-1]
            known=set(pair)<=_DNA
            if not known or pair not in _PAIR:
                if misses==1:break
                misses+=1
            wc+=known and pair in _WC
            gu+=known and pair in ('GT','TG')
            unknown+=not known
            length=i
        cache[key]=(length,(wc+.75*gu)/length if length else 0,wc/length if length else 0,unknown,misses)
    return cache[key]


class PairedArmCache(dict):
    """Index admissible arm geometry once per orientation, before family scans.

    All pair classes require >=5 bases with <=1 nonpair. Five positions give an
    exact necessary condition, including the original ambiguous-base behavior.
    Full arm extension still uses _arm_v3; no register or family is truncated.
    """
    def __init__(self, sequence, index):
        super().__init__()
        self.sequence = sequence
        if _native_pairs is not None and all(spacer in (8,9,10) for _,_,spacer in index):
            ordered=sorted({h for hits in index.values() for h in hits})
            self._family_pairs=defaultdict(list)
            c_words=[''.join('ACGT'[(code>>shift)&3] for shift in (4,2,0)) for code in range(64)]
            d_words=[''.join('ACGT'[(code>>shift)&3] for shift in (2,0)) for code in range(16)]
            for c,d,i,j,arm,support,wc,unknown,misses in _native_pairs(sequence,ordered):
                first,second=ordered[i],ordered[j]
                key=(first[0],second[1])
                if key not in self:self[key]=(arm,support,wc,unknown,misses)
                self._family_pairs[c_words[c],d_words[d]].append((first,second,self[key]))
            return
        self.by_end = defaultdict(list)
        widths = set()
        for (_, _, spacer), hits in index.items():
            widths.add(spacer + 5)
            for hit in hits:
                self.by_end[hit[1]].append(hit)
        self.ends = defaultdict(list)
        self.successors = {}
        if not widths:
            return
        bases = np.frombuffer(sequence.encode('ascii'), dtype=np.uint8)
        paired = np.zeros((256, 256), dtype=bool)
        for a, b in _PAIR:
            paired[ord(a), ord(b)] = True
        for span in range(2 * min(widths), 2 * max(widths) + 16):
            size = len(sequence) - span - 9
            if size <= 0:
                continue
            left = np.arange(5, 5 + size)
            misses = np.zeros(size, dtype=np.uint8)
            for arm in range(1, 6):
                misses += ~paired[bases[left - arm], bases[left + span + arm - 1]]
            for position in left[misses <= 1]:
                position = int(position)
                self.ends[position].append(position + span)

    def pairs(self, hits, expected=None):
        if hasattr(self,'_family_pairs'):
            available=set(hits) if hits is not None else None
            for first,second,arm in self._family_pairs.get(expected,()):
                if available is None or first in available and second in available:
                    yield first,second,arm
            return
        available = set(hits)
        # Most admitted C-spacer-D hits have no compatible >=5-base arm at
        # this coordinate. They cannot start a pair in any family or phase.
        for first in sorted(first for first in available if first[0] in self.ends):
            if first not in self.successors:
                choices = []
                for right in self.ends.get(first[0], ()):
                    for second in self.by_end[right]:
                        if 0 <= second[0] - first[1] <= 15:
                            arm = _arm_v3(self.sequence, first[0], right, self)
                            choices.append((second, arm))
                self.successors[first] = sorted(choices)
            for second, arm in self.successors[first]:
                if second in available:
                    yield first, second, arm


def _pairs_v3(sequence,hits,cache,expected):
    if isinstance(cache, PairedArmCache):
        c, d = expected
        for first, second, (arm, support, wc, unknown, misses) in cache.pairs(hits,(c,d)):
            changed=first[2]!=c or first[3]!=d or second[2]!=c or second[3]!=d
            double=(first[2]!=c and first[3]!=d) or (second[2]!=c and second[3]!=d)
            indel=first[4]!=9 or second[4]!=9
            required=13 if indel or double else 8 if changed else 5
            if arm>=required:
                yield first,second,arm,support,wc,required
        return
    ordered=sorted(set(hits));starts=[h[0] for h in ordered];c,d=expected
    for first in ordered:
        for j in range(bisect_left(starts,first[1]),len(ordered)):
            second=ordered[j]
            if second[0]-first[1]>15:break
            # Every variant class requires at least five paired arm bases.
            # Reject geometry before classifying boxes; this arm cache is shared
            # across all families and admission phases on this orientation.
            arm,support,wc,unknown,misses=_arm_v3(sequence,first[0],second[1],cache)
            if arm<5:continue
            changed=first[2]!=c or first[3]!=d or second[2]!=c or second[3]!=d
            double=(first[2]!=c and first[3]!=d) or (second[2]!=c and second[3]!=d)
            indel=first[4]!=9 or second[4]!=9
            required=13 if indel or double else 8 if changed else 5
            if arm>=required:
                yield first,second,arm,support,wc,required


def _spacer_diversity_v3(sequence,pairs):
    return [len({sequence[p[side][0]+3:p[side][1]-2] for p in pairs}) for side in (0,1)]


def _call_v3(sequence,pairs,c,d,seeds,proposals,cfg,origin,cache):
    seed_keys={(p[0][0],p[1][1]) for p in seeds}
    units=[_unit(sequence,p,c,d,seed_keys) for p in sorted(pairs,key=lambda p:(p[0][0],p[1][1]))]
    for unit,pair in zip(units,sorted(pairs,key=lambda p:(p[0][0],p[1][1]))):
        arm=_arm_v3(sequence,pair[0][0],pair[1][1],cache)
        unit['evidence'].update(arm_rule='Longest observed register up to sequence boundary or second non-WC/GU pair; ambiguous base is a nonpair, never a WC/GU pair',
                               arm_unknown_pair_positions=arm[3],arm_nonpair_positions=arm[4],
                               arm_length_above_previous_cap=arm[0]>64)
    spacers=[{u['segments'][role]['sequence'] for u in units} for role in ('spacer1','spacer2')]
    model={n:Counter(len(u['segments'][n]['sequence']) for u in units).most_common(1)[0][0] for n in ('spacer1','spacer2','internal')}
    subarrays=[]
    for unit in units:
        if not subarrays or unit['start']-subarrays[-1]['end']>cfg.get('locus_gap',800):
            subarrays.append(dict(start=unit['start'],end=unit['end'],unit_count=1))
        else:
            subarrays[-1].update(end=max(subarrays[-1]['end'],unit['end']),unit_count=subarrays[-1]['unit_count']+1)
    return dict(start=min(u['start'] for u in units),end=max(u['end'] for u in units),architecture='stem',strand='+',
                score=round(min(.99,.55+.035*min(len(units),8)+.15*mean(u['evidence']['pair_fraction'] for u in units)),4),
                units=units,subarrays=subarrays,evidence=dict(
                    box_C_consensus=c,box_D_consensus=d,unit_count=len(units),
                    mean_pair_fraction=round(mean(u['evidence']['pair_fraction'] for u in units),4),
                    median_unit_length=median(u['end']-u['start'] for u in units),
                    distinct_spacer1=len(spacers[0]),distinct_spacer2=len(spacers[1]),
                    linker_lengths=[v['start']-u['end'] for u,v in zip(units,units[1:])],
                    subarray_split_gap=cfg.get('locus_gap',800),local_geometry_anchor_count=len(seeds),seeded_geometry_count=0,
                    length_model=model,unit_overlap_policy='nonoverlapping_guide_cores;paired_arms_may_overlap',
                    interpretation='sequence_supported_candidate',discovery_route='generic_boxed_family',
                    grouping_method='learned_sequence_family_within_provided_input',biological_array_asserted=False,
                    transcriptional_continuity='unresolved',exact_seed_units=len(seeds),proposed_variant_geometries=len(proposals),
                    family_bootstrap='observed_exact_seed_plus_at_least_three_nonoverlapping_paired_members',
                    hypothesis_origin=origin,nomination_revision='v3',
                    ordinary_repeat_review_required=min(map(len,spacers))<2,
                    ambiguous_arm_review_required=any(u['evidence']['arm_unknown_pair_positions'] for u in units)))
