"""Report post-selection ensemble and coding evidence for finalized SL-bearing arrays.

Example:
    python -m tigrarraysearcher.SL.postprocess_evidence --fasta inputs.fna --arrays arrays.jsonl --out sl_evidence.tsv

Requires ViennaRNA 2.7.2 and Pyrodigal 3.7.1. Output IDs match arrays.jsonl.
The 'ensemble_and_location' column can be used to select review candidates;
the original array membership and frozen calls are untouched.
"""
from __future__ import annotations
import argparse
import csv
import gzip
import hashlib
import json
from functools import lru_cache
from pathlib import Path
from statistics import mean
from tempfile import TemporaryDirectory
import pyrodigal
import RNA

from tigrarraysearcher.unit_geometry import intersection_length, merge_intervals

def opening(path):
    return (gzip.open if path.suffix=='.gz' else open)(path,'rt',encoding='utf-8-sig')

def fasta(path, keep=None):
    with opening(path) as f:
        key=None; chunks=[]
        for line in f:
            if line.startswith('>'):
                if key is not None:yield key,''.join(chunks).upper().replace('U','T')
                name=line[1:].split()[0];key=name if keep is None or name in keep else None;chunks=[]
            elif key is not None:chunks.append(line.strip())
        if key is not None:yield key,''.join(chunks).upper().replace('U','T')

def arrays(path):
    with opening(path) as f:
        for line in f:
            if line.strip():yield json.loads(line)

finder=pyrodigal.GeneFinder(meta=True)

@lru_cache(maxsize=32)
def genes(dna):
    if len(dna)<finder.min_edge_gene:return None
    try: output=finder.find_genes(dna.encode('ascii'))
    except (RuntimeError,ValueError):return None
    return merge_intervals((g.begin-1,g.end) for g in output)

@lru_cache(maxsize=60000)
def fold(dna,left,right):
    model=RNA.md();model.temperature=37.0
    fc=RNA.fold_compound(dna.replace('T','U'),model)
    _,mfe=fc.mfe();fc.exp_params_rescale(mfe);fc.pf()
    bp=fc.bpp();right_start=len(dna)-right+1
    return mean(sum(bp[i][j] for j in range(right_start,len(dna)+1)) for i in range(1,left+1))

def sl_units(call):
    return [u for u in call['units'] if {'left_arm','right_arm','internal'}<=u['segments'].keys()]

FIELDS=['fasta_id','array_id','architecture','sl_units','arm_pair_classes',
        'mean_arm_probability','fraction_units_ge_0.35','coding_overlap','ensemble',
        'location','ensemble_and_location']

def label(call,dna):
    units=sl_units(call)
    if not units:return None
    identity = f"{call['fasta_id']} / {call['array_id']}"
    if 'input_sequence_sha256' in call and hashlib.sha256(dna.encode()).hexdigest() != call['input_sequence_sha256']:
        raise ValueError(f'FASTA sequence checksum disagrees with the array input: {identity}')
    probs=[]; arms=set();spans=[]
    for u in units:
        s=u['segments'];left=s['left_arm']['sequence'].upper();right=s['right_arm']['sequence'].upper()
        part=''.join(s[t]['sequence'].upper() for t in ('left_arm','C1','spacer1','D1','internal','C2','spacer2','D2','right_arm'))
        if len(part) != u['end'] - u['start'] or part != u['sequence'].upper():
            raise ValueError(f'Unit sequence or length disagrees with its segments: {identity}')
        spans.append((min(s['C1']['start'],s['D2']['start']),max(s['C1']['end'],s['D2']['end'])))
        arms.add((left,right))
        if set(part)<=set('ACGT'):probs.append(fold(part,len(left),len(right)))
    regions=merge_intervals(spans); coding=genes(dna)
    core_length = sum(b-a for a,b in regions)
    if not core_length:
        raise ValueError(f'Array contains no positive-length SL core: {identity}')
    loc=None if coding is None else intersection_length(regions,coding)/core_length
    loc_pass=None if loc is None else loc<=0.5
    p=f=None; ensemble=None
    if len(probs)==len(units):
        p=mean(probs);f=mean(x>=0.35 for x in probs)
        ensemble=p>=0.5 and f>=0.7 and (len(arms)>1 or p>=0.8)
    status='unassessed' if ensemble is None or loc is None else ('retained' if ensemble and loc_pass else 'flagged')
    def status_single(x):
        return 'unassessed' if x is None else ('pass' if x else 'flag')
    return dict(zip(FIELDS,(call['fasta_id'],call['array_id'],call['architecture'],len(units),len(arms),p,f,loc,
                           status_single(ensemble),status_single(loc_pass),status)))

def cli():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta',type=Path,required=True)
    p.add_argument('--arrays',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    args=p.parse_args()
    ids={c['fasta_id'] for c in arrays(args.arrays) if sl_units(c)}
    km = {}
    for key, dna in fasta(args.fasta,ids):
        if key in km:
            raise ValueError(f'Duplicate FASTA identifier: {key}')
        km[key] = dna
    missing = ids.difference(km)
    if missing:
        raise ValueError('No FASTA sequence for array identifier: ' + min(missing))
    with TemporaryDirectory(dir=args.out.parent) as scratch:
        staged = Path(scratch) / 'evidence.tsv'
        with staged.open('w',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,FIELDS,delimiter='\t',lineterminator='\n');w.writeheader()
            for c in arrays(args.arrays):
                if c['fasta_id'] in km:
                    row=label(c,km[c['fasta_id']])
                    if row:w.writerow(row)
        staged.replace(args.out)

if __name__=='__main__':cli()
