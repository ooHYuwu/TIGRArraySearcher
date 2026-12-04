"""Reference-free adapter for the actual Stem unit geometry used in evaluation."""
import copy
from tigrarraysearcher.nucleotides import UPPERCASE_DNA_COMPLEMENT as COMPLEMENT

def actual_geometry(sequence,call,candidate_id):
    sequence=sequence.upper().replace('U','T');model=call.get('validation',{}).get('box_model',{});units=call['units'];origin='discovery.units'
    for key in ('guide_units','units'):
        if model.get(key):units=model[key];origin='validation.box_model.'+key;break
    strand=model.get('strand',call.get('strand','.')) if origin.startswith('validation.') else call.get('strand','.')
    if strand not in ('+','-'):raise ValueError('Stem model lacks explicit coordinate direction')
    geometry=[];cores=[]
    for u in units:
        a,b=int(u['start']),int(u['end'])
        if not 0<=a<b<=len(sequence):raise ValueError('Stem unit outside DNA')
        parts={}
        for role,part in u.get('segments',{}).items():
            if not isinstance(part,dict) or not {'start','end'}<=part.keys():continue
            start,end=int(part['start']),int(part['end'])
            if not a<=start<=end<=b:raise ValueError('Role outside selected unit')
            actual=sequence[start:end]
            if strand=='-':actual=actual.translate(COMPLEMENT)[::-1]
            if 'sequence' in part and part['sequence'].upper().replace('U','T')!=actual:raise ValueError('Role sequence disagrees with DNA')
            parts[role]=[start,end]
        if not {'C1','D2'}<=parts.keys():raise ValueError('Final Stem units require explicit C1 and D2 roles')
        core=[min(*parts['C1'],*parts['D2']),max(*parts['C1'],*parts['D2'])];cores.append(core)
        geometry.append(dict(start=a,end=b,role_segments0=parts))
    compact=dict(candidate_id=candidate_id,strand=strand,geometry_source=origin,unit_intervals0=sorted({(u['start'],u['end']) for u in geometry}),
        core_intervals0=sorted(set(map(tuple,cores))),model_role_geometry0=geometry)
    rendered=dict(architecture='stem',strand=strand,units=copy.deepcopy(units),start=min(u['start'] for u in units),end=max(u['end'] for u in units))
    blocks=[]
    for u in sorted(units,key=lambda u:(u['start'],u['end'])):
        if not blocks or u['start']-blocks[-1]['end']>800:blocks.append(dict(start=u['start'],end=u['end'],unit_count=1))
        else:blocks[-1]['end']=max(blocks[-1]['end'],u['end']);blocks[-1]['unit_count']+=1
    rendered['subarrays']=blocks
    return compact,rendered
