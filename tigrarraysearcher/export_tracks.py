"""Export input-record coordinates and existing scores without reannotation."""
import argparse,csv,json,math
from pathlib import Path
from urllib.parse import quote

def esc(s):return quote(str(s),safe='.:^*$@!+_?-|')
def export(source,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    with Path(source).open(encoding='utf8') as f:rows=[json.loads(s) for s in f if s.strip()]
    arrays=[];units=[]
    with (out/'arrays.bed').open('w',encoding='utf8') as bed,(out/'annotation.gff3').open('w',encoding='utf8') as gff:
        gff.write('##gff-version 3\n# Coordinates refer to the input FASTA records. Scores are model outputs, not probabilities.\n')
        for r in rows:
            seq=r['fasta_id'];aid=r['array_id'];p=r.get('selection_provenance',{})
            score=p.get('selection_score');score=score if isinstance(score,(float,int)) and not isinstance(score,bool) and math.isfinite(score) else '.'
            route=p.get('selection_route',r.get('architecture',''))
            arrays.append([aid,seq,r['start']+1,r['end'],r['strand'],r['architecture'],score,route])
            bed.write('\t'.join(map(str,[seq,r['start'],r['end'],aid,0,r['strand']]))+'\n')
            gff.write('\t'.join(map(str,[esc(seq),'TIGR-AS','repeat_region',r['start']+1,r['end'],score,r['strand'],'.',f'ID={esc(aid)};architecture={esc(r["architecture"])};score_type=model_output']))+'\n')
            for i,u in enumerate(r['units'],1):
                uid=aid+'.member'+str(i)
                units.append([uid,aid,seq,u['start']+1,u['end'],r['strand'],score,route])
                gff.write('\t'.join(map(str,[esc(seq),'TIGR-AS','sequence_feature',u['start']+1,u['end'],'.',r['strand'],'.',f'ID={esc(uid)};Parent={esc(aid)};role=TIGR_member']))+'\n')
                for role,s in u['segments'].items():
                    if s['end']<=s['start']:continue
                    gff.write('\t'.join(map(str,[esc(seq),'TIGR-AS','sequence_feature',s['start']+1,s['end'],'.',r['strand'],'.',f'ID={esc(uid+"."+role)};Parent={esc(uid)};role={esc(role)}']))+'\n')
    for name,header,data in [('arrays_scores.tsv',['array_id','fasta_id','start','end','strand','architecture','selection_score','selection_route'],arrays),('units_scores.tsv',['unit_id','array_id','fasta_id','start','end','strand','parent_array_score','selection_route'],units)]:
        with (out/name).open('w',encoding='utf8',newline='') as f:
            w=csv.writer(f,delimiter='\t',lineterminator='\n');w.writerow(header);w.writerows(data)
    return dict(arrays=len(arrays),units=len(units))

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--arrays',type=Path,required=True);parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args();print(json.dumps(export(a.arrays,a.out)))
if __name__=='__main__':main()
