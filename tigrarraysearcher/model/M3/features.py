"""Compute M3 member features and revalidate the resulting array geometry.

Features describe individual units and their support from neighboring members.
The model uses the feature order recorded in parameters.json. Revalidation
checks unit count, spacer diversity and proximity between retained neighbors.
"""
import bisect,math,statistics
from tigrarraysearcher.nucleotides import shannon_entropy as entropy

def components(units,gap):
    blocks=[]
    for i,u in enumerate(units):
        if not blocks or u[2]-units[blocks[-1][-1]][3]>gap:blocks.append([])
        blocks[-1].append(i)
    answer={}
    for b in blocks:
        for i in b:answer[i]=b
    return answer

def feature_rows(c):
    units=sorted(c['units'],key=lambda u:(u[2],u[3],u[9]));n=len(units)
    blocks={g:components(units,g) for g in (10,100,800)}
    exact_blocks=[b for i,b in blocks[100].items() if i==b[0] and sum(units[j][4]==0 for j in b)>=3]
    strong_spans=[(units[b[0]][2],units[b[-1]][3]) for b in exact_blocks]
    loop_seed=c['training']['loop_strings']; seed_spacer=c['training']['seed_spacer'];rows=[]
    def distance(u,span):return max(span[0]-u[3],u[2]-span[1],0)
    for i,u in enumerate(units):
        s1,s2,loop=u[5:8];left=units[i-1] if i else None;right=units[i+1] if i+1<n else None
        lg=u[2]-left[3] if left else 100000;rg=right[2]-u[3] if right else 100000
        def loop_distance(s):return (sum(a!=b for a,b in zip(s,loop))+abs(len(s)-len(loop)))/max(1,len(s),len(loop))
        d=dict(box_mismatches=u[4],exact_boxes=int(u[4]==0),s1_length=len(s1),s2_length=len(s2),spacer_length_difference=abs(len(s1)-len(s2)),
               spacer1_seed_deviation=abs(len(s1)-seed_spacer),spacer2_seed_deviation=abs(len(s2)-seed_spacer),loop_length=len(loop),core_length=u[3]-u[2],flank_length=(u[1]-u[0])-(u[3]-u[2]),
               spacer1_entropy=entropy(s1),spacer2_entropy=entropy(s2),loop_entropy=entropy(loop),
               seed_loop_distance=min((loop_distance(s) for s in loop_seed),default=1.),seed_loop_identical=sum(s==loop for s in loop_seed)/max(1,len(loop_seed)),
               nearest_gap_log=math.log1p(min(lg,rg)),furthest_gap_log=math.log1p(max(lg,rg)),
               neighboring_exact=sum(v is not None and v[4]==0 for v in (left,right)),
               neighboring_low_mismatch=sum(v is not None and v[4]<=1 for v in (left,right)),
               terminal=int(i in (0,n-1)),local_paired=c['pairing']['pairing_asymmetry'],
               distance_strong_block_log=math.log1p(min((distance(u,s) for s in strong_spans),default=100000)))
        for g in (10,100,800):
            b=blocks[g][i];d['block_'+str(g)+'_size_log']=math.log1p(len(b));d['block_'+str(g)+'_exact_fraction']=sum(units[j][4]==0 for j in b)/len(b)
            d['neighbors_'+str(g)]=int(lg<=g)+int(rg<=g)
        rows.append((u,d))
    return rows

def revalidate_members(c,kept):
    """Rebuild from surviving units, with fresh local support/diversity checks.

    Parent agreement scores are not used or inherited. At least four members,
    three distinct spacer sequences separately, and at least one DNA-local pair
    are required. Actual gaps remain explicit; no reference distance is used.
    """
    us=sorted(kept,key=lambda u:(u[2],u[3]))
    if len(us)<4 or min(len({u[k] for u in us}) for k in (5,6))<3:return []
    if not any(b[2]-a[3]<=100 for a,b in zip(us,us[1:])):return []
    if any(a[3]>b[2] for a,b in zip(us,us[1:])):raise ValueError('Conflicting member cores')
    return us
