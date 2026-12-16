import numpy as np
from learn_ranking import fit, predict


def bins_fit(x):
    cuts=[np.unique(np.quantile(x[:,j],np.linspace(0,1,17)[1:-1])) for j in range(x.shape[1])]
    return cuts,np.stack([np.searchsorted(c,x[:,j],side='right') for j,c in enumerate(cuts)],axis=1)


def build_tree(bins,ys,idx,depth=3,min_leaf=40):
    value=float(ys[idx].mean())
    if not depth or len(idx)<2*min_leaf:return dict(value=value)
    total=float(ys[idx].sum());best=(-1.,None,None)
    for j in range(bins.shape[1]):
        b=bins[idx,j];count=np.bincount(b,minlength=17);sums=np.bincount(b,weights=ys[idx],minlength=17)
        nc=np.cumsum(count)[:-1];sy=np.cumsum(sums)[:-1];valid=(nc>=min_leaf)&(len(idx)-nc>=min_leaf)
        gains=sy*sy/np.maximum(1,nc)+(total-sy)**2/np.maximum(1,len(idx)-nc)-total**2/len(idx)
        gains[~valid]=-1.;k=int(np.argmax(gains))
        if gains[k]>best[0]:best=(float(gains[k]),j,k)
    gain,j,k=best
    if j is None or gain<1e-8:return dict(value=value)
    mask=bins[idx,j]<=k
    return dict(feature=j,bin=k,value=value,gain=gain,
                left=build_tree(bins,ys,idx[mask],depth-1,min_leaf),right=build_tree(bins,ys,idx[~mask],depth-1,min_leaf))


def tree_predict(bins,tree):
    answer=np.empty(len(bins))
    def descend(t,idx):
        if 'feature' not in t:answer[idx]=t['value'];return
        mask=bins[idx,t['feature']]<=t['bin'];descend(t['left'],idx[mask]);descend(t['right'],idx[~mask])
    descend(tree,np.arange(len(bins)))
    return answer


def train(x,y,trees=30):
    baseline=fit(x,y);cuts,bins=bins_fit(x);pred=predict(x,baseline);forest=[]
    for _ in range(trees):
        tree=build_tree(bins,y-pred,np.arange(len(y)));forest.append(tree);pred+=.2*tree_predict(bins,tree)
    return dict(baseline=baseline,cuts=[c.tolist() for c in cuts],trees=forest,learning_rate=.2)


def infer(x,model):
    bins=np.stack([np.searchsorted(c,x[:,j],side='right') for j,c in enumerate(model['cuts'])],axis=1)
    pred=predict(x,model['baseline'])
    for tree in model['trees']:pred+=model['learning_rate']*tree_predict(bins,tree)
    return pred
