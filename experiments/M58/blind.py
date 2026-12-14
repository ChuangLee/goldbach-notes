"""Run plan.json as fixed. Hold back the true diagonal until all decisions are made."""
import hashlib
import json
import sys
import numpy as np
from spectrum import HERE, J, loop, spectral

sys.path.insert(0,str(HERE.parent/'M54'))
from ghost import sets

PLAN = HERE/'plan.json'
PLAN_DIGEST = 'af6a597c2f8b63705567d8c85a46cbcb36e3d954c909955642d3fa450d0c0481'


def blocks(U, plan):
    if plan=='ordered':
        return np.asarray(U[:len(U)//20*20]).reshape(-1,5,4)
    assert plan=='ap'
    used = set()
    support = set(U)
    rows = []
    for x in U:
        row = (x,x+210,x+630,x+420)
        if used.isdisjoint(row) and support.issuperset(row):
            used.update(row)
            rows.append(row)
    return np.asarray(rows[:len(rows)//5*5],dtype=int).reshape(-1,5,4)


def raw_edges(fields):
    # axes are block, physical row, cyclic vertex, query (U,V,B)
    return np.einsum('brvi,brvj->bvij',fields,np.roll(fields,-1,axis=2))


def clean_walk(fields):
    # Read only distinct rows at any vertex. The diagonal is never evaluated.
    r,s = np.triu_indices(5,1)
    weights = (fields @ J.T).transpose(0,2,1,3)
    K = np.zeros((len(weights),4,5,5),dtype=np.int64)
    K[:,:,r,s] = K[:,:,s,r] = (weights[:,:,r,:]*weights[:,:,s,:]).sum(axis=-1)
    return np.diagonal(loop(K),axis1=1,axis2=2)


def decisions(fields,book):
    Z = J @ raw_edges(fields) @ J.T
    sig = spectral(Z)
    single = Z.sum(axis=3)
    diag = clean_walk(fields)
    outside = np.array([tuple(s) not in book for s in sig.tolist()],bool)
    match = (sig[:,0]==10)&(sig[:,2]==2)
    assert not np.any(match & ~outside)
    base = single.min(axis=(1,2))<0
    edge = Z.min(axis=(1,2,3))<0
    walk = diag.min(axis=1)<0
    # Compare genuinely new detections only after previous filters.
    masks = dict(single=base,edge=edge,exact=match,exact_clean=match&~edge,
                 spectral=outside,spectral_clean=outside&~edge,walk=walk,
                 walk_clean=walk&~edge,walk_extra=walk&~edge&~outside,
                 any_test=edge|outside|walk)
    return masks,sig,diag


def trial(n,sites,F,prime,book):
    assert len(set(sites.ravel()))==sites.size
    fields = F[sites-n//4]
    masks,sig,diag = decisions(fields,book)
    # Independent shifts at the four vertices preserve column counts.
    shifted = np.stack([np.roll(fields[:,:,v,:],v,axis=1) for v in range(4)],axis=2)
    other,_,_ = decisions(shifted,book)
    truth = (prime[sites]&prime[n-sites]).sum(axis=(1,2))
    assert np.all(truth[masks['any_test']]>0) and np.all(truth[other['any_test']]>0)
    def summary(m):
        return {k:int(v.sum()) for k,v in m.items()}
    picks = {}
    for key in ('exact','exact_clean','spectral_clean','walk_extra'):
        ix = np.flatnonzero(masks[key])
        if len(ix):
            i = int(ix[0])
            picks[key] = dict(block=i,rows=sites[i].tolist(),signature=sig[i].tolist(),
                              diagonal=diag[i].tolist(),pairs=int(truth[i]))
    return dict(blocks=len(sites),pairs=int(truth.sum()),occupied=int((truth>0).sum()),
                original=summary(masks),shift=summary(other),first=picks)


def run():
    assert hashlib.sha256(PLAN.read_bytes()).hexdigest()==PLAN_DIGEST
    plan = json.loads(PLAN.read_text())
    book = set(map(tuple,json.loads((HERE/'spectrum.json').read_text())['values']))
    data = []
    for n in plan['n']:
        U,V,B,p = sets(n)
        F = np.zeros((n//32,3),dtype=np.int64)
        for i,col in enumerate((U,V,B)):
            F[np.array(col)-n//4,i]=1
        prime = np.frombuffer(p,dtype=np.uint8)
        row = dict(N=n,U=len(U))
        for mode in plan['plans']:
            row[mode] = trial(n,blocks(U,mode),F,prime,book)
        data.append(row)
    return dict(plan_sha256=PLAN_DIGEST,data=data)


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
