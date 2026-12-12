"""Search 191 addresses for projections, then compile the discovered signs."""
from collections import Counter
from itertools import permutations
import json
import sys

import numpy as np

from learn import HERE, PROBES, HIDDEN, array, records, words
from project import LABELS, allow, antichain, obligations, solutions
from triad import Triad


def sign(v):
    return int(v@(1<<np.arange(len(v))))


def order(v,freq,keys,flips):
    # Counts for all subsets of one projection. A probe is charged until
    # the first disagreement, including the probe that exposed it.
    z=v[:,keys]^np.array(flips,np.uint8)
    pattern=z@(1<<np.arange(len(keys)))
    mass=np.bincount(pattern,weights=freq,minlength=1<<len(keys)).astype(np.int64)
    agree=[sum(int(w) for u,w in enumerate(mass) if u&m in (0,m)) for m in range(len(mass))]
    def cost(perm):
        total=used=0
        for j in perm:
            total+=agree[used]
            used|=1<<j
        return total
    seq=min(permutations(range(len(keys))),key=cost)
    return cost(seq),[[keys[i],flips[i]] for i in seq]


def fit(data):
    v=array(words(data))
    active=v[:,HIDDEN]>0
    freq=data[:,64:76].sum(axis=1)
    assert (freq>0).all()
    keys=[int(i) for i in PROBES if allow(i)]
    diff=obligations(v[:,keys],active)
    core=antichain(diff)
    scans=[]
    for width in range(1,7):
        found=sorted(sorted(keys[i] for i in s) for s in solutions(core,len(keys),width))
        scans.append(len(found))
        if found:
            break
    by={}
    for addresses in found:
        pos=v[active][:,addresses]
        signs=pos[0]
        aligned=pos^signs
        assert (aligned==aligned[:,0:1]).all()
        group=sign(aligned[:,0])
        cost,rule=order(v,freq,addresses,signs.tolist())
        by.setdefault(group,[]).append([cost,rule])
    catalog=sorted([cost,group,row] for group,lst in by.items() for cost,row in lst)
    take=sorted(min([cost,group,row] for cost,row in lst) for group,lst in by.items())
    assert len(take)==3 and not (take[0][1]^take[1][1]^take[2][1])
    assert len(set(k for _,_,r in take for k,_ in r))==3*width
    result=dict(candidates=len(keys),pairs=len(diff),core=len(core),widths=scans,
                groups={g:len(lst) for g,lst in by.items()},selected=[r for _,_,r in take],
                signatures=[g for _,g,_ in take],catalog=catalog,
                operands={i:LABELS[i] for i in sorted({k for s in found for k in s})})
    (HERE/'triad.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print('triad',scans,result['groups'],take)
    return result


def score(model,data,cut,end):
    freq=data[:,64+cut-12:64+end-12].sum(axis=1).astype(np.int64)
    idx=np.flatnonzero(freq)
    raw=words(data[idx])
    f=freq[idx]
    v=array(raw)
    truth=v[:,HIDDEN]>0
    votes=[]
    for _,_,rule in model['catalog']:
        row=np.stack([v[:,i]^flip for i,flip in rule],axis=1)
        votes.append(row.max(axis=1)==row.min(axis=1))
    misses=np.stack(votes,axis=1)!=truth[:,None]
    tri=Triad()
    out,reads=[],0
    for w,m in zip(raw,f):
        seen=set()
        def fetch(i):
            assert i not in seen and allow(i)
            seen.add(i)
            return w>>i&1
        out.append(tri.read(fetch))
        reads+=int(m)*len(seen)
    idxs=[r[2] for r in model['catalog']]
    take=[idxs.index(s) for s in model['selected']]
    en=misses[:,take]
    val=np.array([k is not None for k in out])
    assert np.array_equal(val!=truth,en.sum(axis=1)>=2)
    count=Counter()
    for label,num in zip(out,f):
        if label is not None:
            count[label]+=int(num)
    return dict(columns=int(f.sum()),active=int(f@truth),states=len(v),
                per_rule=sorted(map(int,f@misses)),selected_errors=(f@en).tolist(),
                worst_joint=int(misses.sum(axis=1).max()),triad_wrong=int(f@(val!=truth)),
                symbols=dict(count),reads=reads,average=round(reads/int(f.sum()),6))


if __name__=='__main__':
    model=fit(records(sys.argv[1]))
    far=records(sys.argv[2])
    scores={f'{a}-{b}':score(model,far,a,b) for a,b in [(12,24),(24,27),(27,28)]}
    scores['random']=score(model,records(sys.argv[3]),12,22)
    (HERE/'triad-test.json').write_text(json.dumps(scores,indent=2)+'\n')
    for k,r in scores.items():
        print(k, {i:v for i,v in r.items() if i!='per_rule'})
