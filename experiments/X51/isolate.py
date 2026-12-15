"""Reconstruct from replies only, including nine worlds for the call lower bound."""
from itertools import combinations
from random import Random
from proof import HERE,actual
import json,sys
import filters


def register(plan,live):
    before=sorted(set().union(*(plan['branches'][i] for i in live)))
    bits=[]
    for i,k,D in plan['isolated']:
        ids=live if k is None else live.intersection(plan['filters'][k])
        bits.append(any(set(plan['supports'][j]).isdisjoint(D) for j in ids))
    return [before,bits]


def trial(groups):
    p=filters.solve(groups,8)
    h=p['summary']
    print(h)
    if 'isolated' not in p:
        return p
    S=list(map(set,p['supports']))
    n=len(S)
    allrows=set(range(n))
    close=lambda W:{i for i,s in enumerate(S) if s<=set().union(*(S[j] for j in W))}
    cut=p['calls']
    probes=0
    for drop in cut['patterns']:
        world=allrows-set(drop)
        for old in [world]+[world-{i} for i in cut['required']]:
            assert close(old)==old
            packet=register(p,old)
            assert packet[0]==register(p,allrows)[0]
            assert filters.decode(p,packet)==sorted(old)
            probes+=1
    rng=Random(5173)
    for _ in range(250):
        chosen={i for i in allrows if rng.randrange(4)}
        w=close(chosen)
        assert filters.decode(p,register(p,w))==sorted(w)
    pairs=[]
    for i in p['witnesses']:
        a,b=allrows,allrows-{i}
        assert close(b)==b
        obs=[register(p,u) for u in (a,b)]
        assert obs[0][0]==obs[1][0]
        q,=[j for j,(x,y) in enumerate(zip(obs[0][1],obs[1][1])) if x!=y]
        pairs.append([i,q])
    return dict(design=p,comparisons=pairs,stress=[probes,250],example=[sorted(w),register(p,w)])


if __name__=='__main__':
    if '--live' in sys.argv:
        trial(actual())
    else:
        result=trial(json.loads((HERE/'proof-input.json').read_bytes()))
        raw=json.dumps(result,sort_keys=True,indent=2)+'\n'
        path=HERE/'isolate.json'
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
