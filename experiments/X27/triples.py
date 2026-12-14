"""Sharp two-sided and one-sided uniform prices on the realized M61 lag cube."""
from fractions import Fraction as Q
import json
from response import dot,measure
from trial import HERE,read


def audit():
    src=read(HERE/'../M61/cube.json')
    words=[bits for bits,_,_ in src['words']]
    target=[int(lags==[2,1,1,2]) for _,lags,_ in src['words']]
    assert target==[1]+[0]*15
    for sample in src['data']:
        assert [row['bits'] for row in sample['rows']]==words
        assert [len(row['take']['pairs']) for row in sample['rows']]==target
    masks=[]
    for i in range(4):
        proj=[s[:i]+s[i+1:] for s in words]
        for p in sorted(set(proj)):
            masks.append([int(x==p) for x in proj])
    z=[(-1)**s.count('1') for s in words]
    assert dot(target,z)==1 and all(dot(row,z)==0 for row in masks)
    direct=measure(masks,target)
    assert direct['rank']==15 and 'movement' in direct
    out=dict(panels=len(src['data']),rank=direct['rank'],cells=len(masks),parity=z)
    for name,e in (('uniform',[Q(b,16) for b in z]),
                   ('minorant',[Q(1+b,16) for b in z])):
        f=[t-v for t,v in zip(target,e)]
        w=direct[name]['weights']
        assert Q(direct[name]['error'])==max(map(abs,e))
        assert all(dot(list(map(Q,w)),col)==v for col,v in zip(zip(*masks),f))
        assert dot(e,z)==1
        if name=='minorant':
            assert min(e)==0
        out[name]=dict(error=str(max(map(abs,e))),weights=w)
    return out


if __name__=='__main__':
    print(json.dumps(audit(),indent=2))
