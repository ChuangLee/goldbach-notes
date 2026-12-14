"""Determine the entire monotone decision table using two antichains of proofs."""
from fractions import Fraction as Q
from itertools import product
from math import comb
from sample import HERE,INDEX,write,m,json,sys

KEYS=[[i,j] for i in range(1,5) for j in range(1,6-i)]
ALL=range(1<<len(KEYS))


def keep(mask):
    return [p for i,p in enumerate(KEYS) if mask>>i&1]


def projection(g,mask):
    return m.retain(m.report(g,'mixed',5),keep(mask))


def search(cases):
    import numpy as np
    from scipy.optimize import linprog
    cells=list(product(range(6),repeat=2))
    indices=[(i,j) for i,j in cells if i*j==0]+[tuple(p) for p in KEYS]
    matrix=np.array([[comb(i,u)*comb(j,v) for i,j in cells] for u,v in indices])
    readings={j:matrix@np.array([g[i][k] for i,k in cells]) for j,g in cases.items()}
    cost=np.zeros(len(cells))
    cost[0]=1
    bad={}
    for mask in sorted(ALL,key=lambda s:len(keep(s)),reverse=True):
        if any(mask&b==mask for b in bad):
            continue
        ids=list(range(11))+[11+i for i in range(len(KEYS)) if mask>>i&1]
        for j,b in readings.items():
            result=linprog(cost,A_eq=matrix[ids],b_eq=b[ids])
            if not result.success:
                raise ValueError(result.message)
            if result.fun<0.1:
                res=linprog(cost,A_eq=matrix[ids],b_eq=b[ids],integrality=1)
                if not res.success:
                    raise ValueError(res.message)
                alt=[[0]*8 for _ in range(8)]
                for x,(u,v) in zip(res.x,cells):
                    alt[u][v]=round(float(x))
                assert m.challenge(projection(cases[j],mask),alt)['value']==0
                bad[mask]=dict(mask=mask,j=j,grid=alt)
                break
    wins=[s for s in ALL if not any(s&b==s for b in bad)]
    good=[]
    for mask in wins:
        if any(t!=mask and mask&t==t for t in wins):
            continue
        rules=[]
        for j,g in cases.items():
            r=projection(g,mask)
            if not any(Q(m.minor2(r,x['weights'])['value'])>0 for x in rules):
                w=m.dual(r)
                assert Q(m.minor2(r,w)['value'])>0
                rules.append(dict(j=j,weights=w))
        good.append(dict(mask=mask,rules=rules))
    return dict(keys=KEYS,positive=good,negative=list(bad.values()))


def classify(positive,negative):
    # Require a complete and irredundant partition of the Boolean lattice.
    if any(type(s) is not int or s not in ALL for s in positive+negative):
        raise ValueError('invalid mask')
    for part in (positive,negative):
        if any(a&b==a for i,a in enumerate(part) for j,b in enumerate(part) if i!=j):
            raise ValueError('redundant frontier')
    truths=[]
    for s in ALL:
        pos=any(a&s==a for a in positive)
        neg=any(b&s==s for b in negative)
        if pos==neg:
            raise ValueError(f'conflict or no certificate for subset {s}')
        if pos:
            truths.append(s)
    return truths


def verify(cases,proof):
    if proof['keys']!=KEYS or list(cases)!=list(INDEX[1:]):
        raise ValueError('wrong experiment')
    bounds={}
    for item in proof['positive']:
        mask=item['mask']
        rows=[]
        for g in cases.values():
            r=projection(g,mask)
            best=max(m.minor2(r,rule['weights'])['integer_lower'] for rule in item['rules'])
            if not 0<best<=g[0][0]:
                raise ValueError('no positive proof')
            rows.append(best)
        bounds[str(mask)]=rows
    for item in proof['negative']:
        mask=item['mask']
        if m.challenge(projection(cases[item['j']],mask),item['grid'])['value']!=0:
            raise ValueError('missing obstruction')
    pos,neg=([item['mask'] for item in proof[k]] for k in ('positive','negative'))
    truth=classify(pos,neg)
    return dict(minimum=min(len(keep(s)) for s in truth),sufficient=len(truth),
                counts=[sum(len(keep(t))==k for t in truth) for k in range(11)],
                positive=pos,negative=neg,lower=bounds)


def main():
    cases={j:c['actual'] for j,c in zip(INDEX[1:],json.loads((HERE/'panels.json').read_text())['cases'][1:])}
    if '--generate' in sys.argv:
        write('proofs.json',search(cases))
    proof=json.loads((HERE/'proofs.json').read_text())
    out=verify(cases,proof)
    if '--generate' in sys.argv:
        write('minimum.json',out)
    else:
        assert out==json.loads((HERE/'minimum.json').read_text())
    print(out['counts'],[(p['mask'],len(p['rules']),min(out['lower'][str(p['mask'])]))
                         for p in proof['positive']])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    main()
