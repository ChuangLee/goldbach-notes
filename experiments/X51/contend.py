"""Replay a capacity correction, then try contention on new central windows."""
from itertools import product
from math import isqrt
import sys,json
from border import sieve, counts, witness, HERE, independent


def exact(spec):
    caps,known,k,U=independent.system(spec)
    V=independent.inverse(U)
    assert all(j in known or len(row)==1 for j,row in enumerate(U))
    cols=[j for j,h in enumerate(caps) if j not in known and h]
    # Enumerate feasible differences. Any difference in the symmetric
    # integer box is a difference between two nonnegative bounded tables.
    attained={}
    for z in product(*(range(-caps[j],caps[j]+1) for j in cols)):
        vec=[0]*len(U)
        for j,d in zip(cols,z):
            vec[j]=d
        moves=independent.apply(V,vec)
        if all(abs(d)<=h for d,h in zip(moves,caps)):
            attained[z]=moves[k]
    return dict(maximum=max(attained.values()),axes=cols,feasible=len(attained))


def replay():
    original=json.loads((HERE/'border.json').read_text())
    old=[]
    for row in original['cases']:
        caps=row['caps']
        for v in row['points']:
            data=dict(known=list(range(v['R'])),caps=caps,matrix='divisors')
            r=independent.solve(data)
            assert r['lower']==v['lower']
            old.append([row['N'],v['c'],r['full'],r['limits']])
    return old


def run():
    table=sieve(4510)
    old=replay()
    new=[]
    first={}
    for N in range(512,4512,2):
        caps=counts(N,table)
        for c in (35,40):
            R=isqrt(c*c*N)//100
            spec=dict(matrix='divisors',caps=caps,known=list(range(R)))
            r=independent.solve(spec)
            hi=r['upper']['diameter'][0]
            lo=r['lower']['diameter'][0]
            single=sum(abs(v)*u for j,v,w,u,g in r['axes'])
            new.append([N,c,lo,single,hi])
            if lo<single and ('loss' not in first or 'under' not in first):
                d=exact(spec)
                if 'loss' not in first:
                    first['loss']=dict(N=N,c=c,spec=spec,plan=r,solution=d,worlds=witness(N,table,spec,r))
                if d['maximum']>lo and 'under' not in first:
                    first['under']=dict(N=N,c=c,spec=spec,plan=r,solution=d)
    return dict(initial=len(old),initial_full=sum(a[2] for a in old),
                changes=[a for a in old if a[3]],trial=len(new),gaps=sum(x[2]!=x[4] for x in new),
                contention=sum(x[2]<x[3] for x in new),first=first,
                failures=[x for x in new if x[2]<x[4]])


if __name__=='__main__':
    v=run()
    path=HERE/'contend.json'
    raw=json.dumps(v,indent=2,sort_keys=True)+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
    print({k:x for k,x in v.items() if type(x)==int})
    print(v['failures'][:4])
    for k,d in v['first'].items():
        print(k,d['N'],d['c'],d['solution'])
