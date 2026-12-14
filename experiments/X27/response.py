"""Does an invisible change matter? Exact row combination or separating movement.

Rows of the measurement matrix are ordered cell masks. Columns are integers.
All inputs are exact rationals. A returned movement need not be arithmetically
realizable. The second test measures the *actual* movement separately.
"""
from fractions import Fraction as Q
from itertools import product
from math import prod
import json
from cube import cases


def dot(a,b):
    if len(a)!=len(b):
        raise ValueError('incompatible lengths')
    return sum(x*y for x,y in zip(a,b))


def probe(A,target):
    n=len(target)
    m=len(A)
    if not n or any(len(row)!=n for row in A):
        raise ValueError('empty or ragged domain')
    if any(type(x) not in (int,Q) for row in [*A,target] for x in row):
        raise ValueError('exact rational data only')
    rows=[list(map(Q,row))+[Q(i==j) for j in range(m)] for i,row in enumerate(A)]
    piv=[]
    for j in range(n):
        k=len(piv)
        h=next((i for i in range(k,m) if rows[i][j]),None)
        if h is None:
            continue
        rows[h],rows[k]=rows[k],rows[h]
        rows[k]=[x/rows[k][j] for x in rows[k]]
        for i,row in enumerate(rows):
            if i!=k and row[j]:
                rows[i]=[x-row[j]*y for x,y in zip(row,rows[k])]
        piv.append(j)
    out=dict(rank=len(piv),nullity=n-len(piv))
    w=[sum((target[p]*row[n+i] for row,p in zip(rows,piv)),Q())
       for i in range(m)]
    for j in range(n):
        if dot(w,[row[j] for row in A])!=target[j]:
            v=[Q(0)]*n
            v[j]=Q(1)
            for row,p in zip(rows,piv):
                v[p]=-row[j]
            assert all(dot(row,v)==0 for row in A) and dot(target,v)
            return dict(out,movement=list(map(str,v)),delta=str(dot(target,v)))
    return dict(out,weights=list(map(str,w)))


def measure(A,target,actual=None):
    """For a one-dimensional kernel, also certify optimal sup errors."""
    out=probe(A,target)
    if actual is not None:
        change=[dot(row,actual) for row in A]
        out['actual']=dict(cells=list(map(str,change)),invisible=not any(change),
                           delta=str(dot(target,actual)))
    if 'movement' not in out or out['nullity']!=1:
        return out
    z=list(map(Q,out['movement']))
    if dot(z,target)<0:
        z=[-v for v in z]
    d=dot(z,target)
    for name in ('uniform','minorant'):
        # z annihilates every observable. For a minorant the residual is
        # nonnegative, so only the positive part of z can pay its moment.
        signs=[int(v>0)-int(v<0 and name=='uniform') for v in z]
        mass=dot(z,signs)
        if not mass:
            out[name]=dict(feasible=False)
            continue
        error=d/mass
        approx=[x-error*s for x,s in zip(target,signs)]
        weights=probe(A,approx)['weights']
        out[name]=dict(feasible=True,error=str(error),weights=weights)
    return out


def request(data):
    if not isinstance(data,dict) or not {'cells','target'}<=data.keys()<=set(('cells','target','actual')):
        raise ValueError('expect cells, target and optionally actual')
    def vector(v):
        if not isinstance(v,list) or any(type(x) not in (int,str) for x in v):
            raise ValueError('expected a list of integers or rational strings')
        return [Q(x) for x in v]
    if not isinstance(data['cells'],list):
        raise ValueError('cells must be a matrix')
    return measure([vector(row) for row in data['cells']],vector(data['target']),
                   vector(data['actual']) if 'actual' in data else None)


def analyze(case):
    six=case['primes']
    assert len(set(six))==6 and six==sorted(six)
    fs=list(product(six[:2],six[2:4],six[4:]))
    assert [prod(t) for t in fs]==case['rows']
    assert max(six)<=case['bound']<six[0]*six[1]
    obs,cofactor,bc={},{},{}
    F=[]
    def add(table,cell,i):
        table.setdefault(cell,[0]*len(fs))[i]=1
    for i,xyz in enumerate(fs):
        a,b,c=xyz
        marks=0
        for d in (1,*xyz):
            r=min(p for p in xyz if p!=d)
            add(obs,(d,r),i)
            if r<d:
                u=prod(xyz)//d
                assert all(d**24>N and d**3<N and d*d*r**24>N and u*u>N
                           for N in case['N'])
                add(cofactor,u,i)
                marks+=1
        add(bc,b*c,i)
        F.append(marks)
    A=list(obs.values())
    U=list(cofactor.values())
    assert sorted(U)==sorted(v for (d,r),v in obs.items() if r<d)
    z=[x-y for x,y in zip(*case['prime'])]
    assert all(not dot(row,z) for row in A+U+list(bc.values()))
    joints=[[x*y for x,y in zip(obs[six[2],a],obs[six[4],a])] for a in six[:2]]
    assert all(sum(row)==1 for row in joints)
    return dict(H=case['H'],cells=len(A),marks=len(U),marked_rows=F,
                prime_delta=z,actual_F=dot(F,z),actual_joint=[dot(row,z) for row in joints],
                readings=probe(A,F),cofactor=probe(U,F),joint=probe(A,joints[0]),
                all_pairs=probe(A+list(bc.values()),joints[0]),
                one_more=probe(A+joints[:1],joints[1]),
                two_more=probe(A+joints,joints[1]))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=argparse.FileType('r'),help='JSON file or - for stdin')
    args=parser.parse_args()
    out=request(json.load(args.input)) if args.input else [analyze(c) for c in cases()]
    print(json.dumps(out,indent=2))
