"""Independent arithmetic verification. Python integers, no network."""
from pathlib import Path
from math import gcd,prod
import json
import sys

HERE=Path(__file__).resolve().parent
M55=HERE.parents[3]/'experiments/M55'
sys.path.insert(0,str(M55))
from history import prime


def values(n,x,a):
    # Recover the two endpoints by the scaled window coordinates.
    t=3*x-2*a
    if not a:
        assert prime(x)
        return [n-x]
    return [(a*n+t)//3,((3-a)*n-t)//3]


def verify_min(S,proof):
    Q=set(proof['primes'])
    P=set(proof['packing'])
    assert len(Q)==len(P)==proof['cost'] and P<=S.keys()
    assert all(v&Q for v in S.values())
    assert sum(len(S[i]) for i in P)==len(set().union(*(S[i] for i in P)))


def check_return(n,u,a,d,q,D,R,arcs):
    # Search all ordinary multiples, without a determinant bound.
    wanted=set()
    for e in range(2,D+1):
        if e==3:continue
        for c in range(1,e):
            if gcd(c,e)!=1:continue
            for b in range(max(2,(c*n-e*R-1)//(q*e)+1),(c*n+e*R)//(q*e)+1):
                if b%2:
                    v=b*q
                    assert 1<v<n-1
                    k=(a*e*v-c*d*u)//q
                    wanted.add((e,c,str(v),k))
    assert wanted==set(map(tuple,arcs)) and len(wanted)==len(arcs)


def check_limits():
    # Counterexample if the source is allowed to contain a small prime.
    n,u,v,q=1514,505,303,101
    assert 3*u-n==5*v-n==1 and q>5*(1+1)
    assert u==5*q and v==3*q and u%2 and v%2
    # A full small row, source and complement both 31-rough. Enumerate ordinary
    # multiples through e=37 to test whether a unit determinant must win.
    n,u=175328,116887
    assert u==179*653 and prime(179) and prime(653) and prime(n-u)
    assert 19+175309==n and prime(19) and prime(175309)
    assert n%6==2 and u==2*(n//3)+3 and 3*u-2*n==5
    check_return(n,u,2,3,179,37,3,[[37,36,'170587',-2]])
    check_return(n,u,2,3,653,37,3,[])


def verify_first(n,ends,record):
    # Independent verifier. Before E the k=0 case is impossible by the first
    # prime of the cofactor. If E is below the second threshold, only k=±1
    # remain, so c is forced modulo a*e. No parity used to solve the congruence.
    E=record['first']
    tallies=[]
    rays=[]
    arrivals=set()
    for u,a,d,fs in ends:
        if len(fs)==1:continue
        t=d*u-a*n
        assert abs(t)<=d*2660
        for q in set(fs):
            rest=fs.copy()
            rest.remove(q)
            p=min(rest)
            rays.append((p,3*a//d,str(3*u//p),q,0))
            B=abs(t)+a*2660
            lower,second=[-(-(j*q+abs(t))//B) for j in (1,2)]
            tallies.append((lower,second))
            assert 31<E<min(second,p)
            for e in range(max(32,lower),E+1):
                w=d*(u//q)
                m=a*e
                if gcd(w,m)!=1:continue
                for k in (-1,1):
                    c=(-k*pow(w,-1,m))%m
                    if not (0<c<e and gcd(c,e)==1):continue
                    v=(c*d*u+k*q)//m
                    if q<v<n-1 and v%2 and v%q==0 and abs(e*v-c*n)<=2660*e:
                        assert e==E
                        arrivals.add((e,c,str(v),q,k))
    assert record['kind']=='cross' and tuple(record['other']) in arrivals
    assert min(rays)==tuple(record['ray'])
    assert record['thresholds']==list(map(min,zip(*tallies)))


def check():
    check_limits()
    graph=json.loads((M55/'graph.json').read_text())
    out=json.loads((HERE/'windows.json').read_text())
    D,R=out['D'],out['R']
    assert (D,R)==(31,2660)
    full=[(x,a) for x in range(1,R+1,2) for a in range(3) if a or prime(x)]
    assert len(full)==3044
    stats=[]
    unlock=json.loads((HERE/'unlock.json').read_text())['rows']
    it=iter(unlock)
    assert len(out['moves'])==len(graph['arcs'])==3
    for move,source in zip(out['moves'],graph['arcs']):
        old,n=map(int,[source['old'],source['new']])
        assert [move['old'],move['new']]==[source['old'],source['new']]
        S={}
        U={}
        assert len(move['factors'])==len(graph['residual'])==211
        for i,((x,a),fs) in enumerate(zip(graph['residual'],move['factors'])):
            v=values(n,x,a)
            assert v==list(map(prod,fs)) and all(q>D and prime(q) for f in fs for q in f)
            S[i]={q for f in fs if len(f)>1 for q in f}
            U[i]=v
        Q=set().union(*S.values())
        assert len(Q)==move['labels']
        verify_min(S,move['cover'])
        # Test all triangles using intersections between actual prime supports.
        triples=[]
        for i in S:
            for j in range(i+1,len(S)):
                if not S[i]&S[j]:continue
                for k in range(j+1,len(S)):
                    if S[i]&S[k] and S[j]&S[k] and not S[i]&S[j]&S[k]:
                        triples.append([i,j,k])
        assert triples==move['triangles']
        for key,pool in [('residual',graph['residual']),('all',full)]:
            # Remove old prime endpoints. A label can only come from a composite.
            B=prod(u for x,a in pool for u in values(old,x,a) if not prime(u))
            unpaid={i:s for i,s in S.items() if gcd(prod(s),B)==1}
            cert=move['banks'][key]
            assert sorted(unpaid)==cert['rows']
            verify_min(unpaid,cert)
        assert sorted(unpaid)==source['outside']==[p['row'] for p in move['isolation']]
        for b in move['isolation']:
            i=b['row']
            x,j=graph['residual'][i]
            coords=[(j,3),(3-j,3)] if j else [(1,1)]
            required={(str(u),q) for u in U[i] for q in S[i] if u>q and u%q==0}
            assert required=={(z,q) for z,q,B,H in b['details']}
            for z,q,B,H in b['details']:
                u=int(z)
                a,d=coords[U[i].index(u)]
                assert B==D*(abs(d*u-a*n)+a*R)
                check_return(n,u,a,d,q,D,R,H)
            assert b['by_size']==all(q>B for z,q,B,H in b['details'])
            assert b['absent']==all(not H for z,q,B,H in b['details'])
            assert not b['by_size'] or b['absent']
            if b['absent']:
                r=next(it)
                assert (r['n'],r['i'])==(str(n),i)
                verify_first(n,[(u,a,d,f) for u,(a,d),f in zip(U[i],coords,move['factors'][i])],r)
        stats.append([move['cover']['cost'],len(triples),len(unpaid),
                      sum(b['by_size'] for b in move['isolation']),
                      sum(b['absent'] for b in move['isolation'])])
    assert next(it,None) is None
    print('cost, triangles, unpaid, threshold, absent',stats)
    print('first outside, |k|=1',len(unlock))


if __name__=='__main__':
    if not __debug__:raise RuntimeError('need assertions')
    check()
