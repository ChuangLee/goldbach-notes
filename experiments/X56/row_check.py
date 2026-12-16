"""Real-row test of MOBIUS endpoint cancellation. Uses check.py's odd sieve."""
from check import primes
from bisect import bisect_right
from collections import Counter,defaultdict,deque
from pathlib import Path
import json,sys
from math import gcd

X=100000000
U=580000
LO=67*X//100
HI=98*X//100
MAX_SMALL=35
CASES=[(150000006,35),(150000002,35),(150000016,7),(150000002,7)]
def divs(n):
    return [d for d in range(1,n+1) if n%d==0]
def mu(n):
    return (-1)**sum(n%p==0 for p in (5,7))
def left(v):
    return ((v*2654435761)>>31)&1

def graph(N,s,t,values,isprime):
    threshold=U//s
    arcs=defaultdict(list)
    for j,p in enumerate(values):
        if t*p*p>=HI: break
        lo=max(j+1,bisect_right(values,LO//(t*p)))
        hi=bisect_right(values,(HI-1)//(t*p))
        for q in values[lo:hi]:
            x=t*p*q
            if left(p)==left(q) or not isprime(N-x):
                continue
            v,w=(p,q) if left(p) else (q,p)
            if x*x>LO*HI:
                arcs[v].append(w)
            elif q<=threshold:
                arcs[w].append(v)
    return arcs

def reach(q,g,used):
    prev={q:0}
    todo=deque([q])
    while todo:
        p=todo.popleft()
        for r in g.get(p,()):
            if r not in prev and p*r not in used:
                prev[r]=p
                todo.append(r)
    return prev

def path(prev,last):
    a=[last]
    while prev[a[-1]]:
        a.append(prev[a[-1]])
    return a[::-1]

def audit(N,s,cert,isprime,highs,all_edges,all_r):
    assert gcd(s,N)==1
    A=Counter()
    used=set()
    g=0
    q,qp=cert['q'],cert['qprime']
    assert q!=qp and min(q,qp)*s>U and max(q,qp)*s<2*U
    assert [p['t'] for p in cert['layers']]==divs(s)
    high=set()
    for layer in cert['layers']:
        t,R,P=layer['t'],layer['R'],layer['vertices']
        assert P[0]==q and P[-1]==qp and len(P)%2==0 and len(P)==len(set(P))
        assert all(isprime(p) and p>MAX_SMALL for p in P)
        assert all(t*p<=U for p in P[1:-1])
        assert R>2*U and isprime(R) and R not in all_r
        all_r.add(R)
        w=-mu(s)*mu(s//t)
        rows=[(R,-w,[1,R])]
        for i,(p,r) in enumerate(zip(P,P[1:])):
            assert p*r>U and p*r not in all_edges
            all_edges.add(p*r)
            rows.append((p*r,w*(-1)**i,[1,p,r,p*r]))
        for b,val,D in rows:
            x=t*b
            assert x not in used and LO<x<HI and isprime(N-x)
            used.add(x)
            g+=int(isprime(x))*val
            for f in D:
                for e in divs(t):
                    d=e*f
                    if d<=U:
                        A[d]+=val
                    else:
                        high.add(d)
    assert not high&highs and g==1 and not any(A.values())
    highs.update(high)
    return dict(rows=len(used),hi_labels=len(high),lo_labels=len(A),G=g)

def run(N,s,isprime,highs,used,units):
    vals=[p for p in range(MAX_SMALL+1,112*U//(100*s)+1) if isprime(p)]
    starts=[v for v in vals if v*s>U and left(v)]
    ends={v for v in vals if v*s>U and not left(v)}
    graphs={t:graph(N,s,t,vals,isprime) for t in divs(s)}
    traces=[]
    bad=0
    for q in starts:
        if q*s in highs: continue
        trees={}
        ok=ends.copy()
        for t,arcs in graphs.items():
            trees[t]=reach(q,arcs,used)
            ok.intersection_update(trees[t].keys())
            if not ok: break
        if not ok:
            bad+=1
            continue
        for qp in sorted(ok):
            if qp*s in highs: continue
            paths={t:path(prev,qp) for t,prev in trees.items()}
            prod=[p*r for P in paths.values() for p,r in zip(P,P[1:])]
            if len(prod)!=len(set(prod)): continue
            cert=dict(q=q,qprime=qp,layers=[])
            local=set()
            for t in paths:
                R=75*X//(100*t)+1
                while R in units or R in local or not isprime(R) or not isprime(N-t*R):
                    R+=1
                local.add(R)
                cert['layers'].append(dict(t=t,R=R,vertices=paths[t]))
            cert['checks']=audit(N,s,cert,isprime,highs,used,units)
            traces.append(cert)
            break
        if len(traces)==12: break
    return dict(N=N,s=s,ends=[len(starts),len(ends)],attempts_failed=bad,
                edge_counts={str(t):sum(map(len,arcs.values())) for t,arcs in graphs.items()},
                residue_requirements={str(t):((-N)*pow(t,-1,3))%3 for t in divs(s)} if N%3 else {},
                supports=traces)

if __name__=='__main__':
    isprime=primes(X)
    pathfile=Path(__file__).with_name('row_cuts.json')
    verify='--verify' in sys.argv
    loaded=json.loads(pathfile.read_text()) if verify else []
    state=defaultdict(lambda:(set(),set(),set()))
    for i,(N,s) in enumerate(CASES):
        if verify:
            row=loaded[i]
            assert (row['N'],row['s'])==(N,s)
            for cert in row['supports']:
                assert audit(N,s,cert,isprime,*state[N])==cert['checks']
            if not row['supports']:
                assert len(set(row['residue_requirements'].values()))>=2
                assert row['residue_requirements']=={str(t):((-N)*pow(t,-1,3))%3 for t in divs(s)}
        else:
            row=run(N,s,isprime,*state[N])
            loaded.append(row)
        print(N,s,len(row['supports']),sum(t['checks']['rows'] for t in row['supports']),
              row['edge_counts'],row['residue_requirements'])
    if not verify:
        pathfile.write_text(json.dumps(loaded,separators=(',',':'))+'\n')
