"""All lengths of arithmetic walks. Independent direct computation by degree."""
from collections import Counter
from functools import lru_cache
from math import isqrt
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
from quotient import Span
import continuation


@lru_cache(None)
def prime(n):
    return n>=2 and all(n%u for u in range(2,isqrt(n)+1))


def graph(N):
    # No factoring in the generator. Use X52 equivalence and propagation.
    root={i:i for i in range(1,N,2)}
    def find(i):
        if root[i]!=i:
            root[i]=find(root[i])
        return root[i]
    for a in range(3,isqrt(N)+1,2):
        for i in range(a,(N-1)//a+1,2):
            x,y=find(i),find(i*a)
            root[max(x,y)]=min(x,y)
    dark={find(i) for i in root if i*i<=N or N%i==0}
    owner={i:find(i) if find(i) not in dark else 0 for i in root}
    nodes=sorted(set(owner.values())-{0})
    near={v:[] for v in nodes}
    hit=Counter()
    for i,v in owner.items():
        if v:
            u=owner[N-i]
            if u:
                near[v].append(u)
            else:
                hit[v]+=1
    for v in nodes:
        assert len(set(near[v]))==len(near[v])
        assert all(v in near[u] for u in near[v])
    probes=[p for p in range(N//3+1,N//2) if prime(p)]
    assert all(owner[p]==p for p in probes)
    return nodes,near,hit,probes


def synth(N,extra):
    nodes,Y,b,ids=graph(N)
    if not ids:
        return None
    moves={str(v):{str(u):1 for u in Y[v]} for v in nodes}
    moves['sink']={str(v):k for v,k in b.items() if k}
    starts={'black':{'sink':1}}
    if extra:
        starts['white']={str(v):1 for v in nodes}
    return dict(mode='questions',starts=starts,moves={'next':moves},
                outputs={str(p):{str(p):1} for p in ids},
                known={'total':{str(p):1 for p in ids}},
                goal={str(p):int(prime(N-p)) for p in ids})


def solve(N):
    nodes,Y,b,ids=graph(N)
    # Directly generate 1, A1, A^2 1, ... and b, Ab, ... on the actual graph.
    goal={p:1 for p in ids if prime(N-p)}
    bases=[Span(),Span()]
    out=[None,None]
    known={p:1 for p in ids}
    for i,s in enumerate(bases):
        s.insert('sum',known)
        if not s.reduce(goal)[0]:
            out[i]=-1
    v={q:1 for q in nodes}
    c={q:b[q] for q in nodes}
    white=set(nodes)
    def push(f):
        return {q:sum(f[r] for r in Y[q]) for q in nodes}
    while True:
        smaller={q for q in white if not b[q] and set(Y[q])<=white}
        if len(smaller)==len(white):
            break
        white=smaller
    forever=[p for p in ids if p in white]
    for p in goal:
        assert p in white
    impossible=bool(goal and set(forever)-set(goal))
    for k in range(1,len(nodes)+1):
        if out[1] is not None and (impossible or out[0] is not None):
            break
        v=push(v)
        step={p:c[p] for p in ids if c[p]}
        f={p:v[p] for p in ids if v[p]}
        for i,s in enumerate(bases):
            if out[i] is not None or not i and impossible:
                continue
            s.insert('b'+str(k),step)
            if i:
                s.insert('w'+str(k),f)
            if not s.reduce(goal)[0]:
                out[i]=k
        c=push(c)
    witness=None
    if impossible:
        witness=[min(goal),min(set(forever)-set(goal))]
    return [N,len(nodes),len(ids),*out,witness]


def sweep(lo,hi):
    rows=[solve(N) for N in range(lo,hi+1,2)]
    count=Counter()
    tests=set()
    for i in [3,4]:
        d=[x[i] for x in rows]
        count[str(i)]=sorted(Counter('never' if v is None else str(v) for v in d).items())
        for y in (None,max(v for v in d if v is not None)):
            if y in d:
                tests.add(rows[d.index(y)][0])
    direct=[]
    for N in sorted(tests):
        for extra in (False,True):
            job=synth(N,extra)
            if job:
                res=continuation.solve(job)
                target=rows[(N-lo)//2]
                assert res['depth']==target[3+extra],(N,extra,res['depth'],target)
                direct.append(dict(N=N,extra=extra,rank=res['rank'],depth=res['depth'],
                                   decision=res['decision'],smaller=res.get('shorter')))
    return dict(interval=[lo,hi],counts=count,witness=next((r for r in rows if r[-1]),None),
                checked=direct,rows=rows)


def totals():
    # The hidden word of length k-1 encodes a k-factor row. All syntactically
    # allowed words of every length must be covered, with arbitrary mixtures.
    start={'all':1,'odd':-1,'single':1,'t1':1}
    moves={'all':{'all':1},'odd':{'odd':-1}}
    outputs={'all':{'all':1},'parity':{'odd':1}}
    for d in [3,5,6]:
        k=lambda j:str(d)+'/'+str(j%d)
        start[k(1)]=1
        for i in range(d):
            moves[k(i)]={k(i+1):1}
            outputs[k(i)]={k(i):1}
    for i in range(1,7):
        moves['t'+str(i)]={'t'+str(i+1):1}
    # length 7,13,... (k is the row order), a paid nonperiodic initial offset
    for i in range(7,13):
        moves['t'+str(i)]={'t'+str(i+1 if i<12 else 7):1}
    giv=dict(mode='worlds',starts={'first':start},moves={'add':moves},outputs=outputs,
             goal={'single':1})
    failed=continuation.solve(giv)
    plus=dict(giv,outputs=dict(outputs,tail={'t7':1}),cost={'tail':1})
    gained=continuation.solve(plus)
    assert not failed['decision']['possible'] and gained['decision']['query']==['tail']
    return dict(start=giv,plus=plus,failed=failed,gained=gained)


def main():
    test=totals()
    print('order of first failure',test['failed']['first_failure']+1,flush=True)
    runs=[]
    for a,b in [(40,400),(402,1200)]:
        run=sweep(a,b)
        print(a,b,run['counts'],run['witness'],flush=True)
        runs.append(run)
    return [('future-input',test['start']),('future-repair',test['plus']),('exits',synth(212,True)),
            ('walk',dict(arithmetic=runs,old=test['failed'],new=test['gained']))]


if __name__=='__main__':
    for name,out in main():
        raw=json.dumps(out,sort_keys=True,indent=2)+'\n'
        path=HERE/(name+'.json')
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
