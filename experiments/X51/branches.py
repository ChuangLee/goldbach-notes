"""One copy per central prime. Two constructions of the full white graph."""
from collections import defaultdict
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json,sys

from walk import HERE,graph
import bounded,resolution


def factors(B):
    f=[0]*(B+1)
    for k in range(2,B+1):
        if f[k]:
            continue
        for j in range(k,B+1,k):
            f[j]=k
    return f


def arithmetic(N,f):
    # Reverse construction. No equivalence closure. Greatest factor only.
    roots=list(range(N//3+1,N//2))
    allp=[p for p in roots if f[p]==p]
    def white(v):
        return f[v]**2>N and N%f[v]
    rows={}
    for p in allp:
        n=N-p
        if not white(n):
            rows[p]=[0,0]
            continue
        q=f[n]
        other=[N-u for u in range(q,N,2*q)]
        w=sum(bool(white(i)) for i in other)
        rows[p]=[w,len(other)-w]
    return rows


def physical(N):
    _,y,b,ids=graph(N)
    out={}
    for p in ids:
        out[p]=[sum(len(y[q]) for q in y[p]),sum(b[q] for q in y[p])]
    return out


def instance(caps,k):
    return [dict(caps={str(j):v for j,v in caps.items()},
                 rows={str(j):{str(i):j**i for i in range(k+1)} for j in caps}),
            {str(j):int(j==0) for j in caps}]


def verify(N,rows,f):
    assert rows==arithmetic(N,f)
    selected=defaultdict(list)
    for p,(w,b) in rows.items():
        assert (w+b==1)==(N-p==f[N-p])
        if w==1:
            selected[b].append(p)
    cats=sorted(set(selected)|{0})
    return selected,{j:len(selected[j]) for j in cats}


def sweep(a,b,f):
    samples=0
    count=[0]*4
    relax=[0]*4
    strict=[0]*4
    earliest={}
    allcaps=[]
    totalnodes=0
    for N in range(a,b+1,2):
        rows=physical(N)
        samples+=len(rows)
        groups,caps=verify(N,rows,f)
        profile=[]
        for k in range(len(count)):
            data,task=instance(caps,k)
            ans=bounded.solve(data,task)
            totalnodes+=ans['visited']
            real=resolution.solve(dict(sites=list(caps),caps=list(caps.values()),order=k))
            d=int(ans['diameter'])
            q=Fraction(real['diameter'])
            assert d<=q and (not k or d<=profile[-1])
            profile.append(d)
            count[k]+=bool(d)
            relax[k]+=q>d
            strict[k]+=int(q)>d
            types=['true'] if d else []
            if q>d:
                types.append('fractional')
            if int(q)>d:
                types.append('floor')
            for case in types:
                key=case+str(k)
                if key in earliest:
                    continue
                bags=[[p for j,m in w.items() for p in groups[int(j)][:m]] for w in ans['worlds']]
                assert len(set(bags[0]+bags[1]))==sum(map(len,bags))
                assert sum(f[N-p]==N-p for p in bags[0])-sum(f[N-p]==N-p for p in bags[1])==d
                totals=[ [sum(rows[p][1]**e for p in w) for e in range(k+1)] for w in bags]
                assert totals[0]==totals[1]
                earliest[key]=dict(N=N,caps=caps,integer=ans,real=real,
                                     roots=bags,moments=totals[0],
                                     sites={str(p):rows[p]+[N-p] for p in bags[0]+bags[1]})
        allcaps.append([N,len(rows),list(map(list,caps.items())),profile])
    return dict(window=[a,b],samples=samples,true=count,gap=relax,floor_gap=strict,first=earliest,
                visited=totalnodes,profiles=allcaps)


def main():
    f=factors(10000)
    out=[]
    for a,b in [(40,1200),(1202,10000)]:
        r=sweep(a,b,f)
        print({k:r[k] for k in ['samples','true','gap','floor_gap','visited']},
              {k:[v['N'],v['roots']] for k,v in r['first'].items()},flush=True)
        out.append(r)
    first=out[0]['first']['true1']
    inp=instance(first['caps'],1)
    for name,raw in [('branches',out),('white-input',inp)]:
        path=HERE/(name+'.json')
        result=json.dumps(raw,sort_keys=True,separators=(',',':'))+'\n'
        if '--check' in sys.argv:
            assert path.read_text()==result
        else:
            path.write_text(result)


if __name__=='__main__':
    main()
