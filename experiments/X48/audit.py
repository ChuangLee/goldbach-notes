"""Checks independent of the primary integer mesh and C++ sieve implementations."""
import json
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt,log
from itertools import product
from collections import Counter
import sys
from bounds import module
from real import read, price, root, iter_counts, point
from slices import solve


def constants(out):
    # V3 uses a different interpolation, a different quadrature, and t not w.
    v=module('v3grid','x/rev/gen/V3/run.py')
    grid=v.Sieve(1800)
    rule=v.gauss(64)
    def cap(t):return min((1+t)/2,(32-34*t)/39,57/64-1.5*t)
    def f(s):return max(0,grid.primitive(1,1/s)/s)
    def integral(u,F):
        def a(t):
            s=(cap(t)-t)/t
            return F(s)/t**2
        gridpts=[1/12,1/11,1/9,1/7,25/128,57/288,1/u]
        pts=sorted(set(t for t in gridpts if 1/12<=t<=1/u))
        return sum(v.integrate(a,t,b,rule) for t,b in zip(pts,pts[1:]))
    def screen(u):
        return (12*f(6)-integral(u,grid.upper),12*grid.upper(6)-integral(u,f),
                u*(f(u)+grid.upper(u))/2-1)
    def check(z,bracket):
        assert float(bracket[0])<=z<=float(bracket[1]),(z,bracket)
    case=json.loads((out/'cover.json').read_text())['cases'][0]
    i=screen(5);j=screen(7)
    for name,first,second in zip(('L','U','r'),i,j):
        check(first,case[name+'_i'])
        check(second,case[name+'_j'])
    gap=(4*j[0]-3*(j[1]*i[2]-i[0]))/7
    tol=(j[1]*i[2]-i[0])/(j[0]+j[1]*i[2]-i[0])
    assert float(case['G_lower'])<=gap
    assert tol<=float(case['sparse_ratio_upper'])
    half=json.loads((out/'bounds.json').read_text())
    for row in half['rows']:
        u=float(Q(row['u']))
        check(v.J(u,rule),row['ordinary'][1])
        check(log(u-1),row['ordinary'][0])
        if row['start']=='12':
            check(screen(u)[0],row['lower_sieve_formula'])
    return dict(screen5=list(i),screen7=list(j),G_lower_sample=gap,sparse_ratio_sample=tol)


def trial(n):
    a=[]
    for j in range(2,isqrt(n)+1):
        while n%j==0:
            a.append(j)
            n//=j
    if n>1:a.append(n)
    return a


def raw_checks(bin_path,cover,next_binary):
    ns=[64,86,100,242,312,352,384,432,488,630,770,1280,1610,2246,5104,8128,8192,13566]
    rows=read(bin_path,ns)
    covers=cover.run(next_binary,ns)
    facts=[trial(i) for i in range(max(ns)+1)]
    p=[int(len(x)==1) for x in facts]
    for row,cov in zip(rows,covers):
        N=row['N']
        strict=[n for n in range(N) if N<3*n<2*N]
        shell=[n for n in range(N) if N<4*n<=3*N]
        def shift(L):
            classes=[[] for i in range(210)]
            for x in L:classes[x%210].append(x)
            return {a:b for c in classes for a,b in zip(c,c[1:]+c[:1])}
        rot=shift(strict)
        for i in [0,1]:
            src=[n for n in strict if p[N-(rot[n] if i else n)]]
            whole=Counter(len(facts[n]) for n in src)
            assert all(x==whole[j] for j,x in enumerate(row['whole'][i]))
            for u,r in zip([Q(4),Q(22,5),Q(5)],point(row,i)):
                expected=Counter(len(facts[n]) for n in src
                                 if facts[n][0]**u.numerator>N**u.denominator)
                assert sum(expected.values())==sum(r)
                assert [expected[j] for j in range(1,5)]==r
            for q,counts in iter_counts(row,i):
                cut=q if q else root(N,Q(1,4))+1
                c=Counter(len(facts[n]) for n in src if facts[n][0]>=cut)
                assert [c[j] for j in range(1,5)]==counts
            assert row['aux'][10+i]==sum(len(facts[n])==2 and facts[n][0]**4>N and
                facts[n][0]**40<=N**19 for n in src)
        rot=shift(shell)
        got={}
        for n in shell:
            for q in set(facts[n]):
                if q**8<=N or q**200>N**99: continue
                r=facts[n][0]
                if q!=r and q*q*r**12<=N:continue
                slot=int(q!=r)
                z=got.setdefault(q,[0]*6)
                z[slot]+=1
                z[slot+2]+=p[N-n]
                z[slot+4]+=p[N-rot[n]]
        assert got==dict(row['shell'])
        rot=shift(strict)
        for tag,d in cov['observations'].items():
            i,j=map(int,tag.split('/'))
            c=[0]*9
            for y in strict:
                x=N-y
                R=lambda n: (not p[n]) and facts[n][0]**j>N
                Y=facts[y][0]**i>N
                X=facts[x][0]**j>N
                c=[a+b for a,b in zip(c,[Y,Y and not p[y],Y and R(x),Y and R(x) and not p[y],
                  Y and R(rot[x]),Y and R(rot[x]) and not p[y],X and p[y],Y and p[x],
                  X and Y and not p[y]])]
            assert c==d['raw']
    return ns


def group_checks():
    # q groups can change the positive-part price either way. Hold all
    # four totals fixed and require both groups to be nonempty.
    found={}
    for a in product(range(1,6),range(1,6),range(4),range(3)):
        b=(6-a[0],6-a[1],3-a[2],2-a[3])
        if not (0<=a[2]<=a[0] and 0<=a[3]<=a[1] and 0<=b[2]<=b[0] and 0<=b[3]<=b[1]):continue
        v=price([a,b])
        sign='above' if v[0]>v[1] else 'below' if v[0]<v[1] else 'equal'
        if sign not in found:found[sign]=dict(input=[a,b],terms=list(map(str,v)))
    assert set(found)=={'above','below','equal'}
    return found


def flow_checks():
    # Compare the cost of every binary 2x2x2 mask with the complete
    # minimum table. Cells are assigned capacity 0 or 1 for zero-cost slots.
    cells=list(product(range(2),repeat=3))
    def folded(w):
        return tuple(sum(w[i] for i,k in enumerate(cells) if k[a]==p and k[b]==q)
                     for (a,b) in [(0,1),(0,2),(1,2)] for p,q in product([0,1],repeat=2))
    groups={}
    for r in product([0,1],repeat=8):groups.setdefault(folded(r),[]).append(r)
    test=0
    for g in groups.values():
        if len(g)==1:continue
        for caps in product([0,1],repeat=8):
            cost=min(sum(x*(1-c) for x,c in zip(r,caps)) for r in g)
            for r in g:
                F,s,_,_=solve(dict(zip(cells,r)),dict(zip(cells,caps)),dict.fromkeys(cells,1),2,2)
                assert s==cost and tuple(F[k] for k in cells) in g
                test+=1
    return dict(fibers=len(groups),flexible_checked=test)


if __name__=='__main__':
    out=Path(sys.argv[3])
    cov=module('cover_data','experiments/X48/cover-read.py')
    data=dict(quadrature={k:[round(x,8) for x in v] if type(v)==list else round(v,8)
                          for k,v in constants(out).items()},
              trial_division=raw_checks(sys.argv[1],cov,sys.argv[2]),q_merges=group_checks(),flow=flow_checks())
    print(json.dumps(data,indent=2))
