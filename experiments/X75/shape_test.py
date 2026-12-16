#!/usr/bin/env python3
"""逐个比对 SHAPE 的交替和、首次越界和六枚公式。"""
from collections import Counter
from math import comb, log, prod
from pathlib import Path
import json
from cross_test import tables


def partitions(n, k, lo=1):
    if k == 1:
        if n >= lo:
            yield (n,)
        return
    for i in range(lo, n//k + 1):
        for tail in partitions(n-i, k-1, i):
            yield (i,) + tail


def sums(w):
    data = [(0,0)]
    for t in w:
        data += [(i+1,b+t) for i,b in data]
    return data


def compute(w, tol=0):
    # All quantities doubled, integer-valued on integer inputs.
    k = len(w)
    r = k // 2
    n = k - 1
    m, a = w[0], w[-1]
    L = sum(w)
    E = L-k*m
    B = comb(k-2, r-1)
    sg = (-1)**(r-1)
    C = sum((-1)**j*max(L-2*b,0) for j,b in sums(w))
    T = [0]*(n+1)
    for j,b in sums(w[1:]):
        T[j] += min(2*m,max(0,2*b-L+2*m))
    residue = {}
    residue['S1'] = max(0,sg*C-2*B*m,-2*B*(r-2)*m-r*sg*C,
                B*(2*r*m-2*(r-1)*E+r*(E-(a-m)))-r*sg*C)
    residue['S2'] = max(0,sg*C*r-B*L,-2*(r-2)*B*L-r*(2*r+2)*sg*C)
    if not tol:
        # S3 as exact weighted stopping fractions with common denominator n!.
        from math import factorial
        fold = 0
        prev = 0
        for j in range(1,n+1):
            cur = T[j]*factorial(j)*factorial(n-j)
            assert cur >= prev
            fold += (-1)**(j-1)*comb(n-1,j-1)*(cur-prev)
            prev = cur
        residue['S3'] = abs(C*factorial(n)-fold)
    residue['S5'] = abs(sg*C - 2*B*m - 2*sum((-1)**(r-j)*T[j] for j in range(1,r)))
    ell = L-2*a
    other = -2*sum((-1)**j*max(0,ell-2*b) for j,b in sums(w[:-1]))
    residue['S6'] = abs(C-other)
    U = 2*max(0,min(2*m,max(ell,0))-sum(max(0,ell-2*b) for b in w[1:-1]))
    if k in [4,6]:
        residue['S7'] = abs(max(-C,0)-U)
    if k == 6 and C < -tol:
        assert 15*m < 2*L+tol and a > 5*m-L/3-tol and -tol < ell < 2*(m+w[1])+tol
    assert max(residue.values()) <= tol, (w,residue,C)
    return C/2,U/2,residue


def sweep(k, Lmax):
    stats, extremal = Counter(), {}
    disagreement = None
    for L in range(k,Lmax+1):
        for w in partitions(L,k):
            C,U,_ = compute(w)
            flag = 'negative' if C<0 else 'zero' if C==0 else 'positive'
            stats[flag] += 1
            for key,v in [('min',-1),('max',1)]:
                if key not in extremal or extremal[key]['ratio']*v < C/L*v:
                    extremal[key] = dict(w=w,C=C,ratio=C/L)
            if abs(U-max(0,-C)) > 0 and disagreement is None:
                disagreement = dict(w=w, C=C, predicted=U)
    return dict(k=k,total_max=Lmax,signs=stats,extrema=extremal,applied_S7=disagreement)


def real(N):
    sp,mu,omega,pp=tables(N)
    stats,witness,err = Counter(),{},Counter()
    for x in range(2,N+1):
        if mu[x] != 1 or omega[x] not in [4,6]:
            continue
        p=[]
        row=x
        while row>1:
            p.append(sp[row])
            row//=sp[row]
        w=tuple(map(log,p))
        C,U,res=compute(w,2e-9)
        for key,value in res.items():
            err[key]=max(err[key],value)
        flag='negative' if C<-1e-10 else 'positive' if C>1e-10 else 'zero'
        ix=f'{len(w)}_{flag}'
        stats[ix]+=1
        if ix not in witness:
            witness[ix]=dict(x=x,p=p,C=C,S7=U)
        if len(w)==6 and C<-1e-10:
            los=sum(max(0,log(x)/2-w[-1]-b) for b in w[1:-1])
            cls='negative_with_loss' if los>1e-10 else 'negative_full'
            stats[cls]+=1
            if cls not in witness:
                witness[cls]=dict(x=x,p=p,C=C,S7=U,deduction=2*los)
    return dict(N=N,counts=stats,first=witness,max_residue=err)


def outside():
    sp,_,_,_=tables(200000)
    primes=[i for i in range(2,len(sp)) if sp[i]==i]
    rows=[]
    for k in (4,6,8,10,12,14):
        for lo in (7,31,53):
            ps=[p for p in primes if p>=lo][:k-1]
            for high in (ps[-1]+1,lo**3):
                p=ps+[next(t for t in primes if t>=high)]
                C,U,_=compute(tuple(map(log,p)),1e-6)
                rows.append(dict(x=str(prod(p)),p=p,C=C,ratio=C/log(prod(p)),S7_model=U))
    return rows


if __name__=='__main__':
    payload=dict(integer=[sweep(k,t) for k,t in [(4,48),(6,42),(8,34),(10,28),(12,24)]],
                 real=real(500000),transfer=outside())
    Path('shape_test.json').write_text(json.dumps(payload,ensure_ascii=False,indent=2)+'\n')
    print(payload['integer'])
    print(payload['real'])
