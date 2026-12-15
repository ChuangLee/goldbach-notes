"""复核 SIFT 里局部商的筛权、Euler 投影与条件概率。"""
from fractions import Fraction as F
from itertools import product
from math import gcd,prod,lcm
from pathlib import Path
from collections import Counter
import json


def masks(S):
    for mask in product([0,1],repeat=len(S)):
        yield tuple(p for p,k in zip(S,mask) if k)


def omega(p,j=None):
    return F(1,p-(2 if j is None or j%p else 1))


def selberg(S,D):
    H={prod(T):prod(F(1,p-3) for p in T) for T in masks(S) if prod(T)<=D}
    G=sum(H.values())
    ld={}
    for T in masks(S):
        d=prod(T)
        if d>D:continue
        ld[d]=((-1)**len(T)*sum(h for a,h in H.items() if a%d==0)
                /G/prod(omega(p) for p in T))
    assert ld[1]==1
    assert max(abs(v) for v in ld.values())<=1
    lc=Counter()
    for d,v in ld.items():
        for e,w in ld.items():
            lc[lcm(d,e)]+=v*w
    def W(m):
        val=sum(v for d,v in ld.items() if m%d==0)**2
        assert val==sum(v for d,v in lc.items() if m%d==0)
        return val
    def predicted(j=None):
        return sum(v*prod(omega(p,j) for p in S if d%p==0) for d,v in lc.items())
    def direct(j=None):
        return sum(W(prod(T))*prod(omega(p,j) if p in T else 1-omega(p,j) for p in S)
                    for T in masks(S))
    assert direct()==predicted()==1/G
    for j in [1,2,5,7,35,39,55,77,385]:
        assert predicted(j)==direct(j)
    return W,predicted,ld,G


def test_local(cnt,bes):
    for p in [5,7,11,13,17,19]:
        rs=[1]+[-F(1,p-1)]*(p-1)
        for j in range(p):
            S=F(p,p-1) if j==0 else 1-F(1,(p-1)**2)
            for t in range(p):
                f=sum(rs[h]*rs[(w-h)%p]*rs[(-j*h-t*w)%p]
                      for h in range(p) for w in range(p))/p
                if t!=0 and (t+j)%p!=0:
                    assert f==S*omega(p,j)
                    cnt['S10_projected']+=1
                else:
                    assert f==0
                    cnt['S10_killed']+=1
                if t!=0 and (t+j)%p!=0:
                    for Q in range(1,p):
                        table=[n for n in range(p) if n and (n+j*Q)%p]
                        assert sum((n-t*Q)%p==0 for n in table)==1
                        assert F(1,len(table))==omega(p,j)
                        cnt['S9_prime']+=1
                elif t!=0 and (t+j)%p==0:
                    bes.setdefault('forgot_second_endpoint',dict(p=p,t=t,j=j,actual=str(f),
                                    wrong=str(S*omega(p,j))))


def test_multi(cnt,bes):
    for S,D in [((5,7),6),((5,7),35),((5,7,11),8),((5,7,11),70),((5,7,11,13),160)]:
        W,pred,ld,G=selberg(S,D)
        M=prod(S)
        vals={m:W(m) for m in range(M)}
        for m in range(M):
            assert vals[m]>=int(gcd(m,M)==1)
            if vals[m]>0 and gcd(m,M)>1:
                bes.setdefault('treat_majorant_as_indicator',dict(S=S,D=D,m=m,
                                majorant=str(vals[m]),indicator=0))
        for Q in [1,-4,9]:
            for j in [1,2,5,7,10,14,35,39,55,77,385]:
                # t=B'/c mod M. m has same small prime support as n'-tQ.
                expect=pred(j)*prod(1-F(1 if j%p==0 else 2,p) for p in S)
                for t in [k for k in range(1,M) if gcd(k*(k+j),M)==1][:5]:
                    actual=sum(vals[(n-t*Q)%M] for n in range(M)
                               if gcd(n*(n+j*Q),M)==1)/M
                    assert actual==expect,(Q,j,t,actual,expect)
                    cnt['S9_composite']+=1
                    if j%5==0 and pred(j)!=pred(None):
                        bes.setdefault('erase_lag_dependence',
                                dict(S=S,D=D,j=j,correct=str(pred(j)),wrong=str(pred(None))))
        cnt['S4_majorized_inputs']+=M
        cnt['S5_exact_optimum']+=1
    return dict(last_D=D,last_S=S,weights={str(d):str(v) for d,v in ld.items()},G=str(G))


def main():
    cnt=Counter()
    errors={}
    test_local(cnt,errors)
    stats=test_multi(cnt,errors)
    assert len(errors)==3
    output={'checks':dict(cnt),'negative_controls':errors,'one_sample':stats,'status':'ok'}
    s=json.dumps(output,indent=2,sort_keys=True)+'\n'
    Path(__file__).with_suffix('.json').write_text(s)
    print(s,end='')


if __name__=='__main__':
    main()
