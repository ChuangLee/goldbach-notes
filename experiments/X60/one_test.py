"""X65 ONEPRIME. Small true-prime tables for removal and recovery only."""
from collections import Counter,defaultdict
from fractions import Fraction
from itertools import product
from math import gcd,isqrt,prod
from pathlib import Path
import json
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent/"X69"))
from real_check import table

CENTERS=(4194304,4790722,5242886)
# 每个参数元组为 D,delta,k,K,大素数四次阈值的幂,给定微带
PARAMS=[
  (181,Fraction(1),2,1,3,((3,5),)),
  (257,Fraction(1,4),2,1,3,((3,5),)),
  (307,Fraction(1),3,1,2,((3,5),(7,11))),
  (379,Fraction(1),3,2,2,((3,5),(7,11))),
]
def factors(n,lpf):
    a=[]
    while n>1:
        q=lpf[n]
        a.append(q)
        n//=q
    return tuple(a[::-1])

def case(N,ps,lpf):
    D,delta,k,K,high,bands=ps
    vmax=(1+delta)*D
    qmin=2*N//(5*vmax)
    qmax=(4*N)//(5*D)
    assert all(gcd(list_[0],list_[-1])==1 for list_ in bands)
    assert all(lpf[p]==p for band in bands for p in band)
    assert qmin>=isqrt(N)
    qvals=[q for q in range(qmin,qmax+1) if lpf[q]==q and N%q]
    # 最大素数之外按给定非交带固定顺序，每带恰一枚。
    def valid(u):
        return len(u)==len(bands) and all(x in b for x,b in zip(u,bands))
    # 只记有理的 h(mq)，全表共用的 S(N) 和 1/L 留在外部。
    def h(a):
        return prod(Fraction(p-1,p-2) for p in set(a))
    def begin():
        return defaultdict(lambda:[0,Fraction(0)])
    direct=begin()
    reverse=begin()
    first_qr=None
    for m in range(D+1,int(vmax)+1):
        if gcd(m,N)>1:continue
        f=factors(m,lpf)
        if len(f)!=k or not valid(f[:-1]) or f[-1]**4<=D**high:continue
        for q in qvals:
            p=N-m*q
            if not N<5*p<3*N:continue
            a=prod(f[:K])
            r=f[-1]
            v=q*(m//a)
            assert q>isqrt(N) and q==lpf[v] and r==lpf[v//q]
            key=(q,r,m//(r*a))
            row=direct[key]
            row[0]+=int(lpf[p]==p)
            row[1]+=h(f+(q,))
            if first_qr is None and lpf[p]==p:
                first_qr=dict(p=p,m=m,a=a,q=q,r=r,v=v)
    # 独立反向枚举候选 k 元组后按 v 恢复，不借用上述 m 列。
    omitted=list(product(*bands[:K]))
    restored=list(product(*bands[K:]))
    rmax=int(vmax)//prod(min(b) for b in bands)
    rval=[r for r in range(3,rmax+1) if lpf[r]==r and r**4>D**high]
    failure=None
    for q,r,j in product(qvals,rval,restored):
        v=q*r*prod(j)
        if gcd(v,N)>1:continue
        if lpf[v]!=q or lpf[v//q]!=r or factors(v//(q*r),lpf)!=j:continue
        key=(q,r,v//(q*r))
        by_v=[]
        for i in omitted:
            a=prod(i)
            if gcd(a,N)>1 or max(i+j)>=r:continue
            p=N-a*v
            if not N<5*p<3*N:continue
            m=(N-p)//q
            inside=D<m<=vmax
            if lpf[p]==p:
                by_v.append(dict(a=a,p=p,m=m,inside=inside))
            if not inside:continue
            row=reverse[key]
            row[0]+=int(lpf[p]==p)
            row[1]+=h(i+j+(q,r))
        if len({x["inside"] for x in by_v})==2 and failure is None:
            failure=dict(N=N,D=D,q=q,r=r,v=v,rows=by_v)
    assert direct==reverse,(N,D,len(direct),len(reverse))
    assert first_qr and direct
    qs=Counter()
    for (q,r,u),(n,_) in direct.items():
        qs[q]+=n
    return dict(N=N,D=D,delta=str(delta),k=k,K=K,
         high_power_quarters=high,bands=bands,group_size=len(direct),
         real_hits=sum(x[0] for x in direct.values()),q_count=len(qs),
         q_with_hits=sum(bool(x) for x in qs.values()),q_max=max(qs.values()),
         conditional_empty=sum(not x[0] for x in direct.values()),
         exact_h_numerics=str(sum(x[1] for x in direct.values())),
         example=first_qr,window_failure=failure,
         kind='base' if N==CENTERS[0] else 'holdout')

def main():
    lpf,_=table(max(CENTERS))
    rows=[case(n,ps,lpf) for n in CENTERS for ps in PARAMS]
    assert any(r["window_failure"] for r in rows)
    ans=dict(cases=rows,groups=sum(r["group_size"] for r in rows),
       real=sum(r["real_hits"] for r in rows),
       failed_without_window=sum(bool(r["window_failure"]) for r in rows))
    Path("one_test.json").write_text(json.dumps(ans,indent=2,ensure_ascii=False)+"\n")
    for r in rows:
        print(r['N'],r['D'],r['k'],r['K'],r['real_hits'],r['group_size'],r['q_count'])
    print({k:v for k,v in ans.items() if k!='cases'})
    print(next(r['window_failure'] for r in rows if r['window_failure']))
if __name__=="__main__":main()
