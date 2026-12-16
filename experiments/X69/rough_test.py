"""X65 ROUGH 的有限真值、单侧唯一函数和幂次预算。"""
import json
from math import gcd,log,exp,prod
from collections import Counter
from pathlib import Path
from real_check import table,root8,BASE,HOLDOUT

def margins():
    eps,beta,sigma,lo,hi,tol=.001,.00002,.000001,.09,.091,.005
    h=(1-log(2))/2+tol*log(2)
    c0=2.24*log(2)-1.5
    out={
       'raw': (1-6*h-.05)*lo-(3-6*h)*beta,
       'joined':(c0-.05)*lo-(c0+2)*beta,
       'tilt':(.5*(1-exp(-.6))-.26*.6)*(lo-beta)-.06*lo,
       'Poisson':1.6*log(2)*(1-beta/lo)-1,
       'clip': lo*.002-3*beta-16*sigma,
       'trace':(lo*.048-.32/1000-3*eps)/2-3*beta-16*sigma,
       'Bernstein':lo*.025-2*eps-3*beta-16*sigma,
       'CUT':lo*.025-2*eps-2*beta-16*sigma,
       'denominator':.357-.32-8*sigma-hi*.4,
       'sparse_low_freq':eps-2*beta,
       'terminal_window':.008-2*eps-2*beta,
    }
    assert min(out.values())>0,out
    return out

def case(N,e8,P0,lpf,parity):
    # 固定量由整数运算比较，不用浮点数测幂次边界。
    threshold = root8(N**e8)
    D = root8(N**(8-e8))
    P = prod(p for p in range(2,P0+1) if lpf[p]==p)
    rows=[]
    sq=[0]*4
    counts=[0,0,0,0]
    first=None
    n0,n1=N//4+1,(3*N-1)//4
    for n in range(n0,n1+1):
        y=N-n
        if gcd(n,N*P)!=1 or gcd(y,P)!=1:continue
        counts[0]+=1
        p,q=lpf[n],lpf[y]
        counts[1]+=int(p>threshold)
        counts[2]+=int(q>threshold)
        if p<=threshold or q<=threshold:continue
        counts[3]+=1
        a,b=n//p,y//q
        assert max(a,b)<=D and gcd(a,b)==1 and gcd(a*b,P)==1
        assert p!=q and p>D and q>D
        # 恢复删去 P0<r<=D 段的全部素数幂后的残余列。
        def strip(v):
            r=1
            while v>1:
                p=lpf[v]
                if not(P0<p<=D and N%p): r*=p
                v//=p
            return r
        assert strip(n)==p and strip(y)==q
        i=2*parity[a]+parity[b]
        sq[i]+=1
        rows.append((p,q,a,b))
        if first is None and a>1 and b>1:first=(n,p,q,a,b)
    assert len(rows)==counts[3] and sum(sq)==counts[3]
    edges=[r for r in rows if r[2]==1]
    M=len(edges)
    assert len({p for p,q,a,b in edges})==M
    weight=Counter(q for p,q,a,b in edges)
    # 选加权中位数处使符号和最小的一个前缀。
    csum=0
    best=(M,-1)
    for q in sorted(weight):
        csum+=weight[q]
        best=min(best,(abs(2*csum-M),q))
    qcut=best[1]
    def B(q):return 1 if q<=qcut else -1
    A={p:B(q) for p,q,a,b in edges}
    assert max(weight.values())<=D and best[0]<=max(weight.values())
    assert sum(A[p]*B(q) for p,q,a,b in edges)==M
    assert sum(A.values())**2==sum(B(q) for p,q,a,b in edges)**2
    assert sum(A.values())**2==best[0]**2
    assert all(A.get(p,0)==0 for p,q,a,b in rows if a>1)
    # 一旦 a>1，p<=3N/(4(P0+1)) < N/4，在 a=1 的 A 地址之外。
    left=Counter(p for p,q,a,b in rows)
    return dict(N=N,kind='base' if N in BASE else 'holdout',eighths=e8,
          small_sieve=P0,prime_threshold=threshold,cofactor_cap=D,
          inner=[n0,n1],eligible=counts[0],left=counts[1],right=counts[2],
          both=counts[3],cofactor_parity=sq,nontrivial_example=first,
          max_left_multiplicity=max(left.values()),
          singleton=dict(M=M,distinct_q=len(weight),max_q_multiplicity=max(weight.values()),
          B_cut=qcut,A_B_signed_sum=M,product_of_real_marginal_means=(best[0]/M)**2,
          signed_fraction_after_reopening_all_a=M/len(rows)))
def main():
    cs=BASE+HOLDOUT
    p,s=table(max(cs))
    cases=[case(N,e,t,p,s) for N in cs for e,t in ((5,5),(6,7))]
    assert all(x["singleton"]["M"]>100 for x in cases)
    obj={"margins":margins(),"cases":cases,
      "total_pair_checks":sum(x['both'] for x in cases),
      "total_singleton_checks":sum(x['singleton']['M'] for x in cases)}
    Path("rough_test.json").write_text(json.dumps(obj,ensure_ascii=False,indent=2)+"\n")
    for x in cases:
        print(x['N'],x['eighths'],x['eligible'],x['both'],
              x['singleton']['M'],x['singleton']['max_q_multiplicity'],
              x['singleton']['product_of_real_marginal_means'])
    print(json.dumps({k:v for k,v in obj.items() if k!='cases'},indent=2))
if __name__=="__main__": main()
