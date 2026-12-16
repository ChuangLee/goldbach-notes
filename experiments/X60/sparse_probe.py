"""SPARSE.md §8 的精确测度转移、平方误命中和反例。只使用标准库。"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt
import json

def spf_grid(n):
    spf = list(range(n+1))
    for r in range(2,isqrt(n)+1):
        if spf[r] == r:
            for j in range(r*r,n+1,r):
                if spf[j] == j:
                    spf[j] = r
    return spf

def factors(spf,n):
    out=[]
    while n > 1:
        out.append(spf[n])
        n //= spf[n]
    return out

def squarefree(value):
    return len(set(value)) == len(value)

def test(N):
    # 这些带用来检查代数恒等式。其位置不满足渐近输入 (R)。
    zones = (((3,5),(7,11)),((13,17),(19,23)))
    banned = (1,1)
    entry = {r:(i,j) for i,zone in enumerate(zones) for j,band in enumerate(zone)
             for r in band if N%r}
    spf=spf_grid(N)
    def zone_factors(f):
        return [[r for r in f if r in entry and entry[r][0]==i] for i in (0,1)]
    # 一侧按真实解 q=P^+(N−t)，另一侧只用余商 nu。标签为 (t,带号对,u,q)。
    exact,rewritten,unsafe = Counter(),Counter(),Counter()
    for t in range(N//5+1,2*N//5+1):
        if spf[t] != t:
            continue
        f=factors(spf,N-t)
        q=f.pop()
        if q <= isqrt(N) or not squarefree(f):
            continue
        m=(N-t)//q
        choices=zone_factors(f)
        for r,s in product(*choices):
            b=entry[r][1],entry[s][1]
            if b == banned:
                continue
            u=m//(r*s)
            exact[t,b,u,q] += Fraction(1,len(choices[0])*len(choices[1]))
    for r,s in product(*(sorted(p for p,ij in entry.items() if ij[0]==i) for i in (0,1))):
        A=r*s
        b=entry[r][1],entry[s][1]
        if b == banned:
            continue
        for nu in range((N-2*N//5+A-1)//A,(N-N//5-1)//A+1):
            t=N-A*nu
            if spf[t] != t:
                continue
            f=factors(spf,nu)
            q=f.pop()
            if q <= isqrt(N) or not squarefree(f):
                continue
            u=nu//q
            choices=zone_factors(f)
            wt=Fraction(1,(1+len(choices[0]))*(1+len(choices[1])))
            key=t,b,u,q
            unsafe[key] += wt
            if r not in f and s not in f:
                rewritten[key] += wt
    assert exact==rewritten
    defects=unsafe-rewritten
    assert defects
    assert all(any((N-t)%(r*r)==0 for r in entry) for t,_,_,_ in defects)
    answer={"N":N,"atoms":len(exact),"measurement_equal":True,"weighted_mass":str(sum(exact.values())),
            "unchecked_overlap_mass":str(sum(defects.values())),"first_overlap":list(sorted(defects)[0])}
    return answer

def counterexample():
    # 固定带号与余商后，乘积为一个带的一枚素数乘另一个带的一枚素数。
    # 只看删去其中任一坐标后的边际不能恢复配对。
    rows=[(3,13),(5,17)]
    shifted=[(3,17),(5,13)]
    for j in (0,1):
        assert Counter(row[j] for row in rows)==Counter(row[j] for row in shifted)
    assert set(rows).isdisjoint(shifted)
    return {"first":rows,"second":shifted,"each_one_coordinate_deletion_agrees":True,
            "full_total_variation":1}
if __name__=="__main__":
    print(json.dumps({"version":1, "K_mock":2,
        "actual_ordinal_cases":[test(n) for n in (130042,317266,640018)],
        "same_observed_different_target":counterexample()},ensure_ascii=False,indent=2))
