"""Exact exponent grid for keeping one geometry disjoint from a short Type II interval."""
from fractions import Fraction as Q
from itertools import combinations
import json

def low(points):
    assert sum(points)==1 and len(set(points))==len(points)
    return set(points)|{i+j for i,j in combinations(points,2) if i+j<Q(1,2)}

def packet(q,tri):
    seen=low(q)|low(tri)
    for i in q:
        u=(1-i)/3
        star=[i,u-Q(2,1000),u,u+Q(2,1000)]
        assert max(i+j for j in star[1:])<Q(498,1000)
        seen.update(low(star))
    for i,j in combinations(q,2):
        u=(1-i-j)/2
        star=[i,j,u-Q(1,1000),u+Q(1,1000)]
        assert max(i+k for k in star[1:])<Q(498,1000)
        seen.update(low(star))
    return seen


def finite(k):
    a=[18000,19000,20000,21000,22000]
    da=[-7,-5,1,3,8]
    tri=[30000,33000,37000]
    dt=[-3,1,2]
    groups=[]
    for j in range(1,k+2):
        t=Q(1,100**j)
        q=[(v+t*r)/100000 for v,r in zip(a,da)]
        b=[(v+t*r)/100000 for v,r in zip(tri,dt)]
        groups.append(packet(q,b))
    h=Q(1,10**6*100**(k+1))
    gap=min(abs(x-y) for G,H in combinations(groups,2) for x in G for y in H)
    assert gap>=h
    return dict(k=k,packets=len(groups),lower_bound=str(h),observed_gap=str(gap))

def check():
    a=[18000,19000,20000,21000,22000]
    b=[17993,18995,20001,21003,22008]
    t=[30000,33000,37000]
    u=[29997,33001,37002]
    rationals=lambda x:[Q(a,100000) for a in x]
    x=packet(rationals(a),rationals(t))
    y=packet(rationals(b),rationals(u))
    distance=min(abs(v-w) for v in x for w in y)
    assert distance>0
    return dict(denominator=100000,quint_1=a,quint_2=b,tri_1=t,tri_2=u,
                finite=[finite(k) for k in (1,2,3,7)],count_1=len(x),count_2=len(y),min_distance=str(distance))

if __name__=='__main__':
    print(json.dumps(check(),indent=2))
