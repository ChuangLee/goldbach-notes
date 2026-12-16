import itertools
N=8394750;R=2897
pr=[p for p in range(2,R+1) if all(p%q for q in range(2,int(p**.5)+1))]
def fac(n):
    s=[]
    for p in pr:
        if n%p==0: s.append(p)
    return s
def isp(n):
    return n>1 and all(n%p for p in pr if p*p<=n)
cube=[(137+30*i)*(149+30*j)*(151+30*k) for i in(0,1) for j in(0,1) for k in(0,1)]
sg=[(-1)**(i+j+k) for i in(0,1) for j in(0,1) for k in(0,1)]
pos=[x for x,s in zip(cube,sg) if s>0]+[2827543,2800813,2831383,2798503,2800033]
neg=[x for x,s in zip(cube,sg) if s<0]+[2901523,3160603,2961703,2798713,2798923]
from collections import Counter
def stats(bag):
    c=Counter();G=0;C=0
    for x in bag:
        y=N-x
        assert N/3<x<2*N/3 and x%30==13
        # all short divisors d<=R, labels
        lab=[d for d in range(2,R+1) if x%d==0]+[-d for d in range(2,R+1) if y%d==0]
        c[()]+=1
        for a in lab: c[(a,)]+=1
        for a,b in itertools.combinations(lab,2): c[(a,b)]+=1
        G+=isp(x) and isp(y)
        ax=len(fac(x));ay=len(fac(y));C+=ax*(ax-1)//2*ay
    return c,G,C
cp,Gp,Cp=stats(pos);cn,Gn,Cn=stats(neg)
print(len(pos),len(neg),cp==cn,Gp,Gn,Cp,Cn,3*(Gp-Gn)+2*(Cp-Cn))
