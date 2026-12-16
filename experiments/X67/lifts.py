"""Integer enumeration of the two lifts in (11) and the dyadic sieve moments."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, comb, prod, isqrt
import json


@lru_cache(None)
def divisors(n):
    return tuple(i for i in range(1,n+1) if n%i == 0)


def prime(n):
    return n>1 and all(n%i for i in range(2,isqrt(n)+1))


@lru_cache(None)
def units(n):
    return tuple(i for i in range(n) if gcd(i,n)==1)


def lifts(q,j,k,v):
    n = j*q*k
    for t in units(k):
        for x in range(q):
            for h in range(j):
                a = (-t*q - x*v*k + h*k*q) % n
                b = (-a+x*j*k)%n
                assert (-j*a-x*v*j*k-t*j*q)%n==0 and (a+b-x*j*k)%n==0
                yield a,b


def test_lifts():
    c = Counter()
    examples = {}
    for q in list(range(2,14))+[15,16,18,21,25,32]:
        for j in [1,2,4,5,6,9,10]:
            for k in list(range(1,10))+[12,15,25]:
                for v in range(q):
                    c["systems"]+=1
                    z = list(lifts(q,j,k,v))
                    c["triples"]+=len(z)
                    assert len(z)==len(units(k))*q*j and len(set(z))==len(z)
                    m=[max(Counter(x).values()) for x in zip(*z)]
                    g=gcd(q,k)
                    for i,d in enumerate((v,v+j)):
                        kernel=gcd(d,q)
                        denom=k//gcd(k,q//kernel)
                        exp=kernel*len(units(k))//len(units(denom))
                        assert set(Counter(pair[i] for pair in z).values())=={exp}
                        c["exact_multiplicities"]+=1
                        if k in (5,25) and q==5 and v==j==1:
                            examples["reduced_k"+str(k)]=[q,j,k,v,g,*m]
                        if gcd(d,q)==1:
                            assert m[i]<=g
                            c["unit_bounds"]+=1
                    if gcd(v*(v+j),q)==1:
                        c["paired"]+=1
                        if max(m)>1:
                            c["overlap"]+=1
                            if max(m)==g and g>=5:
                                examples.setdefault("gcd_sharp",[q,j,k,v,g,*m])
                    else:
                        for i,lab in enumerate(("v","v_plus_j")):
                            if m[i]==q and m[1-i]==1 and g==1 and q>=5:
                                examples.setdefault("missing_"+lab,[q,j,k,v,g,*m])
    assert len(examples)==5
    return dict(c),examples


def ram(p,a):
    return F(1) if a%p==0 else F(-1,p-1)


def product_test():
    c=Counter()
    # Frequency variables factor by CRT. The two readers share t and the shift x.
    for p in (3,5,7,11,13,17,19):
        for j in range(p):
            for v in range(p):
                if v*(v+j)%p==0:
                    continue
                parts = [F(0),F(0)]
                for u,w in product(range(p),repeat=2):
                    h=-j*u-v*w
                    parts[int(h%p!=0)]+=ram(p,u)*ram(p,w-u)*ram(p,h)/p
                assert parts == [F(1,p-1), F(1,(p-1)**2)]
                sg=F(p,p-1) if j%p==0 else 1-F(1,(p-1)**2)
                assert sum(parts)==sg/(p-(1 if j%p==0 else 2))
                c["local_sum"]+=1
                c["spectral_triples"]+=p*p
    return dict(c)


def bucket(k,params):
    dist=[F(1)]
    for p in params:
        out=[F(0)]*(len(dist)+1)
        for i,t in enumerate(dist):
            out[i]+=t*(1-p)
            out[i+1]+=t*p
        dist=out
    assert sum(dist)==1
    w=[sum((-1)**h*comb(y,h) for h in range(0,min(k,y)+1))
       for y in range(len(dist))]
    assert w[0]==1 and all(i>=0 for i in w)
    avg=sum(t*r for t,r in zip(dist,w))
    sq=sum(t*r*r for t,r in zip(dist,w))
    crit=sum(t*4**i for i,t in enumerate(dist) if i>k)
    assert dist[0]<=avg<=sq<=dist[0]+crit
    return (dist[0],avg,sq,crit)


def test_moments():
    out=[]
    for z in (43,149,353,991):
        for j in (1,5,11*13,5*17*19):
            bins={}
            for p in range(5,z+1):
                if prime(p):
                    i=0
                    while p**(2**(i+1))<=z:
                        i+=1
                    bins.setdefault(i,[]).append(F(1,p-(1 if j%p==0 else 2)))
            data=[bucket(4*(i+1),a) for i,a in bins.items()]
            y,avg,sq=[prod(d[h] for d in data) for h in range(3)]
            out.append([z,j,round(float(avg/y),10),round(float(sq/y),10)])
    assert sum((-1)**a*comb(2,a) for a in range(2))==-1
    return out


if __name__=="__main__":
    c,e=test_lifts()
    print(json.dumps({"lifts":c,"examples_q_j_k_v_g_m1_m2":e,"projected":product_test(),
        "moments_z_j_first_over_empty_second_over_empty":test_moments(),
        "odd_depth_counterexample":{"hits":2,"depth":1,"weight":-1}},sort_keys=True,indent=2))
