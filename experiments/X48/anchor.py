"""Integer replacements preserving every specified, possibly overlapping period."""
from collections import Counter
from itertools import product,combinations
from math import prod,gcd,lcm,isqrt
from hashlib import sha256
from random import Random
import json
import sys


def factorization(h):
    f=[]
    p=2
    while p*p<=h:
        q=1
        while not h%p: q*=p;h//=p
        if q>1: f.append((p,q))
        p+=1
    if h>1: f.append((h,h))
    return f


class Reports:
    def __init__(self,periods):
        self.periods=tuple(periods)
        self.h=h=lcm(*periods)
        self.fac=factorization(h)
        # Inclusion-exclusion on the union of divisor ideals. This algorithm
        # does not enumerate subsets of the input list.
        c=Counter()
        for q in periods:
            row=Counter({q:1})
            for d,v in c.items(): row[gcd(d,q)]-=v
            c.update(row)
            c=Counter({d:v for d,v in c.items() if v})
        self.terms=dict(sorted(c.items()))
        self.parts={d:[(gcd(d,power),h//power*pow(h//power,-1,power))
                       for p,power in self.fac] for d in c}
        for q in periods:
            by_gcd=Counter()
            for d,v in c.items(): by_gcd[gcd(d,q)]+=v
            assert +by_gcd==Counter({q:1}) and not -by_gcd

    def mix(self,d,x,y):
        return (y+sum((x%a-y%a)*c for a,c in self.parts[d]))%self.h

    def move(self,x,y):
        v=Counter()
        for d,k in self.terms.items(): v[self.mix(d,x,y)]+=k
        v[x]-=1
        return {j:e for j,e in v.items() if e}

    def verify(self,v):
        assert sum(v.values())==0
        for q in self.periods:
            t=Counter()
            for x,n in v.items(): t[x%q]+=n
            assert all(v==0 for v in t.values())


class Sample:
    def __init__(self,N,k):
        self.n=N;self.k=k
        p=bytearray(b'\1')*N
        p[0:2]=b'\0\0'
        r=p[:]
        for q in range(2,isqrt(N)+1):
            if p[q]:
                p[q*q::q]=bytes(len(p[q*q::q]))
                if q**k<=N:r[::q]=bytes(len(r[::q]))
        self.p=p
        self.bands=[[],[],[]]
        self.real=0
        for x in range(isqrt(N)+1,N//2):
            if r[x] and r[N-x]:
                self.bands[int(4*x>=N)+int(32*x>=9*N)].append(x)
                self.real+=p[x]*p[N-x]

    def compare(self,periods,attempts=256,shuffle=0):
        R=Reports(periods)
        h,N,p=R.h,self.n,self.p
        allowed=[i for i in range(h) if gcd(i*(N-i),h)==1]
        fine=0
        out=p[:]
        changes=[]
        needed=Counter()
        trial=0
        rng=Random(100*max(periods)+N+shuffle)
        pools=[]
        for b,band in enumerate(self.bands):
            H=[0]*h;C=[0]*h
            for x in band:
                H[x%h]+=p[N-x]
                C[x%h]+=1-p[x]
            fine+=sum(max(0,y-z) for y,z in zip(H,C))
            for q in periods:
                f=[0]*q
                for j in range(h): f[j%q]+=H[j]-C[j]
                needed[q]+=sum(max(0,t) for t in f)
            pools.append((H,C))
        result=dict(N=N,k=self.k,periods=list(periods),h=h,true=self.real,
                    full_min=fine,separate_min=[needed[q] for q in periods])
        if fine==0 or any(needed.values()):
            result.update(status='already_zero' if fine==0 else 'forced')
            return result
        for b,band in enumerate(self.bands):
            H,C=pools[b]
            V=H[:]
            # Try anchors in a fixed order, do not assume all empty
            # cells must act as donors. An unsuccessful search is undecided.
            order=list(range(h))
            if shuffle:
                rng.shuffle(order)
                order.sort(key=lambda i:C[i]-H[i])
            for x in order:
                while V[x]>C[x]:
                    for _ in range(attempts):
                        trial+=1
                        y=rng.choice(allowed)
                        v=R.move(x,y)
                        if v.get(x)!=-1 or any(j!=x and not 0<=V[j]+e<=C[j]
                                                for j,e in v.items()): continue
                        R.verify(v)
                        for j,e in v.items(): V[j]+=e
                        changes.append([b,x,y])
                        break
                    else:
                        result.update(status='undecided',first=[b,x,V[x]-C[x]],trials=trial)
                        return result
            assert sum(V)==sum(H) and all(0<=v<=w for v,w in zip(V,C))
            # Keep every already safe right bit that fits, then complete
            # greedily on the original reflected integers.
            for pref in [1,0]:
                for j in band:
                    if p[N-j]!=pref:continue
                    mark=not p[j] and V[j%h]>0
                    out[N-j]=mark
                    V[j%h]-=mark
            assert not any(V)
        observed=Counter()
        changed=0
        for b,band in enumerate(self.bands):
            for x in band:
                t=out[N-x]-p[N-x]
                if t:
                    changed+=1
                    for q in periods:observed[b,q,x%q]+=t
        assert not +observed and not -observed
        assert changed==sum(a!=b for a,b in zip(out,p))
        assert sum(out[x]*out[N-x] for x in range(isqrt(N)+1,N//2))==0
        # A negative entry away from x can fix a second overload at once.
        assert 0<len(changes)<=fine
        result.update(status='zero',after=0,changed=changed,trials=trial,
                      moves=changes,labels_sha256=sha256(out).hexdigest())
        return result


def algebra():
    ret=[]
    for periods in [(6,10,15),(4,6,9),(4,6,10,15),(12,18,24,36),
                    (4,9,10,12,15),(6,10,14),(6,10,15,21,35)]:
        r=Reports(periods)
        n=0
        active=0
        for x,y in product(range(r.h),repeat=2):
            v=r.move(x,y)
            r.verify(v)
            active+=bool(v)
            n+=1
        ret.append(dict(periods=list(periods),terms=r.terms,pairs=n,active=active))
    return ret


def search():
    cands=[3,4,5,7,8,9,11,13,16,17,19,23,25,27,29]
    for k in [8,6]:
        src=Sample(1048578,k)
        for a,b,c in sorted(combinations(cands,3),key=prod):
            if lcm(a,b,c)!=a*b*c:continue
            if min(sum(gcd(i*(src.n-i),t)==1 for i in range(t)) for t in (a,b,c))<3:continue
            rec=src.compare([a*b,b*c,c*a])
            print(json.dumps(rec),flush=True)
            if rec['status']=='undecided':break


if __name__=='__main__':
    if '--search' in sys.argv:search()
    else:print(json.dumps(algebra(),indent=2))
