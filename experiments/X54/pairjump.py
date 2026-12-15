"""Single true first-prime subtable. A four-bit inverse forces two squareful changes."""
from math import isqrt
from collections import defaultdict
import json


def sieve(n):
    p=bytearray([1])*(n+1)
    p[0:2]=bytes(2)
    for i in range(2,isqrt(n)+1):
        if p[i]:
            p[i*i::i]=bytes((n-i*i)//i+1)
    return p


def solve(X,N,U,z,maxbits=8):
    p=sieve(X)
    lo,hi=max(N-X,X//2+1),min(N-X//2-1,X)
    primes=[i for i in range(z+1,(X-1)//(2*U)+1) if p[i]]
    triples=[]
    squares=[]
    # Each row below has exactly two or three visible primes, each with b_d = 1.
    for i,a in enumerate(primes):
        if a*a>U:
            for b in primes:
                t=a*a*b
                if t>hi: break
                if b!=a and t>=lo and a*b>U and p[N-t]:
                    squares.append((t,(a,b)))
    for i,a in enumerate(primes):
        if a**3>hi:break
        for j in range(i+1,len(primes)):
            b=primes[j]
            if a*b*b>hi:break
            if a*b<=U:continue
            for c in primes[j+1:]:
                t=a*b*c
                if t>hi: break
                if t>=lo and p[N-t]:
                    triples.append((t,(a,b,c)))
    bysum=defaultdict(list)
    for i,(t,a) in enumerate(squares):
        for y,b in squares[:i]:
            if len(set(a+b))==4 and (t-y)%8==4:
                bysum[t+y].append(((t,a),(y,b)))
    if not bysum:return
    # Unit rows q_1+q_2-q_3 = target. A fixed d admits no other visible divisor.
    cache={}
    def fill(t,divs,M):
        ans=[]
        for d in divs:
            T=t//d
            if d not in cache:
                cache[d]=[q for q in range(max(U+1,(lo+d-1)//d),hi//d+1) if p[q] and p[N-q*d]]
            pool=cache[d]; allowed=set(pool)
            found=None
            for i,q in enumerate(pool):
                for r in pool[:i]:
                    s=q+r-T
                    if s in allowed and (pow(q,-1,M)+pow(r,-1,M)-pow(s,-1,M)-pow(T,-1,M))%M==0:
                        found=([s*d],[q*d,r*d])
                        break
                if found:break
            if not found:return
            ans.append(found)
        return [t]+[l[0] for l,r in ans],[x for l,r in ans for x in r]
    G=[t for t in range(lo,hi+1) if p[t] and p[N-t]]
    gold=set(G)
    for bit in reversed(range(4,maxbits+1)):
        M=1<<bit
        for t,a in triples:
            if 2*t not in bysum:continue
            for (u,b),(v,c) in bysum[2*t]:
                for x in G:
                    y=2*t-x
                    if x>=t:break
                    if y not in gold or (x-y)%8!=4:continue
                    if (pow(x,-1,M)+pow(y,-1,M)-pow(u,-1,M)-pow(v,-1,M))%M:continue
                    r1=fill(u,b,M)
                    r2=fill(v,c,M)
                    if not r1 or not r2:break
                    r0=fill(t,a,8)
                    if not r0:break
                    return dict(X=X,N=N,U=U,z=z,whole=len(G),first_primes=sum(p[N-a] for a in range(lo,hi+1)),
                                keep_true=[x,y],triples=len(triples),squares=len(squares),
                                low=dict(bits=3,plus=[x,y]+r0[0],minus=r0[1]),
                                high=dict(bits=bit,plus=[x,y]+r1[0]+r2[0],minus=r1[1]+r2[1]))


def run():
    return [solve(*z) for z in ((1600,2566,42,3),(400000,641012,650,5),(1000000,1648552,1050,5),
                                (1200000,1931126,1100,5),(555556,857246,770,5),(750000,1210500,908,5),
                                (3000000,4704000,1810,5),(2048000,3200000,1470,5),(3300000,5394440,1870,5))]


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
