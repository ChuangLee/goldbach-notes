"""X100 A. Verify finite identities, including the mode wires, independently."""
import itertools
import json
import math
import random
from collections import defaultdict, Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import prod

from check_smooth import interpolate


def val(t):
    return (abs(t)&-abs(t)).bit_length()-1


def reduce_mod(x,p):
    m=1<<p
    assert x.denominator%2==1
    return (x.numerator*pow(x.denominator,-1,m))%m


def scale(L):
    return prod(-t for t in range(-L,L) if t)


def kernel(L,T,x,y):
    return Q(prod(T-t for t in range(-L,L) if t!=y-x),scale(L))


def exact(L,T,slots,X,Y):
    a=Q(1)
    for x in slots:
        w=sum((kernel(L,T,x,y)*X[y] for y in slots),Q(0))
        a*=w if Y[x] else 1-w
    return a


def tile_group(x,i):
    return (x>>i)&1


def packet(L,t,z,p,slots,X,Y):
    """One packet, two groups. Compute each target product with only its own bits."""
    T=t+2*L*z
    assert z and T>=L
    i=val(t)
    h=2<<i
    m=1<<p
    c=Q(prod(T-a for a in range(-L,L)),scale(L))
    out=[]
    for g in (0,1):
        # Row bit g, column bit 1-g belong to the same group.
        local=[y for y in slots if tile_group(y,i)!=g]
        # List nonzero source values of modes in the opposite group, independently.
        src={}
        for y0 in range(h):
            if tile_group(y0,i)!=g:
                continue
            for b in range(p-1):
                src[(y0,b)] = sum(X[y]*(y//h)**b for y in slots if y%h==y0)%m
        poly={():1}
        for x in slots:
            if tile_group(x,i)!=g:
                continue
            sign=2*Y[x]-1
            base=(1-Y[x]+sign*sum(reduce_mod(kernel(L,T,x,y),p)*X[y] for y in local))%m
            terms=[((),base)]
            for y0,b in src:
                d=T-y0+x
                w=sign*reduce_mod(c/d*Q(h,d)**b,p)%m
                assert w%(1<<(b+1))==0
                if w:
                    terms.append((((y0,b),),w))
            nxt=defaultdict(int)
            for aa,v in poly.items():
                for bb,w in terms:
                    if v*w%m:
                        key=tuple(sorted(aa+bb))
                        nxt[key]=(nxt[key]+v*w)%m
            poly={k:v for k,v in nxt.items() if v}
        # Contraction across the shared code. Group equal exponents first.
        budgets=defaultdict(int)
        for key,coeff in poly.items():
            cost=sum(b+1 for _,b in key)
            assert cost<p
            budgets[cost]=(budgets[cost]+coeff*prod(src[k] for k in key))%m
        out.append(budgets)
    total=defaultdict(int)
    for a,b in itertools.product(*out):
        if a+b<p:
            total[a+b]=(total[a+b]+out[0][a]*out[1][b])%m
    assert sum(total.values())%m==reduce_mod(exact(L,T,slots,X,Y),p)
    return dict(total)


def mode_test(rng):
    count=0
    collisions=0
    maxima=0
    for L in (2,4,8):
        for _ in range(30):
            t=rng.choice([v for v in range(-L+1,L) if v])
            z=rng.randrange(1,4)
            p=rng.randrange(5,12)
            m=1<<p
            full=1
            by_budget={0:1}
            for pack in range(3):
                size=rng.randint(1,min(4,L))
                slots=sorted(rng.sample(range(L),size))
                X=[rng.randrange(2) for j in range(L)]
                Y=[rng.randrange(2) for j in range(L)]
                full=full*reduce_mod(exact(L,t+2*L*z,slots,X,Y),p)%m
                subtotal=packet(L,t,z,p,slots,X,Y)
                count+=1
                nxt=defaultdict(int)
                for u,v in itertools.product(by_budget,subtotal):
                    if u+v<p:
                        nxt[u+v]=(nxt[u+v]+by_budget[u]*subtotal[v])%m
                by_budget=dict(nxt)
                maxima=max(maxima,len(subtotal))
            assert sum(by_budget.values())%m==full
            if sum((p-b)*v for b,v in by_budget.items())%m!=full:
                collisions+=1
    assert collisions
    return dict(packets=count,three_packet_sums=count//3,max_weights=maxima,
                first_order_budget_overcounts=collisions)


def encode_test():
    # Suffix-DP for the actual number of color-typed partitions.
    tested=0
    padding=0
    for h in (1,2,4):
        weights=tuple(x for x in range(1,10) for _ in range(h))
        @lru_cache(maxsize=None)
        def count(i,b):
            if i==len(weights):
                return int(b==0)
            return count(i+1,b)+(count(i,b-weights[i]) if b>=weights[i] else 0)
        def decode(c,b):
            if c>=count(0,b):
                return None
            seq=[]
            for i,w in enumerate(weights):
                n=0
                while c>=count(i+1,b):
                    c-=count(i+1,b)
                    b-=w
                    n+=1
                    assert b>=0
                seq.append(n)
            assert b==c==0
            return tuple(seq)
        for b in range(10):
            n=count(0,b)
            bits=(n-1).bit_length()
            seen=set()
            for c in range(1<<bits):
                seq=decode(c,b)
                if seq is None:
                    padding+=1
                else:
                    assert sum(x*y for x,y in zip(seq,weights))==b
                    assert seq not in seen
                    seen.add(seq)
            assert len(seen)==n
            tested+=n
    return dict(unique_codes=tested,padding_rejected=padding)


def mul_pair(a,b):
    # U^2=-1-U
    return a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1]


def mul_poly(a,b,p):
    out=defaultdict(lambda:(0,0))
    for i,x in a.items():
        for j,y in b.items():
            z=mul_pair(x,y)
            w=out[i+j]
            out[i+j]=tuple((zi+wi)%(1<<p) for zi,wi in zip(z,w))
    return {j:w for j,w in out.items() if w!=(0,0)}


def reset_test(rng):
    runs=0
    low_fail=0
    for v,prec,wbits in [(3,64,21),(4,109,130),(6,73,60)]:
        m=v-1
        # A chain with m Boolean edges and v possibly high precision vertices.
        tab=[[(rng.getrandbits(prec),rng.getrandbits(prec),rng.getrandbits(wbits))
              for j in range(4)] for i in range(v)]
        P=m+v*((2*prec*(wbits+1)).bit_length()+4)+3
        width=v*prec+1
        def bits(a,b):
            return {j:((a>>j)&1,(b>>j)&1) for j in range(max(a,b).bit_length())
                    if (a|b)&(1<<j)}
        def run(P):
            exact=[0,0]
            co=defaultdict(lambda:[0,0])
            for idx in range(1<<m):
                x=(1,0)
                p={0:(1,0)}
                for j in reversed(range(v)):
                    a,b,w=tab[j][((idx<<1)>>j)&3]
                    if j==0:
                        br={i*width:(1,0) for i in range(wbits) if w&(1<<i)}
                        x=mul_pair(x,(w,0))
                    else:
                        br=bits(a,b)
                        x=mul_pair(x,(a,b))
                    p=mul_poly(p,br,P)
                for i in (0,1):
                    exact[i]+=x[i]
                for key,pr in p.items():
                    for j,t in enumerate(pr):
                        co[key][j]=(co[key][j]+t)%(1<<P)
            actual=[0,0]
            for key,pair in co.items():
                b,t=divmod(key,width)
                for j,c in enumerate(pair):
                    c=((c+(1<<(P-1)))%(1<<P))-(1<<(P-1))
                    actual[j]+=c<<(t+b)
            return actual==exact
        assert run(P)
        low_fail+=int(not run(3))
        runs+=1
    assert low_fail
    return dict(precision_frames=runs,truncated_failures=low_fail)


def hermite_test():
    def recover(F,L,u,M):
        h=(3*M+u-1)//u
        nodes={t:h*(u-val(t)) for t in range(-L,L) if t and val(t)<u}
        ans=Q(0)
        for t,q in nodes.items():
            e0=Q(1)
            series=[Q(1)]+[Q(0)]*(q-1)
            for a,n in nodes.items():
                if a==t:
                    continue
                e0*=Q(-a,t-a)**n
                for _ in range(n):
                    for j in range(q-1,0,-1):
                        series[j]+=series[j-1]*Q(2*L,t-a)
            U=interpolate([F(t+2*L*b) for b in range(M*(2*L-1)+1)])
            U+=[Q(0)]*q
            jets=[]
            for j in range(q):
                jets.append(U[j]-sum(jets[i]*series[j-i] for i in range(j)))
            ans+=e0*sum(c*Q(-t,2*L)**i for i,c in enumerate(jets))
        return ans
    outcomes=[]
    for L,u,slots in [(2,1,[0,1]),(4,2,[0,1,3]),(4,2,[1,2])]:
        M=len(slots)
        def F(T):
            total=Q(0)
            for b in range(8):
                X=[(b>>((i+1)%3))&1 for i in range(L)]
                Y=[(b>>(i%3))&1 for i in range(L)]
                total+=(b*b+17)*exact(L,T,slots,X,Y)
            return total
        n=recover(F,L,u,M)
        assert n==F(0) and n.denominator==1
        outcomes.append([L,u,M,int(n)])
    return outcomes


def check():
    rng=random.Random(100)
    return dict(modes=mode_test(rng),packet_codes=encode_test(),
                precision=reset_test(rng),hermite=hermite_test())


if __name__=='__main__':
    print(json.dumps(check(),sort_keys=True,indent=2))
