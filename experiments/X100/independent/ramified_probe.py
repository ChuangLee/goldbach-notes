"""Synthetic ramified quadratic instances, no external inputs or packages."""
import math


def primes(limit):
    sieve = bytearray([1]) * (limit + 1)
    sieve[:2] = b"\0\0"
    for p in range(2, 1 + math.isqrt(limit)):
        if sieve[p]:
            sieve[p*p::p] = b"\0" * ((limit-p*p)//p+1)
    return [p for p, ok in enumerate(sieve) if ok]


def fac(x, base):
    factors = []
    for p in base:
        if p*p > x:
            break
        if x % p == 0:
            x //= p
            factors.append(p)
            if x % p == 0:
                return []
    if x > 1:
        factors.append(x)
    return factors


def rows(ell, N, m, A, B, with_denominator=False):
    base = primes(B)
    def values(a,b):
        return a*a-ell*a*b+ell*b*b, a*a-3*a*b+b*b
    for b in range(1, (A if with_denominator else 1)+1):
        for a in range(1,A+1):
            if math.gcd(a,b)!=1 or math.gcd(a-b*m,N)!=1:
                continue
            c,d = values(a,b)
            if math.gcd(c,d)!=1 or math.gcd(c,ell*(ell-4))!=1 or d%5==0:
                continue
            first, second = fac(abs(c),base),fac(abs(d),base)
            if (not first and abs(c)>1) or (not second and abs(d)>1):
                continue
            if max(first+second+[1])>B:
                continue
            yield (a,b), [(i,p,(a*pow(b,-1,p))%p) for i,pr in enumerate((first,second)) for p in pr]


def peel(cols):
    while True:
        deg={}
        for mark, support in cols:
            for item in support:
                deg[item]=deg.get(item,0)+1
        new=[col for col in cols if all(deg[row]>1 for row in col[1])]
        if len(new)==len(cols):
            return cols
        cols=new


def nulls(cols):
    from fractions import Fraction
    pivot={}
    def update(left,right,mult):
        for k,v in right.items():
            left[k]=left.get(k,0)-v*mult
            if not left[k]:
                del left[k]
    for (a,b),roots in cols:
        u={i:Fraction(1) for i in [(-1,0,0)]+roots}
        v={(a,b):Fraction(1)}
        while u:
            row=max(u)
            if row not in pivot:
                mul=u[row]
                pivot[row]=({k:x/mul for k,x in u.items()},{k:x/mul for k,x in v.items()})
                break
            d,e=pivot[row]
            mult=u[row]
            update(u,d,mult)
            update(v,e,mult)
        else:
            den=math.lcm(*(x.denominator for x in v.values()))
            yield {k:int(den*x) for k,x in v.items()}



def ring(ell, side):
    trace, norm = ((ell,ell),(3,1))[side]
    def mul(x,y):
        a,b=x
        c,d=y
        return (a*c-norm*b*d, a*d+b*c+trace*b*d)
    def power(x,k):
        assert k>=0
        out=(1,0)
        while k:
            if k&1:
                out=mul(out,x)
            x=mul(x,x)
            k//=2
        return out
    def signed_equal(x,y):
        if x==y:
            return 1
        assert x==(-y[0],-y[1])
        return -1
    def check(relation,exp,extra=1):
        plus,minus=(extra,0),(1,0)
        for (a,b),n in relation.items():
            if n>0:
                plus=mul(plus,power((a,-b),n))
            else:
                minus=mul(minus,power((a,-b),-n))
        if exp>=0:
            minus=mul(minus,power((1,-1),exp))
        else:
            plus=mul(plus,power((1,-1),-exp))
        return signed_equal(plus,minus)
    return check


def probe():
    from fractions import Fraction
    from itertools import islice
    ell=223
    N=12209
    m=112
    A=150
    B=222
    assert B<ell and A<ell and math.gcd(ell*m,N)==1
    assert (m*m-ell*m+ell)%N==(m*m-3*m+1)%N==0
    assert all((t*t-3*t+1)%ell for t in range(ell))
    assert ell in primes(ell)
    pool=[x for x in rows(ell,N,m,A,B,True) if all(N%p for i,p,re in x[1])]
    columns=sorted(peel(pool),key=lambda x:(sum(x[0]),x[0],x[1]))
    supports=dict(columns)
    assert supports[1,1]==[]
    first,second=list(islice(nulls(columns),1,3))
    trivial={(0,1):-2,(1,1):2}
    unit_vectors=[(1,-2),(-221,31),(51,-33)]
    signs=[]
    for i,rel in enumerate((trivial,first,second)):
        assert sum(rel.values())==0
        count={}
        for mark,v in rel.items():
            for q in supports.get(mark,[]):
                count[q]=count.get(q,0)+v
        assert all(x==0 for x in count.values())
        signs.append([ring(ell,side)(rel,unit_vectors[i][side],ell if (i,side)==(0,0) else 1)
                      for side in range(2)])
    (u,v),(a,b),(c,d)=unit_vectors
    determinant=a*d-b*c
    x=Fraction(c*v-u*d,determinant)
    y=Fraction(b*u-a*v,determinant)
    assert u+a*x+c*y==v+b*x+d*y==0
    Q=math.lcm(x.denominator,y.denominator)
    E=2*Q
    assert pow(ell,E,N)==1
    odd=E
    while odd%2==0:
        odd//=2
    chain=[]
    while odd<=E:
        value=pow(ell,odd,N)
        chain.append([odd,value,math.gcd(value-1,N)])
        odd*=2
    assert 1<chain[0][2]<N
    def terms(rel):
        return [[a,b,n] for (a,b),n in sorted(rel.items())]
    return {"N":N,"m":m,"ell":ell,"A":A,"B":B,"degree":2,
            "ordinary_pool":len(pool),"after_peel":len(columns),
            "unit_coordinates":unit_vectors,"signs":signs,"determinant":determinant,
            "solution":[str(x),str(y)],"Q":Q,"E":E,"chain":chain,
            "relations":[terms(t) for t in (trivial,first,second)]}


if __name__=="__main__":
    import json
    print(json.dumps(probe(),indent=2))
