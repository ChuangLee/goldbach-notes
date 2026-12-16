"""One quadratic field, an integer line, and a ramified value at zero.

Only for the small research data in this directory. The construction of the
candidate coefficients uses N alone. Certified relation checks do not trust a
factorization of N or knowledge of the two prime factors.
"""
from math import gcd
from solve import (primes, Column, choose_core, eliminate, unit_exponent,
                   solve_small, det3, chain)


def factors(x,base):
    x=abs(x)
    if not x:
        return None
    out=[]
    for p in base:
        if p*p>x:
            break
        while x%p==0:
            x//=p
            out.append(p)
    if x>1:
        if x>base[-1]:
            return None
        out.append(x)
    return out


def ell_of(n,rule="odd"):
    assert n>9 and n%2 and n%3
    t=(n+9)//2
    if rule=="least":
        return t
    if rule=="odd_coprime":
        return t if t%2 else t+3*n
    assert rule in ("odd","include_three")
    return t if t%2 else t+n


def build(n,A,B,allow_powers=False,rule="odd"):
    m=3
    ell=ell_of(n,rule)
    assert max(A,B)<ell and gcd(n,6)==1
    assert (9-2*ell)%n==0
    base=primes(B)
    assert all(n%p for p in base)
    # Ordinary linear values have |g| <= 4A. Their factorizations are cached.
    gf=[factors(x,base) for x in range(4*A+1)]
    rows=[]
    forbidden=ell*(ell-4)
    if rule=="include_three" and ell%3==0:
        assert ell%9
        forbidden//=3
    for p in base:
        if forbidden%p==0:
            continue
        roots=[r for r in range(p) if (r*r-ell*r+ell)%p==0]
        for r in roots:
            rows.append((p,r))
    out=[]
    eligible=0
    prime_visits=0
    bad=0
    for b in range(1,A+1):
        residual=[abs(a*a-ell*b*(a-b)) for a in range(-A,A+1)]
        for p,r in rows:
            if b%p==0:
                continue
            # A primitive solution with p dividing b cannot be a root.
            for i in range((r*b+A)%p,2*A+1,p):
                x=residual[i]//p
                if allow_powers:
                    while x%p==0:
                        x//=p
                residual[i]=x
                prime_visits+=1
        for i,x in enumerate(residual):
            if x!=1:
                continue
            a=i-A
            if gcd(a,b)!=1 or a==0:
                continue
            eligible+=1
            g=abs(a-3*b)
            if not g or gcd(g,n)>1:
                bad+=1
                continue
            den=gf[g]
            if den is None:
                continue
            fs=factors(a*a-ell*b*(a-b),base)
            assert fs is not None and gcd(a*a-ell*b*(a-b),forbidden)==1
            if not allow_powers:
                assert len(fs)==len(set(fs))
            ordinary=[(1,p,(a*pow(b,-1,p))%p) for p in fs]
            ordinary.extend((0,p,0) for p in den if p!=3)
            out.append(Column(a,b,tuple(ordinary),max([1]+fs+den)))
    out.sort(key=lambda c:c.order)
    return out,dict(sieve_roots=len(rows),prime_visits=prime_visits,
                    first_smooth=eligible,bad_gcd=bad,columns=len(out))


def direct(n,vectors):
    from itertools import combinations
    rows=[v['coordinates'][1:] for v in vectors]
    for (x,y),(u,v) in combinations(rows,2):
        d=abs(x*v-y*u)
        if d:
            return dict(exponent=d,two=chain(n,2,d)[0],three=chain(n,3,d)[0])
    for x,y in rows:
        if x and not y:
            return dict(exponent=abs(x),two=chain(n,2,abs(x))[0])
        if y and not x:
            return dict(exponent=abs(y),three=chain(n,3,abs(y))[0])
    return {}


def solve_one(n,A,B,powers=False,certificate=False,rule="odd"):
    t=ell_of(n,rule)
    cols,scan=build(n,A,B,powers,rule)
    chosen,h,used=choose_core(cols,B,3)
    iterator,stats=eliminate(chosen)
    stats.update(core=len(chosen),prefix=used,rows=h,
                 max_prime=max([1]+[c.bound for c in chosen]))
    vectors=[]
    for num,rel in enumerate(iterator):
        if num>=20:
            break
        x,bits=unit_exponent(chosen,rel,t,t,1)
        h3=0
        for i,c in rel.items():
            g=abs(chosen[i].a-3*chosen[i].b)
            while g%3==0:
                h3+=c
                g//=3
        row=[sum(rel.values()),x,2*h3]
        assert pow(2,x,n)==pow(3,2*h3,n)
        if not any(row):
            continue
        if vectors:
            u=vectors[0]["coordinates"]
            if len(vectors)==1 and all(u[i]*row[j]==u[j]*row[i] for i in range(3) for j in range(i)):
                continue
            if len(vectors)==2 and det3(u,vectors[1]["coordinates"],row)==0:
                continue
        record=dict(coordinates=row,bits=bits,terms=len(rel))
        if certificate:
            record["relation"]=[[chosen[i].a,chosen[i].b,c] for i,c in rel.items()]
        vectors.append(record)
        if len(vectors)==3:
            break
    log=dict(N=n,ell=t,rule=rule,m=3,A=A,B=B,powers=powers,scan=scan,stats=stats,vectors=vectors,ordinary=direct(n,vectors))
    solved=solve_small([1,1,2],vectors)
    if not solved:
        return dict(**log,status="rank short")
    v,Q,D=solved
    assert pow(t,Q,n)==1
    fac,steps=chain(n,t,2*Q)
    first,_=chain(n,2,abs(D))
    second,_=chain(n,3,abs(D))
    return dict(**log,status="split" if fac else "order only",
                scaled_solution=v,determinant=D,Q=Q,exponent=2*Q,
                factor=fac,steps=steps,direct_two=first,direct_three=second)
