"""Redeploy a set of primes jointly while keeping all the original pairs covered."""
from collections import Counter
from math import gcd,isqrt
from window import X0 as X,H,FIRST,P,Z,D,full,rules,first_class,emit,ROWS,index
from floor import recipe


def repair():
    start=full(FIRST)
    high=[p for p in P if FIRST<p<=Z]
    plan={p:1 for p in high}
    idle=[]
    left=start
    for p in high:
        m=rules(p,FIRST).get(1,0)
        if p>Z//2 and not m:idle.append(p)
        left&=~m
    before=left
    assert start.bit_count()==193 and before.bit_count()==184
    picks=[]
    for p in idle:
        a=first_class(p,FIRST,left)
        paid=left&rules(p,FIRST)[a]
        assert paid
        picks.append([p,a,[ROWS[i] for i in index(paid)]])
        left^=paid
        plan[p]=a
        if not left:break
    assert not left
    plan.update((p,X%p) for p in P if D<p<=FIRST and H%p)
    r=recipe(plan,Z)
    return dict(idle=idle,old=start.bit_count()-before.bit_count(),picks=picks,
                sizes=dict(Counter(len(row) for p,a,row in picks)),certificate=r)


def stress(T):
    """Sufficient arithmetic test, without inspecting any actual rows.
    The expensive list of smooth numbers is replaced by a sieve.
    """
    z=D*(T+14)
    prime=bytearray([1])*(z+1)
    prime[:2]=bytes(2)
    for p in range(2,isqrt(z)+1):
        if prime[p]:prime[p*p::p]=bytes((z-p*p)//p+1)
    smooth=bytearray([1])*(z+1)
    smooth[0]=0
    for p in range(988,z+1):
        if prime[p]:smooth[p::p]=bytes(z//p)
    # e=1 is a boundary. A large p cannot hit it. e sharing a factor with N-14 is impossible.
    E=[e for e in range(2,D+1) if gcd(e,3*X+11-14)==1]
    pool=[p for p in range(z//2+1,z+1) if prime[p] and p%3==1]
    free=[p for p in pool if all(not smooth[abs(14*e+s*p)] for e in E
                                for s in (1,-1) if abs(14*e+s*p)<=z)]
    for p in free:
        for e in E:
            for a in (14*e+p,14*e-p):
                if abs(a)>z:continue
                assert not smooth[abs(a)]
                if abs(a)>z//2 and prime[abs(a)]:assert abs(a)%3!=1
    return dict(T=T,z=z,pool=len(pool),certified=len(free),first=free[:6])


if __name__=='__main__':
    r=repair()
    print('idle',len(r['idle']),'used',len(r['picks']),'last',r['picks'][-1][0],r['sizes'])
    r['stress']=[stress(t) for t in (32,320,3200,32000)]
    print(r['stress'])
    emit('reserve',r)
