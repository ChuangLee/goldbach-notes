"""A small address audit for DILATE, with one four-factor coordinate and toy z."""
import json
from pathlib import Path
from math import gcd, log, prod, fsum


def trial(n,P,z):
    smallest=list(range(n))
    for p in range(2,int(n**.5)+1):
        if smallest[p]==p:
            for i in range(p*p,n,p):
                if smallest[i]==i:smallest[i]=p
    primes=[p for p in range(P+1,4*P//3+1) if smallest[p]==p and n%p]
    assert primes and min(primes)>z
    units=[u for u in range(1,n) if gcd(n,u)==1]
    rho=len(units)/n
    small=[p for p in range(2,z+1) if smallest[p]==p and n%p]
    W=prod(p/(p-1) for p in small)
    def signal(y):
        if not n<=3*y<=2*n:return 0.
        r=y
        pp=[]
        while r>1:
            pp.append(smallest[r])
            r//=pp[-1]
        # j=64 is identically one on this range. Remove the common factor 2^(-64-2).
        assert all(64*log(p)/log(y)>2 for p in pp)
        g=prod(log(p)/log(y) for p in pp) if len(pp)==len(set(pp))==4 else 0.
        return rho*log(y)*g - W/144*int(not set(pp).intersection(small))
    f=[0.]*n
    for u in units:f[u]=signal(u)
    mu=fsum(f)/len(units)
    witnesses=[u for u in units if 36*n<=100*P*u<=45*n and smallest[u]==u]
    assert witnesses
    before=[];after=[];cut=target=0
    for u in units:
        a=b=0.
        for p in primes:
            y=(u*p)%n
            assert (y%p==0)==(u*p<n)
            v=log(p)*(f[y]-mu)
            a+=v
            if y%p:b+=v
            else:cut+=1
            if n<=3*(n-u)*p<=2*n:
                target+=1
                assert y==n-(n-u)*p and y%p
        if u in witnesses:
            assert b==0 and abs(a-(-W/144-mu)*sum(map(log,primes)))<1e-12
        before.append(a)
        after.append(b)
    chord=abs((-W/144-mu)*sum(map(log,primes)))
    thr=chord*.9
    def stats(arr):
        return dict(above=sum(abs(v)>=thr for v in arr),
                    fourth=round(fsum(v**4 for v in arr),8))
    return dict(N=n,P=P,toy_z=z,primes=primes,units=len(units),tested=len(units)*len(primes),
                removed=cut,target=target,lost=0,small_prime_multipliers=witnesses,
                sample=round(chord,9),threshold=round(thr,9),before=stats(before),after=stats(after))


if __name__=='__main__':
    report=[trial(65536,32,7),trial(6*24576,48,11),trial(262144,64,11)]
    Path(__file__).with_suffix('.json').write_text(json.dumps(report,indent=2)+'\n')
    for v in report:
        print(v['N'],v['removed'],v['target'],len(v['small_prime_multipliers']),v['before'],v['after'])
