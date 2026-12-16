#!/usr/bin/env python3
"""Finite all-row checks for INTEGER (3), including its error decomposition.

Use L^2/(|I| N), without dividing by the singular series, for all columns.
The demonstration uses fixed widths for finite input, not the limiting C.
"""
import json
from array import array
from math import fsum, log, exp, gcd, isqrt


def sieve(N):
    mu = array('b', [1])*(N+1)
    omega = array('B', [0])*(N+1)
    for p in range(2,N+1):
        if omega[p]:
            continue
        for t in range(p,N+1,p):
            omega[t] += 1
            mu[t] *= -1
        for t in range(p*p,N+1,p*p):
            mu[t] = 0
        k = p*p
        while k <= N:
            for t in range(k,N+1,k):
                omega[t] += 1
            k *= p
    return mu,omega


def zero(n):
    return array('d',[0.])*(n+1)


def cutoff(t, kappa=.014):
    # Symmetric smooth step. The exponential factors are divided by their max.
    if t <= .5-kappa:
        return 1.
    if t >= .5+kappa:
        return 0.
    x = (t-.5)/kappa
    return 1./(1.+exp(min(700., 1/(1-x)-1/(1+x))))


def weights(N, h, delta, mu, omega):
    L, a, b = log(N), .5-h, .3
    D = int(N**a)
    assert .34+delta < a and delta < .1 and N/3 > D*D
    u = [0.] + [log(d)/L for d in range(1,D+1)]
    f = [mu[d]*(a-u[d]-max(b-u[d],0.))/(a-b) for d in range(D+1)]
    f[0] = 0.
    w = zero(D)
    phi = list(range(D+1))
    for p in range(2,D+1):
        if omega[p] != 1:
            continue
        for r in range(p,D+1,p):
            phi[r] -= phi[r]//p
        if b<u[p]<=a-h:
            q = (u[p]-b)/(a-b)
            for d in range(1,D//p+1):
                f[p*d] -= mu[d]*q*max(0.,1.-u[d]/(a-u[p]))
        if .32<u[p]<.34:
            for d in range(1,D//p+1):
                w[p*d] += mu[d]*(2*max(0.,delta/2-u[d])-max(0.,delta-u[d]))

    def avg(g):
        return fsum(g[d]/phi[d] for d in range(1,D+1) if gcd(d,N)==1)
    assert avg(w) != 0
    t = avg(f)/avg(w)
    z = [x-t*y for x,y in zip(f,w)]
    assert abs(avg(z)) < 1.e-11
    for p in range(2,int(N**(a-h))+1):
        if omega[p]==1:
            assert abs(z[p]+1.) < 1.e-12
    return z,t


def run(N, h, delta):
    lo,hi = (N+2)//3,3*N//5
    upper = N-lo
    mu,o = sieve(upper)
    coeff,t = weights(N,h,delta,mu,o)
    L = log(N)
    ln = zero(upper)
    j, jl, z = zero(upper),zero(upper),zero(upper)
    for n in range(lo,upper+1):
        ln[n] = log(n)
    for d in range(1,1+int(upper**.514)):
        f = coeff[d] if d<len(coeff) else 0.
        lam = 1 if o[d]%2==0 else -1
        ld = log(d)
        for n in range(((lo+d-1)//d)*d,upper+1,d):
            z[n] += f
            k = cutoff(ld/ln[n])
            j[n] += mu[d]*k
            jl[n] += lam*k
    p,y,b,s,sl = [zero(upper) for _ in range(5)]
    for n in range(lo,upper+1):
        if o[n] == 1:
            assert abs(z[n]-1.)<1.e-12
            p[n] = 1
        elif o[n] == 2:
            b[n] = z[n]
            assert abs(b[n])<1.000000001
        else:
            y[n] = z[n]
        if isqrt(n)**2 == n:
            sl[n] = .5
            if o[n] == 2:
                s[n] = .5
        if o[n]%2==0:
            assert abs(jl[n]-sl[n]) < 2.e-12
            if mu[n]:
                assert abs(j[n]) < 2.e-12
        if o[n] <= 2:
            assert abs(j[n]-p[n]-s[n]) < 2.e-12
            assert abs(jl[n]-p[n]-sl[n]) < 2.e-12

    a = (L*L)/(N*(3/5-1/3))
    result = dict(N=N, h=h, delta=delta, D=len(coeff)-1,
                  p_cut=int(N**(.5-2*h)), max_coeff=round(max(map(abs,coeff)),7),
                  multiplier=round(t,7), rows=hi-lo+1,tests=[])
    # Preserve the entire y marginal and its residue modulo 30 at every x.
    for wrong in [False,True]:
        def perm(x):
            if not wrong:
                return N-x
            first = lo+(x-lo)%30
            last = hi-(hi-x)%30
            return N-(first if x==last else x+30)

        pairs = [perm(x) for x in range(lo,hi+1)]
        assert sorted(pairs) == list(range(N-hi,N-lo+1))
        assert all((x+y0-N)%30==0 for x,y0 in enumerate(pairs,lo))
        def pair(f,g):
            return a*fsum(f[i]*g[r] for i,r in enumerate(pairs,lo))

        g, pz = pair(p,p),pair(p,z)+pair(z,p)
        stats = dict(address='same_mod_30_shift' if wrong else 'actual',
                     ordered_pp=round(g/a), pp=round(g,8),prime_calibration=round(pz,8))
        for name,J,S in [('mu',j,s),('lambda',jl,sl)]:
            T = zero(upper)
            for n in range(lo,upper+1):
                if o[n]>=3 and (name=='mu' or o[n]%2==1):
                    T[n] = -J[n]
            core = [-pair(T,T),-pair(T,y),-pair(y,T)]
            band = -pair(T,b)-pair(b,T)
            bilinear = pair(J,J)-pair(J,z)-pair(z,J)
            square = (pair(S,z)+pair(z,S)+pair(S,S)-pair(S,J)-pair(J,S))
            err = g-sum(core)-band-bilinear-square-pz
            assert abs(err) < 1.e-9
            stats[name] = dict(core=[round(r,8) for r in core],sum=round(sum(core),8),
                               balance=round(band,8), CRT=round(bilinear,8),
                               squares=round(square,8),exact_decomposition=True)
        result['tests'].append(stats)
    return result


if __name__=='__main__':
    print(json.dumps([run(n,h,d) for n,h,d in (
        (2**18,.05,.095),(400004,.05,.095),(2**20,.045,.093)
    )],indent=2,sort_keys=True))
