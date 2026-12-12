"""Exact ordered-pair counts versus the character formula (w <= 11). Wrapper required.
Memory estimate: direct convolution and scratch arrays below 1 MiB, plus NumPy.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
import math
import numpy as np
from summarize import KS, moments


def table(ps, c=0):
    P = math.prod(ps)
    idx = np.arange(P+1)
    indicator = (np.gcd(idx-c, P) == 1).astype(np.int64)
    indicator[0] = 0
    pairs = np.convolve(indicator, indicator)[:P+1]   # integer convolution, no FFT
    N = np.arange(2,P+1,2)
    P_density = np.prod([p-2+((N-2*c)%p==0) for p in ps],axis=0)
    return N, P*pairs[N]-N*P_density, P_density/P


def root_table(p):
    for g in range(2,p):
        seq = [pow(g,e,p) for e in range(p-1)]
        if len(set(seq)) == p-1:
            break
    vals = np.zeros((p-1,p),dtype=complex)
    for e in range(p-1):
        vals[e,seq] = np.exp(2j*np.pi*((np.arange(p-1)*e)%(p-1))/(p-1))
    return vals


def shifted_formula(ps, c):
    P = math.prod(ps)
    N, exact, _ = table(ps,c)
    twice = -2*P*(math.gcd(c,P)==1)*(np.gcd(N-c,P)==1).astype(np.int64)
    ds = [(1,1)]
    for p in ps:
        ds += [(d*p,-m) for d,m in ds]
    for d,mu in ds:
        for e,nu in ds:
            t=math.gcd(d,e); u,v=d//t,e//t; length=d*v
            take=(N-2*c)%t==0
            n=N[take]
            solution=c+d*((((n-2*c)//t)*pow(u,-1,v))%v)
            def scaled_B(a):
                y=a%length
                return (P//length)*(2*y-length)*(y!=0)
            twice[take]+=mu*nu*(scaled_B(-solution)-scaled_B(n-solution))
    assert np.array_equal(twice,2*exact)


@lru_cache(maxsize=None)
def unit_dedekind(d,z):
    value=sum((2*x-d)*(2*(z*x%d)-d) for x in range(1,d) if math.gcd(x,d)==1)
    return Fraction(value,4*d*d)


def divisor_moment(ps,k,right=False):
    total=Fraction(0)
    for selected in product((False,True),repeat=len(ps)-1):
        inside={p for p,take in zip(ps[1:],selected) if take}
        d=math.prod(inside)
        if d==1 or math.gcd(d,k)>1:
            continue
        weight=Fraction(4)
        phases={(1 if right else k)%d:1}
        for p in ps:
            beta=Fraction(1,p*(p-1))
            if p in inside:
                weight*=beta*(p-1)
                continue
            if p!=2:
                if k%p==0:
                    weight*=1 if right else Fraction(p-1,p)
                else:
                    weight*=Fraction(p*p-3*p+3,p*(p-1))-beta
            inv=pow(p,-1,d)
            updated={}
            for h,v in phases.items():
                for j,mult in ((h,2),(h*p%d,-1),(h*inv%d,-1)):
                    updated[j]=updated.get(j,0)+mult*v
            phases=updated
        total+=weight*sum(v*unit_dedekind(d,h) for h,v in phases.items())
    return total


def verify(ps):
    P, odd = math.prod(ps), ps[1:]
    N, exact_scaled, density = table(ps)
    exact, delta = exact_scaled/P, math.prod(1-1/p for p in ps)
    unit = {p:root_table(p) for p in odd}
    rebuilt = np.zeros_like(N, dtype=complex)
    totals = np.zeros((2,1+2*len(KS)))
    for exps in product(*(range(p-1) for p in odd)):
        if sum(exps)%2 == 0:
            continue
        active = [(p,e) for p,e in zip(odd,exps) if e]
        f = math.prod(p for p,_ in active)
        def chi(idx):
            return np.prod([unit[p][e,idx%p] for p,e in active],axis=0)
        r = np.arange(1,f)
        S = np.sum((r/f-.5)*chi(r).conj())
        # Independently check the cotangent norm used in the w=100 evaluator.
        r = np.arange(1,P//2)
        r = r[np.gcd(r,P)==1]
        L = np.pi/P*np.sum(chi(r)/np.tan(np.pi*r/P))
        missing = [p for p in ps if f%p]
        L /= math.prod(1-chi(p)/p for p in missing)
        assert abs(abs(S)**2-f*abs(L/np.pi)**2) < 3e-13*max(1,abs(S)**2)
        b = -2*(-1)**len(active)*S/math.prod(p-2 for p,_ in active)
        b *= math.prod(1-chi(p).conj() for p in missing)
        rebuilt += b*chi(N)*(density/delta)
        for i,gamma in enumerate((1,.5)):
            weight = abs(b)**2/(delta if i else 1)
            for p in odd:
                a = ((p-2)/(p-1))**gamma
                weight *= ((p-1)*a*a+(f%p!=0))/p
            totals[i,0] += weight
            for j,k in enumerate(KS):
                totals[i,1+2*j] += weight*chi(k).real
                totals[i,2+2*j] += weight*(math.gcd(f,k)==1)
    max_err = np.max(np.abs(rebuilt-exact))
    cor_err = rel_err = strata_err = 0.
    for i,gamma in enumerate((1,.5)):
        x = exact/np.sqrt(density) if i else exact
        pred = moments(totals[i], max(ps), gamma)
        for j,k in enumerate(KS):
            y = x[(k*N//2-1)%(P//2)]
            direct = [np.mean(x*y), np.mean(y*y)]
            for val, ref in zip(pred[j,:2], direct):
                rel_err = max(rel_err, abs(val-ref)/max(1,abs(ref)))
            if direct[1]:
                cor_err = max(cor_err, abs(pred[j,2]-np.corrcoef(x,y)[0,1]))
            if k in odd and direct[1]:
                m, alpha = totals[i,1+2*j:3+2*j]/totals[i,0]
                l = ((k-2)/(k-1))**gamma
                v = (k-1)*l*l/k
                for mask, f in ((N%k==0,m/alpha),(N%k!=0,m/math.sqrt(alpha*(alpha+(1-alpha)*(1+1/(k*v)))))):
                    if np.var(x[mask]) and np.var(y[mask]):
                        strata_err=max(strata_err,abs(f-np.corrcoef(x[mask],y[mask])[0,1]))
    assert max(max_err,cor_err,rel_err,strata_err)<5e-13
    for c in (0,1,2,4):
        shifted_formula(ps,c)
    for k in (1,)+KS:
        y=exact_scaled[(k*N//2-1)%(P//2)]
        for right,left in ((False,exact_scaled),(True,y)):
            exact_moment=Fraction(int(left@y),len(N)*P*P)
            assert divisor_moment(ps,k,right)==exact_moment
    var = Fraction(sum(int(v)**2 for v in exact_scaled),len(N)*P*P)
    print('w=%d P=%d V=%s max|Ddiff|=%.3g max_rel(moments)=%.3g max|fdiff|=%.3g strata=%.3g shifted and divisor sums exact' % (max(ps),P,var,max_err,rel_err,cor_err,strata_err))
    print('full period f_D', ' '.join('%d:%+.5f'%(k,v) for k,v in zip(KS,moments(totals[0],max(ps),1)[:,2])))


if __name__=='__main__':
    for ps in ((2,3),(2,3,5),(2,3,5,7),(2,3,5,7,11)):
        verify(ps)
    for c in (0,2,4):
        N,D,_=table((2,3),c)
        x=[Fraction(int(x),6) for x in D]
        y=[x[(int(n)-1)%3] for n in N]
        m=sum(x)/3
        print('w=3 c=%d raw C=%s centered C=%s V=%s' %(c,sum(a*b for a,b in zip(x,y))/3,sum((a-m)*(b-m) for a,b in zip(x,y))/3,sum((a-m)**2 for a in x)/3))
