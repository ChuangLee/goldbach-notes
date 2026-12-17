"""Sieve constants and discrete checks for XNwide, XNap and the same-sign swaps."""
from fractions import Fraction as Q
from itertools import product
from math import gcd
import json
from bounds import Audit, above, below, cdiv


def periods(a):
    z=a.g
    def r(s):
        i=z.idx(s)
        return Q(z.low[0][i],z.unit),Q(z.high[1][i],z.unit)

    # k*epsilon > w. Work exactly at s = w/2, and take physical
    # sqrt(level) R=z^s in Selberg's mixed bound. Here z is the rough cutoff.
    # 1<=F(8) implies exp(-gamma)<=U(8)/8.
    em=r(8)[1]/8
    w=Q(46,5)
    s=w/2
    l,b=r(s)
    core=(2*l*b-b*b)/(s*s)
    mixed=2*em/(w-2)
    assert core>2*mixed
    wide=dict(k_epsilon_gt=str(w),e_minus_gamma_upper=above(em),common_lower=below(core),
              prime_mix_upper=above(mixed),spare_lower=below(core-2*mixed))
    # Start with two vector sieves at s=8. Charge the first prime
    # that spoils either of the two conditions, using both upper sieves.
    def first_prime(T):
        T=Q(T)
        h=z.h
        left=z.idx((T-1)/2)
        top=z.idx(Q(15,2))
        debit=sum(cdiv((2*i+2+h)*z.high[1][i+1]**2,i*i*z.unit) for i in range(left,top))
        m,M=r(8)
        low=4*(2*m*M-M*M-Q(debit,z.unit))/T**2
        high=2*em/(T-2)
        return dict(k_epsilon_gt=str(T),mesh=h,debit_units=debit,scale=z.unit,
                    common_lower=below(low),prime_mix_upper=above(high),spare_lower=below(low-2*high))
    wide['refined']=[first_prime(i) for i in ('9.174','9.175','9.18')]
    assert Q(wide['refined'][1]['spare_lower'])>0
    # Intersect these single-period envelopes with a second copy of the
    # SAME data at the coarser periods. Never postulate independent assignments.
    direct=[]
    for k,s,alpha in [(6,'2.53','.078'),(7,'2.41','.155'),(8,'2.335','.208'),
                      (9,'2.28','.246'),(10,'2.25','.274'),(12,'2.20','.316')]:
        s,alpha=Q(s),Q(alpha)
        lower,upper=r(s)
        t=s/k
        mass=z.mass(k)[0]-1
        excess=(lower*mass-upper)/t
        slack=Q(1,2)-t-alpha
        assert excess>0 and slack>0
        direct.append(dict(k=k,s=str(s),theta=str(t),period_power=below(alpha),
                           lcm_power_for_small_forced_mass=below(2*alpha),
                           limit_composite_mass_lower=below(mass),lower=below(lower/t),
                           upper=above(upper/t),spare_lower=below(excess),
                           exponent_slack=below(slack)))
    # All odd, 4-rough m = N-p have either one or three factors.
    # Keep the target with p' rough to N^(t/30) and NOT rough to N^(t/3).
    A3=a.shape(Q(4))[1][0]
    assert 30==2*15
    # L(30) >= 30*f(15)*exp(-gamma) >= 2*L(15).
    L30=2*r(15)[0]
    U3=r(3)[1]
    gap=A3*(L30-U3)-U3
    assert gap>0
    swap=dict(u=4,s=30,exclude_s=3,ordinary_C3_lower=below(A3),L30_lower=below(L30),
              U3_upper=above(U3),unused_minus_demand_times_theta=below(gap))

    # Wedge avoiding both the balanced semiprime band and all triples.
    from bounds import K,x22
    band=x22.log_interval(Q(21,19))
    top=a.shape(4)[1][1]
    h=a.mass(4)[0]-K*(band[1]+top)
    u=x22.log_interval(Q(19,7))[1]
    assert h>0 and u<1 and A3<top
    thin=dict(u=4,t='19/40',band_mass_upper=above(band[1]),thin_mass_upper=above(u),
              P_plus_thin_lower=below(h),P_if_thin_le_P_lower=below(h/2))
    def obstruction(k,p,h3,c3,h0,c0):
        p,h3,c3,h0,c0=map(Q,(p,h3,c3,h0,c0))
        gap=p**3*(h3-c3)-(1-p)**2*(2+p)*h0
        assert gap>0
        return dict(k=k,p=str(p),values=list(map(str,(h3,c3,h0,c0))),gap=below(gap),
                    averages=[[str(a+(b-a)*p**(3-i)) for a,b in [(h0,h3),(c0,c3)]] for i in range(3)])
    return dict(wide=wide,dirichlet_grh=direct,same_sign_swap=swap,thin=thin,
                shared=[obstruction(6,'.77','4.9','4.1','2.3',8),
                        obstruction(8,'.75','7.2','5.3','3.4',20)])


def direct_sums():
    # Verify the local Selberg denominator on small moduli exactly,
    # using log intervals. No primality estimate is invoked in this loop.
    from bounds import x22
    from functools import lru_cache
    @lru_cache(maxsize=None)
    def log(x): return x22.log_interval(x)[1]
    def factors(k):
        fs={}
        for d in range(2,k+1):
            while k%d==0:
                fs[d]=fs.get(d,0)+1
                k//=d
            if k==1: break
        return fs
    f=[{}]+[factors(i) for i in range(1,129)]
    P=[i for i in range(2,len(f)) if f[i]=={i:1}]
    tested=0
    for N,h,z,R in product([64,90,154],[1,2,3,7,12,35,55],[3,5,9,12],[12,16,32,64,128]):
        # Here W=h. Exact G(R) as a sum over all squarefree moduli.
        G=0
        for i in range(1,R+1):
            if gcd(i,h)>1 or any(e>1 for e in f[i].values()): continue
            y=1
            for p in f[i]:
                v=1+int(p<=z and N%p!=0)
                y*=Q(v,p-v)
            G+=y
        j=1
        for p in f[h]: j*=Q(p-1,p)
        loss=0
        for p in P:
            if p<=z and h*N%p:
                j*=Q(p-1,p-2)
                loss+=x22.log_interval(p)[0]/(p-1)
        assert G>=j*(log(R)-loss)
        tested+=1
    return tested


if __name__=='__main__':
    print(json.dumps(dict(**periods(Audit()),finite_Selberg_checks=direct_sums()),indent=2))
