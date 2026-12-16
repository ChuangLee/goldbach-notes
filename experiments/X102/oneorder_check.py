"""Reproduce ONEORDER on actual composite addresses and verify fourth order identities."""
from itertools import combinations
from math import comb, exp, fsum, log, prod
from pathlib import Path
import json
from kernel_check import mu, factors
from resonance_check import sign, SEED


def omega(x):
    return exp(-1 / x) if x > 0 else 0.0


def cutoff(t):
    if t <= 0.3:
        return 1.0
    if t >= 0.4:
        return 0.0
    return omega(0.4-t) / (omega(0.4-t)+omega(t-0.3))


def raw(n):
    """All squarefree divisors, including those of non-squarefree n."""
    primes = sorted(set(factors(n)))
    ds = [1]
    for p in primes:
        ds += [p*m for m in ds]
    return fsum(mu(m)*log(n//m)/log(n)*(1.0-cutoff(log(m)/log(n)))
                for m in ds if 1 < m < n)


def elementary4(t):
    a,b,c,d=(sum(x**j for x in t) for j in (1,2,3,4))
    return a**4 - 6*a*a*b + 3*b*b + 8*a*c - 6*d


def exact():
    num=0
    for h in range(4,23):
        for neg in range(h+1):
            z=[-1]*neg+[1]*(h-neg)
            s=sum(z)
            assert elementary4(z)==s**4-(6*h-8)*s*s+3*h*(h-2)
            assert elementary4(z)==24*sum(prod(y) for y in combinations(z,4))
            num+=1
    v=[-7,0,5,3,-2,0,4,-5,8]
    assert elementary4(v)==24*sum(prod(y) for y in combinations(v,4))
    return num


def direct_walsh(data,A,J,h):
    out=[]
    for d in combinations(range(h),4):
        e=[h-1-i for i in d]
        def coord(U,D):
            return fsum(prod(data[u+i] for i in D) for u in range(U.start,U.stop-h+1))
        out.append(coord(A,d)*coord(J,e))
    return fsum(out)/((len(A)-h+1)*(len(J)-h+1)*comb(h,4))


def rolling(data,A,J,h,n0):
    """Sum over all legal start pairs once by their center, using Newton's identity."""
    x=8*A.start
    v4=ref=mmax=0.0
    pairs=0
    count_ref=0
    quantity=[]
    for n in range(A.start+J.start+h-1,A.stop+J.stop-h):
        lo=max(A.start,n-J.stop+1)
        hi=min(A.stop,n-J.start+1)
        t=[data[k]*data[n-k] for k in range(lo,hi)]
        if x<=n<2*x:
            assert len(t)==len(A)
            if n==n0:
                ref=fsum(t)
            else:
                mmax=max(mmax,abs(fsum(t)))
        terms=[(z,z*z,z*z*z,(z*z)**2) for z in t]
        a,b,c,d=[fsum(tup) for tup in zip(*terms[:h])]
        contrib=[]
        refm=[]
        for i in range(h-1,len(t)):
            if i>=h:
                r,s=terms[i],terms[i-h]
                a+=r[0]-s[0]
                b+=r[1]-s[1]
                c+=r[2]-s[2]
                d+=r[3]-s[3]
            contrib.append(a**4-6*a*a*b+3*b*b+8*a*c-6*d)
            if n==n0:
                refm.append(abs(a))
        if n==n0:
            count_ref=len(refm)
            local_mean=fsum(refm)/count_ref
            local_fourth=fsum((m/h)**4 for m in refm)/count_ref
        quantity.append(fsum(contrib))
        pairs+=len(contrib)
    assert pairs==(len(A)-h+1)*(len(J)-h+1)
    assert count_ref==len(A)-h+1
    v4=fsum(quantity)/(24*comb(h,4)*pairs)
    return {'V4':v4,'XL8_V4':x*log(x)**8*v4,'start_pairs':pairs,
            'N0_long_sum':ref,'N0_mean_absolute_window_sum':local_mean,
            'N0_mean_normalized_fourth':local_fourth,'other_centers_max_absolute_sum':mmax}


def run(x,small=False):
    h=round(x**(2/3))
    while h**3>x**2:
        h-=1
    while (h+1)**3<=x**2:
        h+=1
    A=range(x//8,x//4+1)
    J=range(3*x//4,15*x//8+1)
    c={k:raw(k) for U in [A,J] for k in U}
    assert all(c[k]==0 for k in c if len(factors(k))==1)
    mags={k:abs(y) for k,y in c.items()}
    n0=max((n for n in range(19*x//10+1,198*x//100+1)
            if n%2==0 and 50*n<99*x),key=lambda n:fsum(mags[k]*mags[n-k] for k in A))
    total=fsum(mags[k]*mags[n0-k] for k in A)
    acc=0
    for k in A:
        acc+=mags[k]*mags[n0-k]
        if 2*acc>=total:
            cut=k
            break
    table1={k:a*sign(k) for k,a in mags.items()}
    table2={k:table1[k] if k in A else a*sign(n0-k)*(1 if n0-k<=cut else -1)
            for k,a in mags.items()}
    info={'X':x,'H':h,'N0':n0,'cut_after':cut,'N0_sum_abs':total,
          'nonzero_A':sum(c[k]!=0 for k in A),'nonzero_J':sum(c[k]!=0 for k in J)}
    for name,data in [('natural_B',c),('same_phase',table1),('reflected_phase_one_cut',table2)]:
        assert all(abs(data[k])==mags[k] for k in c)
        stats=rolling(data,A,J,h,n0)
        if small:
            d=direct_walsh(data,A,J,9)
            via_newton=rolling(data,A,J,9,n0)['V4']
            assert abs(d-via_newton)<1e-13
            stats['H9_direct']=d
            stats['H9_newton']=via_newton
        info[name]=stats
    assert abs(info['reflected_phase_one_cut']['N0_long_sum'])<=2*max(mags.values())**2+1e-10
    return info


if __name__=='__main__':
    data={'integer_krawtchouk_cases':exact(),'seed':SEED.decode(),
          'primary':run(2048,True),'holdout':run(4096)}
    s=json.dumps(data,indent=2,ensure_ascii=False)+'\n'
    Path(__file__).with_suffix('.json').write_text(s)
    print(s,end='')
