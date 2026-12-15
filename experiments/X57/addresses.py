"""Real odd addresses, a fixed-residue mispairing, and exact cycle-parity controls.
The smooth statistic here is the exponential generator (5), valid on finite shapes.
"""
from collections import defaultdict
from fractions import Fraction
from math import exp, factorial, fsum, isqrt, log
import json


def spf(n):
    a=list(range(n+1))
    for p in range(2,isqrt(n)+1):
        if a[p]!=p:
            continue
        for x in range(p*p,n+1,p):
            if a[x]==x:
                a[x]=p
    return a


def factors(a,n):
    f=[]
    while n>1:
        p=a[n]
        f.append(p)
        n//=p
    return f


def power_floor(n,r,s):
    lo,hi=1,n+1
    while lo+1<hi:
        m=(lo+hi)//2
        if m**s<=n**r:
            lo=m
        else:
            hi=m
    assert lo**s<=n**r<(lo+1)**s
    return lo


def score(n,f,L,square,upper):
    # Finite score on distinct prime factors. s_A uses integer product comparison.
    z=6
    subsets=[(1,1.)]
    for p in sorted(set(f)):
        if p>square:
            break
        t=exp(-z*log(p)/L)-1
        subsets.extend([(d*p,w*t) for d,w in subsets if d*p<=square])
    P=fsum((1/z+.5-log(d)/L)*w for d,w in subsets)-exp(-z/2)/z
    x=log(f[-1])/L if f else 0.
    big=x*exp(-z*(1-x)) if f and f[-1]>square else 0.
    return (P,big,P*P,P*big, (-1)**len(f), int(len(f)==1),
           *(int(bool(f) and f[-1]>c) for c in upper))


def shifted_permutation(values,mod):
    rows=defaultdict(list)
    for i,x in enumerate(values):
        rows[x%mod].append(i)
    image=[0]*len(values)
    for b in rows.values():
        step=(len(b)+1)//2
        for i,u in enumerate(b):
            image[u]=b[(i+step)%len(b)]
    assert sorted(image)==list(range(len(values)))
    assert all(i!=j and (values[i]-values[j])%mod==0 for i,j in enumerate(image))
    return image


def observed(n,lo,hi,den,role):
    a=spf(n); L=log(n)
    cuts=[(3,4),(189,250),(757,1000),(19,25),(761,1000),(9,10),(249,250)]
    upper=[power_floor(n,r,s) for r,s in cuts]
    support=[x for x in range(1,n,2) if lo*n<x*den<hi*n]
    size=len(support)
    def read(x):
        f=factors(a,x)
        if x<5000:
            assert all(not any(p%q==0 for q in range(2,isqrt(p)+1)) for p in f)
        return score(x,f,L,isqrt(n),upper)
    X=[read(x) for x in support]
    Y=X[::-1] if hi+lo==den else [read(n-x) for x in support]
    perm=shifted_permutation(support,210)
    def avg(y):
        return round(fsum(y)/size,10)
    def side(t):
        return dict(projection=avg(a[0] for a in t),large_mass=avg(a[1] for a in t),
                    proj_square=avg(a[2] for a in t),proj_times_large=avg(a[3] for a in t),
                    lambda_mean=avg(a[4] for a in t),
                    counts=[sum(a[j] for a in t) for j in range(5,len(t[0]))])
    def match(ids):
        both=[sum(x[j]*Y[i][j] for x,i in zip(X,ids)) for j in range(5,len(X[0]))]
        signed=[sum(x[4]*Y[i][4]*x[j]*Y[i][j] for x,i in zip(X,ids))
                for j in range(5,len(X[0]))]
        assert signed[0]==both[0]
        return dict(pair_counts=both,lambda_products=signed,
                    lambda_sum=sum(x[4]*Y[i][4] for x,i in zip(X,ids)),
                    projection_times_other_large=avg(x[0]*Y[i][1] for x,i in zip(X,ids)),
                    projection_times_other_high76=avg(x[0]*Y[i][9] for x,i in zip(X,ids)),
                    true_sums=sum(j==i for j,i in enumerate(ids)))
    return dict(role=role,N=n,interval=[lo,hi,den],odd_rows=size,
                columns=['prime']+[f'>{r}/{s}' for r,s in cuts],max_floor=upper,
                first=side(X),second=side(Y),reflected=match(range(size)),
                rotate_within_mod210=match(perm))


def parts(n,bound=None):
    if n==0:
        yield ()
    else:
        for v in range(min(n,n if bound is None else bound),0,-1):
            for tail in parts(n-v,v):
                yield (v,)+tail


def cycle_check(n):
    rows=0; mark=defaultdict(int); alt=defaultdict(int)
    for p in parts(n):
        counts=[p.count(k) for k in range(1,n+1)]
        x=factorial(n)
        for j,c in enumerate(counts,1):
            x//=factorial(c)*j**c
        h=(-1)**(len(p)+1)
        rows+=x
        # mark[k] with multiplicity counts unordered subsets of the multiset of cycles
        z={():1}
        for k in p:
            snapshot=list(z.items())
            for u,v in snapshot:
                t=u+(k,)
                z[t]=z.get(t,0)+v
        for u,v in z.items():
            mark[u]+=x*v
            alt[u]+=x*v*h
    assert rows==factorial(n) and mark[()]==rows
    low=[u for u in mark if sum(u)<=n-2]
    assert all(alt[u]==0 for u in low)
    bad=min(sum(u) for u in alt if alt[u])
    assert bad==n-1 and alt[(n,)]==mark[(n,)]==rows//n
    return dict(n=n,permutations=rows,preserved_subset_types=len(low),
                first_distinguishing_budget=bad,
                independent_double_cycle=str(Fraction(1,n*n)),
                tilted_double_cycle=str(Fraction(mark[(n,)]**2-alt[(n,)]**2,rows**2)))


def main():
    z=6
    h=(1-exp(-z/2))/z
    v=.5/(2*z)-(1-exp(-z))/(4*z*z)
    return dict(exponential=z,limit=dict(projection=h,large_mass=h,proj_square=h*h+v,
                proj_times_large=h*h+v,projection_times_other_large=h*h,
                projection_times_other_high76=h*log(25/19)),
                odd=[observed(n,lo,hi,den,g) for n,lo,hi,den,g in [
                     (30030,1,9,10,'wheel'),(510510,1,9,10,'wheel'),
                     (524288,1,9,10,'power'),(1000034,1,4,10,'holdout-left'),
                     (1428578,3,5,8,'holdout-central')]],
                exact_cycle=[cycle_check(n) for n in [5,10,17,23]],
                scope='Permutation tilt 1-h*h preserves short mixed moments exactly. Rotation preserves only physical marginals and residues, not each mixed moment.')


if __name__=='__main__':
    print(json.dumps(main(),indent=2,ensure_ascii=False))
