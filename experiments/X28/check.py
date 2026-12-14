"""Small integer checks of the identities only. No sieve assumption is used."""
from functools import lru_cache
from math import isqrt


@lru_cache(None)
def factors(n):
    for p in range(2,isqrt(n)+1):
        if n%p==0:
            return (p,)+factors(n//p)
    return (n,)


def table(n):
    # Use integer powers even at equality, removing exactly the shared prefix.
    rows=range(isqrt(n)+1,n-isqrt(n))
    fs={a:factors(a) for a in rows}
    p={a:int(len(v)==1) for a,v in fs.items()}

    def bracket(v,w):
        return sum(v[a]*w[n-a] for a in rows)

    def rough(k,l=1):
        return {a:int(v[0]**k>n**l) for a,v in fs.items()}

    def diff(x,y):
        return {a:x[a]-y[a] for a in rows}

    g=bracket(p,p)
    for k,l,j,t,u in [(6,1,8,13,20),(24,5,8,3,5),(8,1,9,19,20)]:
        zi,zj=rough(k,l),rough(j)
        ri,rj=diff(zi,p),diff(zj,p)
        hi,hj=bracket(p,zi),bracket(p,zj)
        v,d,s=bracket(rj,zi),bracket(ri,zj),bracket(ri,rj)
        assert v==d+hj-hi
        assert g==hj+s-v==hi+s-d
        assert u*g==t*hj+(u-t)*(hi-d)+u*s-t*v
        assert s==sum(rj[a] and n**l<fs[n-a][0]**k and fs[n-a][0]**2<=n-a for a in rows)
    # Include a wider window as a control with multiple marks on one row.
    for k,b in [(12,5),(12,3)]:
        z=rough(k)
        m={a:sum(q**k>n>=q**b for q in set(v)) for a,v in fs.items()}
        J={a:z[a]*(1-m[a]) for a in rows}
        F=diff(p,J)
        rb=diff(rough(b),p)
        assert all(F[a]==z[a]*max(0,m[a]-1)-rb[a] for a in rows)
        assert g==bracket(F,F)+bracket(p,J)+bracket(F,J)


if __name__=='__main__':
    ns=list(range(4,504,2))+[1024,2016,4096,10000,30030]
    for n in ns:
        table(n)
    print(len(ns),'even sums, exact identities only')
