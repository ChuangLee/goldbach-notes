"""Two marginal reports on the same starts. Only the key census is joint."""
import json
import numpy as np
from scan import H, layout, sieve

FIRST = 40
MAX_K = 13
NS = range(2**25+194,2**25+257,2)


def cuts(m,r,c):
    # Axes are prefix, first private bit, second private bit.
    assert np.array_equal(r.sum(1),c.sum(1))
    good = (r.min(1)>=0)&(c.min(1)>=0)
    cost = r[:,:,None]-c[:,None,::-1]-m
    cost = np.maximum(0,cost)*good[:,None,None]
    assert np.all((cost>0).sum(axis=(1,2))<=1)
    return good,cost


def reports(key,k,p,q):
    # The two scalar sums are read separately. Never tabulate (p,q) by joint key.
    def margins(codes):
        size = 2<<k
        def hist(a):
            return np.bincount(a,minlength=size).reshape(-1,2)
        return hist(codes)-hist(codes[p==1])-hist(codes[q==1])
    m = np.bincount(key,minlength=4<<k).reshape(-1,2,2)
    return m,margins(key>>1),margins((key>>2)*2+(key&1))


def trial(N,p):
    x = layout(N)
    assert x[0]+FIRST*H>x[-1] and x[-1]+(FIRST+MAX_K+1)*H<N//2
    key = np.zeros_like(x)
    for i in range(FIRST,FIRST+MAX_K+2):
        key = 2*key+p[x+i*H]
    l,r = p[x],p[N-x]
    rows = []
    for k in range(5,MAX_K+1):
        addr = key>>(MAX_K-k)
        m,a,b = reports(addr,k,l,r)
        ok,cost = cuts(m,a,b)
        cells = np.argwhere(cost>0)
        hits = []
        for u,i,j in cells.tolist():
            # A row vs the complementary column forces PP in the opposite cell.
            t = (addr==4*u+2*(1-i)+1-j)
            truth = int((l[t]*r[t]).sum())
            assert truth>=cost[u,i,j]
            hits.append(dict(prefix=format(u,'0%db'%k),ij=[i,j],m=m[u].tolist(),
                             row=a[u].tolist(),col=b[u].tolist(),need=int(cost[u,i,j]),
                             truth=truth,centers=x[t].tolist()))
        rows.append(dict(k=k,present=int((m.sum(axis=(1,2))>0).sum()),
                         kept=int((ok&(m.sum(axis=(1,2))>0)).sum()),
                         kept_rows=int(m[ok].sum()),bad=len(hits),forced=int(cost.sum()),
                         occupied=sum(min(sum(h['m'],[]))>0 for h in hits),
                         many=sum(len(h['centers'])>1 for h in hits),
                         example=max(hits,key=lambda h:(min(sum(h['m'],[])),h['need']),default=None)))
        if k==9:
            fixed = hits
    return dict(N=N,size=len(x),rows=rows,witnesses9=fixed)


if __name__=='__main__':
    p = sieve(NS[-1])
    print(json.dumps([trial(n,p) for n in NS],separators=(',',':')))
