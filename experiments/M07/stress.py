"""Bus 27. Keep the prime tape frozen. Move mass between rho lanes."""
from math import isqrt
import json
from words import search, HERE

N = 262144
product = search.VM['product']


def inputs(n):
    rho = [0]*(n+1)
    for x in range(1,isqrt(n//2)+1,2):
        v = 2*x*x
        for y in range(1,isqrt(n-v)+1,2):
            rho[v+y*y] += 1
    mask = [1]*(n+1)
    for d in range(3,isqrt(n)+1,2):
        for k in range(d*d,n+1,2*d*d):
            mask[k] = 0
    return rho[3::16], rho[11::16], mask


def first(indices):
    return next((16*i+14 for i in indices), None)


def bounded(a,b,s,cap):
    # Allow arbitrary nonnegative integer replacements on both lanes.
    # A0=B0=1. At every later step the next sum x[k]+y[k] is forced.
    pool = [([1],[1],0)]
    sizes = []
    for k in range(1,64):
        nxt = []
        for x,y,delta in pool:
            total = s[k]-sum(u*v for u,v in zip(x[1:],y[:0:-1]))
            end = delta+total-a[k]-b[k]
            if abs(end)>cap:
                continue
            for u in range(max(0,a[k]-delta-cap),min(total,a[k]-delta+cap)+1):
                if k==1 and u%2:
                    continue  # The only squarefree lane contribution to G30 is x[1].
                nxt.append((x+[u],y+[total-u],end))
        pool = nxt
        sizes.append(len(pool))
        if not pool:
            return dict(cap=cap, empty_at=16*k+14, sizes=sizes)
    return dict(cap=cap, empty_at=None, sizes=sizes)


def probe(n=N):
    a,b,mask = inputs(n)
    s = product(a,b)
    def read(x,y):
        return product([u%2*m for u,m in zip(x,mask[3::16])],
                       [u%2*m for u,m in zip(y,mask[11::16])])
    g = read(a,b)
    def trial(x,y):
        q = read(x,y)
        before = peak = 0
        for ax,by in zip((i-j for i,j in zip(x,a)), (i-j for i,j in zip(y,b))):
            peak = max(peak,abs(before+ax),abs(before+ax+by))
            before += ax+by
        return dict(prefix_peak=peak, edited=sum(i!=j for i,j in zip(x,a))+sum(i!=j for i,j in zip(y,b)),
                    first_bad_identity=first(i for i,z in enumerate(product(x,y)) if z!=s[i]),
                    first_lost=first(i for i,z in enumerate(q) if g[i] and not z),
                    G30=q[1], negative=sum(z<0 for z in q))
    x,y = a.copy(),b.copy()
    x[1],y[1] = y[1],x[1]
    # A partial exchange preserving the entire convolution.
    u,v = b.copy(),a.copy()
    u[-1],v[-1] = a[-1],b[-1]
    return dict(horizon=n, targets=len(a), G30=g[1], coefficients=[a[1],b[1]], tail=g[-1],
                bounded=[bounded(a,b,s,k) for k in (1,2)],
                local=trial(x,y), exchange=trial(u,v), fixed_prime_tape='invariant',
                strict_positive_to_negative=False)


if __name__ == '__main__':
    result = probe()
    (HERE/'stress.json').write_text(json.dumps(result,separators=(',',':'))+'\n')
    print(result)
