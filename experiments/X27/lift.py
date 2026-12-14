"""Check the finite hypotheses for the t^2 lift of the 24 original rows."""
from math import gcd,isqrt,lcm,prod
import json
from trial import HERE,STRIPS,read,read_edges,rule,prime,weave


def lift():
    a=read(HERE/'../X26/rows.json')
    rows,D=a['rows'],a['bound']
    N0=1578082940
    assert D**2<N0-1<N0+2<(D+1)**2
    assert 3*min(rows)>2*(N0+2) and 4*max(rows)<3*(N0-1)
    small=[p for p in range(2,len(rows)+1) if prime(p)]
    L=lcm(515,463,389)
    H=lcm(515,prod(small))
    gaps={}
    for p in small:
        roots={n%p for n in rows}
        gaps[p]=next(i for i in range(p) if i not in roots)
    # Choose one large t. For t>D+1 each surviving pair must split t^2.
    t=L*(10**10//L)+1
    while not prime(t):
        t+=L
    assert t>max(rows) and gcd(t,H)==1
    edges=weave.pairs(rows,D,STRIPS)
    test=[]
    limit=isqrt(N0*t*t+H)
    assert limit//t==D and limit==isqrt(N0*t*t)
    for s in STRIPS:
        for i,n in enumerate(rows):
            w=n//s
            for d in range(1,isqrt(w)+1):
                if w%d:
                    continue
                for j in (0,1,2):
                    x,y=d*t**j,(w//d)*t**(2-j)
                    if max(x,y)<=limit:
                        assert j==1
                        test.append((s,i,x,y))
    assert test==[(s,i,d*t,e*t) for s,i,d,e in edges]
    hist=read_edges(test,len(rows),rule())
    assert len(test)==240 and all(min(h)==0 and max(h)>0 for h in hist)
    for m in (389,463,515):
        assert all((u%m,v%m)==(d%m,e%m) for (_,_,u,v),(_,_,d,e) in zip(test,edges))
    cycle=weave.short_cycle(test,515,8)
    assert not weave.short_cycle(test,515,7) and len(cycle)==8
    blind=weave.blind(test,STRIPS,len(rows))
    assert weave.solve(blind,len(rows))['free']==1
    bits=[int(h[1]>0) for h in hist]
    assert all(bits[i]^bits[j] for m,_ in blind for i,j in [tuple(weave.positions(m))])
    return dict(N0=N0,D=D,L=L,H=H,missing=gaps,sample_scale=t,
                edges=len(edges),cycle515=cycle,frozen515=bits)


if __name__=='__main__':
    print(json.dumps(lift(),indent=2))
