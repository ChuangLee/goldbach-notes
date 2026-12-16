"""Compare four integer lifts before using them on larger sets."""
from math import gcd
import json
from pathlib import Path


def row(N,u,p,q):
    a=p*q
    assert gcd(N,u*a)==1 and p!=q
    y=u*a%N
    mu={1:1,p:-1,q:-1,a:1}
    c=sum(w for d,w in mu.items() if d*((u*(a//d))%N)<N)
    r=sum(w for d,w in mu.items() if u*d<N)
    def step(x,s,t):
        return int(x*s>=N and ((x*s)%N)*t>=N)
    assert c==int(gcd(a,y)==1)==int(gcd(a,u*a//N)==1)
    answer=[c,r,step(u,p,q),step(u,q,p)]
    if (N-u)*a<N:assert answer==[1]*4
    return dict(N=N,u=u,a=a,p=p,q=q,y=y,coefficients=answer)


def run():
    controls=[row(16,7,3,5),row(116,111,3,5)]
    assert controls[0]['coefficients']==[0,1,1,0]
    assert controls[1]['y']==41
    total=agree=targets=0
    for N in range(16,122,2):
        for u in range(1,N):
            for p,q in [(3,5),(3,7),(5,11)]:
                if gcd(N,u*p*q)!=1:continue
                ans=row(N,u,p,q)
                total+=1
                agree+=len(set(ans['coefficients']))==1
                targets+=(N-u)*p*q<N
    return dict(order=['T/L','L^-1 T','p then q','q then p'],controls=controls,
                rows=total,different=total-agree,targets=targets,different_on_target=0)


if __name__=='__main__':
    results=run()
    Path(__file__).with_suffix('.json').write_text(json.dumps(results,indent=2)+'\n')
    print(results)
