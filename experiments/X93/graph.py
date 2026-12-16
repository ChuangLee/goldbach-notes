"""同一平衡盒 A=短 D(a,s), B=长 D(a,r), C=H(a;s,r)。每端读数 1，在 r/s 单裂响应为 10,01,11。"""
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from fractions import Fraction as F
from pathlib import Path
cells=tuple(a+b for a,b in product('ABC',repeat=2) if a+b!='CC')
costs=(1,1,-1,-1,-1,1)
def vertices(e):
    return 'ABC'.index(e[0]),3+'ABC'.index(e[1])
def available(p,q,y,n):
    x=p+q
    h=x+y-n
    for d in (p,q):
        if 2*x+3*y<3*n and h<d<4*n-5*x-2*y: return True
        for k in (2,3):
            if 2*k*h<y and (k-1)*(d-2*h)>2*y-n and d<x-(2*k-1)*h: return True
    return False
def edges(t,w):
    a,s,r=t
    b,u,v=w
    n=sum(t)
    assert n==sum(w) and 0<a<s<r<n/2 and 0<b<u<v<n/2
    out=[]
    for x,y in cells:
        i=s if x=='A' else r
        j=u if y=='A' else v
        if x=='C': ok=2*a+3*(b+j)<2*n
        elif y=='C': ok=2*b+3*(a+i)<2*n
        else: ok=33*max(a+i,b+j)<17*n or available(a,i,b+j,n) or available(b,j,a+i,n)
        if ok:out.append(x+y)
    return tuple(out)
def flow(supp):
    rem=list(costs)
    w={}
    pieces={e:vertices(e) for e in supp}
    while pieces:
        deg=Counter(i for pq in pieces.values() for i in pq)
        leaf=next((i for i in deg if deg[i]==1),None)
        if leaf is None:return None
        edge=next(e for e in pieces if leaf in pieces[e])
        p,q=pieces.pop(edge)
        f=rem[p] if p==leaf else -rem[q]
        rem[p]-=f
        rem[q]+=f
        if f:w[edge]=f
    if any(rem):return None
    return w
def local_oscillation(w):
    # generic ordered split r or s on each end, F=1
    return [sum(w.get(x+y,0) for x in left for y in right) for left,right in product(('AC','BC'),repeat=2)]
@lru_cache(None)
def evaluate(allowed):
    options=[w for k in range(1,6) for s in combinations(allowed,k) if (w:=flow(s))]
    if not options:return {'possible':False}
    w=min(options,key=lambda w:(sum(map(abs,w.values())),max(map(abs,local_oscillation(w))),len(w)))
    assert [sum(w.get(x+y,0) for y in 'ABC') for x in 'ABC']==[1,1,-1]
    assert [sum(w.get(x+y,0) for x in 'ABC') for y in 'ABC']==[1,1,-1]
    return {'possible':True,'coeff':w,'l1':sum(map(abs,w.values())),'44':local_oscillation(w)}
def ex(t,w):
    edge=edges(t,w)
    return dict(t=t,w=w,available=edge,five=all(e in edge for e in ['AA','AB','BA','AC','CA']),**evaluate(edge))
def test(n):
    triples=[(a,b,n-a-b) for a in range(1,n//3+1) for b in range(a+1,(n-a-1)//2+1) if 2*(n-a-b)<n]
    out=Counter()
    seen={}
    for t,w in product(triples,repeat=2):
        result=ex(t,w)
        label=result.get('l1',0)
        out[label]+=1
        seen.setdefault(label,result)
    return {'n':n,'triples':len(triples),'rows':len(triples)**2,'classes':out,'seen':seen}
if __name__=='__main__':
    ans={'examples':[ex((15,492,493),(15,492,493)),ex((60,445,495),(20,485,495)),ex((60,445,495),(60,445,495))],'grid':[test(n) for n in (31,45,71)]}
    print(json.dumps(ans,indent=2))
