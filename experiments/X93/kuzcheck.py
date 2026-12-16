"""KUZ (3), zero frequency, p-adic lifting and actual factorisations."""
from collections import Counter
from itertools import product
from math import gcd,prod,log
import json
from high93 import physical
from check93 import prime

def reduce_poly(coeffs):
    # In cyclotomic coordinates for c=prod p^e, eliminate last member of
    # each fibre modulo p^(e-1) using the p-term vanishing relation.
    c=len(coeffs)
    for p in range(2,c+1):
        if c%p or not prime(p): continue
        v=p
        while c%(v*p)==0:v*=p
        for j in range(c):
            if j%v>=v-v//p:
                amount=coeffs[j]
                for l in range(0,c,c//p):
                    coeffs[(l+j)%c]-=amount
    return coeffs

def verify(c):
    div=[d for d in range(1,c+1) if c%d==0]
    unit={d:[(u,pow(u,-1,d)) for u in range(d) if gcd(u,d)==1] for d in div}
    cnt=0
    for t in range(c):
        xy=[(x,y) for x in range(c) for y in range(c) if (x*y-t)%c==0]
        assert len(xy)==sum(r*len(unit[c//r]) for r in div if t%r==0)
        for h,k in product(range(c),repeat=2):
            out=[0]*c
            for x,y in xy:out[(h*x+k*y)%c]+=1
            for r in div:
                if h%r or k%r:continue
                for u,v in unit[c//r]:out[(r*t*u+(h//r)*k*v)%c]-=r
            assert not any(reduce_poly(out)), (c,t,h,k)
            cnt+=1
    return cnt

def lifting(p,K):
    checked=0
    for j in range(1,K+1):
        q=p**j
        vals=Counter(x*y%q for x in range(q) for y in range(q))
        marked=Counter(x*y%q for x in range(0,q,p) for y in range(q))
        for n in range(q):
            total=sum(a*vals[(n-r)%q] for r,a in vals.items())
            one=sum(a*vals[(n-r)%q] for r,a in marked.items())
            if n%p:
                assert total*p*p==q**3*(p*p-1)
                assert one*p*p==q**3*(p-1)
            else:
                assert one*p<=5*q**3
                if j==1: assert total*p*p==q**3*(p*p+p-1)
            checked+=1
    return checked
if __name__=='__main__':
    rows=[physical((.238,.377,.385),(.243,.373,.384)),
          physical((.248,.375,.377),(.249,.372,.379)),
          physical((.30,.33,.37),(.296,.342,.362))]
    for r in rows:
        r['K']=r['left'][0]+r['right'][0]<.5
        r['x']=sum(r['left'][:2]);r['y']=sum(r['right'][:2])
        assert r['x']>.6 and r['y']>.6 and r['both']==0
    assert [r['K'] for r in rows]==[True,True,False]
    print(json.dumps(dict(mod_checks=sum(verify(c) for c in range(1,25)),
             lifts=sum(lifting(p,k) for p,k in [(2,7),(3,4),(5,3),(7,2)]),rows=rows),indent=2))
