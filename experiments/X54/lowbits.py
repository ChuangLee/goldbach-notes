"""Exhaustively test the predicted symbol space with constant integer moment and two modular powers."""
from itertools import product
from math import factorial
import json


def valuation(x):
    return (x&-x).bit_length()-1


def test(coeffs,b,k):
    r=len(coeffs)
    m=1<<b
    d=k+r
    h=1<<d.bit_length()
    size=max(h,m)+k+1
    rows=[]
    for u in range(size):
        x=1+2*u
        den=x**r+sum(c*x**j for j,c in enumerate(coeffs))
        assert den%2
        inv=pow(den,-1,m)
        rows.append([x**j*inv%m for j in range(r)])
    got=set()
    # Remove the freely adjustable degree-k phase by k+1 forward differences.
    # A binary label f is attainable exactly when all higher differences of the
    # modular phase are 0 or 1/2. Free initial differences give j<=k coordinates.
    for c in product(range(m),repeat=r):
        vec=[sum(a*t for a,t in zip(c,row))%m for row in rows]
        label=0
        okay=True
        for j in range(size):
            if j>k:
                v=vec[0]
                if (2*v)%m:
                    okay=False
                    break
                if v:
                    label|=1<<j
            vec=[(v-u)%m for u,v in zip(vec,vec[1:])]
        if okay:
            got.add(label)
    eff=max([k]+[j for j in range(d+1) if j+valuation(factorial(j))<b])
    expected={j<<(k+1) for j in range(1<<(eff-k))}
    # The test covers a full period of translated order-(k+1) differences.
    # Every surviving modular phase can be corrected by a degree-k polynomial.
    assert got==expected,(coeffs,b,k,got,expected)
    return dict(B_lower=coeffs,b=b,k=k,r=r,effective=eff,free_labels=len(got))


if __name__=='__main__':
    cases=[]
    for c in ([0],[0,0],[2,0],[1,1]):
        for b in (0,1,2,3,4,5):
            for k in (0,1):
                cases.append(test(c,b,k))
    print(json.dumps(cases,indent=2))
