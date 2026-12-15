"""[B] X51. Poisson-capacity duality and a signed Wiener construction.

python3 -B experiments/X51/reviews/graph-review-airy.py --check
Default prints a JSON record. No writes. All reported feasibility and optimality
checks use integers or Fraction. Decimal only selects candidate witnesses.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction
from math import acosh, comb, exp, factorial, isqrt, sqrt, log
from pathlib import Path
from functools import lru_cache
import argparse
import json


def heights(lam, J):
    # J! h_j, exact for integer lam
    h = [factorial(J)]
    for j in range(1, J+1):
        v, remainder = divmod(h[-1]*lam, j)
        assert remainder == 0
        h.append(v)
    return h


def action(lam, n):
    if n <= 2*lam:
        return 0.0
    return n*acosh(n/(2*lam))-sqrt(n*n-4*lam*lam)


def exact(lam, k, J):
    # R is a basis of roots. Each pivot is a weighted median in one coordinate.
    H = heights(lam, J)
    roots = list(range(1, k+1))
    products = [1]*(J+1)
    for r in roots:
        products = [z*(r-j) for j,z in enumerate(products)]
    moves = 0
    while True:
        for i,r in enumerate(roots):
            without = [z//(r-j) if j != r else 0 for j,z in enumerate(products)]
            v = 1
            for t in roots:
                if t != r:
                    v *= t-r
            without[r] = v
            weights = [j*h*abs(a) for j,(h,a) in enumerate(zip(H,without))]
            total = sum(weights)
            left = sum(weights[:r])
            if 2*left <= total and 2*(left+weights[r]) >= total:
                continue
            t = 0
            for j,a in enumerate(weights):
                t += a
                if 2*t >= total:
                    break
            assert j != r and j not in roots
            new = [a*(j-x) for x,a in enumerate(without)]
            # Independent exact objective decrease check.
            assert (sum(h*abs(a) for h,a in zip(H,new))*products[0] <
                    sum(h*abs(a) for h,a in zip(H,products))*new[0])
            products = new
            roots[i] = j
            moves += 1
            break
        else:
            break
    # Independently certify the weighted L1 optimum at all k roots.
    # Direction b_r(j)=j product_{s!=r} (s-j), vanishes at the other roots.
    # The subgradients at different zeros can be chosen independently.
    for r in roots:
        center = r*H[r]
        for t in roots:
            if t != r:
                center *= abs(t-r)
        derivative = sum(j*H[j]*abs(a)//(r-j) for j,a in enumerate(products)
                         if j != r)
        assert abs(derivative) <= center
    err = Fraction(sum(h*abs(a) for a,h in zip(products[1:],H[1:])),
                   H[0]*products[0])
    return err,sorted(roots),moves


def bessel(lam, maxindex):
    # J_n(2 lam). Forward recurrence is unstable at large n,
    # so evaluate each by its own series.
    a = D(lam)
    out = []
    lead = D(1)
    for n in range(maxindex+1):
        term = lead
        s = term
        for i in range(1,5000):
            term = -term*a*a/(i*(n+i))
            prev = s
            s += term
            if s == prev and i > lam:
                break
        else:
            raise ArithmeticError('Bessel series')
        out.append(s)
        lead = lead*a/(n+1)
    def B(t):
        return out[abs(t)]*(-1 if t<0 and t%2 else 1)
    return B


def dual(lam,k,J):
    # Real Bessel moments are NOT assumed exact. Round tail entries at a
    # common denominator, repair j=1,...,k+1 exactly, verify every inequality.
    n = k+1
    nu = lam-1
    b = 2
    B = bessel(nu,J+2*n+10)
    H = heights(lam,J)
    score = []
    for offset in range(n,n+max(8,int(lam**(1/3))*2)):
        for gap in [0,b,4]:
            raw = [B(j-offset)-(B(j-offset-gap) if gap else 0) for j in range(J+1)]
            denom = max(abs(v) for v in raw)
            score.append((abs(raw[0])/denom,offset,gap,denom))
    _,offset,gap,denom = max(score)
    sequence = [B(j-offset)-(B(j-offset-gap) if gap else 0) for j in range(J+1)]
    if sequence[0]<0:
        sequence = [-v for v in sequence]
    # Coefficients approximate h_j(nu) sequence[j]/denom. No absolute scale
    # enters the later certificate other than H[0].
    gran = 10**90
    guess = []
    weight = D(1)
    for j,c in enumerate(sequence):
        guess.append(int((weight*c*gran/denom).to_integral_value()))
        weight = weight*nu/(j+1)
    # Cardinal function at i on the nodes 1,...,n, evaluated outside them.
    for i in range(1,n+1):
        left = guess[0]*((-1)**(i-1))*comb(n,i)
        right = sum(guess[j]*comb(j-1,i-1)*comb(j-i-1,n-i)
                    for j in range(n+1,J+1) if guess[j])
        guess[i] = -left-((-1)**(n-i))*right
    assert all(abs(a)*H[0]<=w*gran for a,w in zip(guess,H))
    assert all(sum(a*j**i for j,a in enumerate(guess) if a)==0 for i in range(k+1))
    val = Fraction(guess[0],gran)
    return val,offset,gap


def signed(lam,k,J):
    # Smooth positive-frequency cutoff followed by a finite iteration.
    # After obtaining a polynomial guess, its weighted L1 loss is exact.
    n = k+1
    t = acosh(max(1,n/(2*lam)))
    width = max(1,round(min(lam**(1/3),1/t))) if t else max(1,round(lam**(1/3)))
    B = bessel(lam,4*n+100)
    def cutoff(r):
        u = min(D(1),max(D(0),D(r-n+width+1)/(width+1)))
        return u*u*u*(10-15*u+6*u*u)
    # Z uses frequencies -i. y stores chi U(1+Z), r indexes all high modes.
    length = 3*lam+30
    freq = range(max(0,n-width),n+3*lam+45)
    T = [[B(r+i) for i in range(length)] for r in freq]
    chi = [cutoff(r) for r in freq]
    z = [D(0)]*length
    for it in range(55):
        y = [c*(row[0]+sum(b*u for b,u in zip(row,z))) for c,row in zip(chi,T)]
        new = [sum(s*t for s,t in zip(y,col)) for col in zip(*T)]
        if sum(abs(a-b) for a,b in zip(z,new)) < D('1e-48'):
            break
        z = new
    method='neumann'
    if it==54:
        # At and below the transition the short Neumann approximation may
        # still be poor. Solve the small truncated linear system instead.
        method='direct'
        cols=list(zip(*T))
        mat=[]
        for i,col in enumerate(cols):
            t=[x*y for x,y in zip(chi,col)]
            row=[sum(b*u for b,u in zip(t,other)) for other in cols]
            mat.append([D(i==j)-x for j,x in enumerate(row)]+[row[0]])
        for i,row in enumerate(mat):
            assert row[i]>0
            for j in range(i+1,length):
                v=mat[j][i]/row[i]
                for l in range(i+1,length+1):
                    mat[j][l]-=v*row[l]
        for i in range(length-1,-1,-1):
            z[i]=(mat[i][-1]-sum(mat[i][j]*z[j] for j in range(i+1,length)))/mat[i][i]
        y=[c*(row[0]+sum(b*u for b,u in zip(row,z))) for c,row in zip(chi,T)]
    A = [D(1)]+[-sum(s*B(r-j) for s,r in zip(y,freq)) for j in range(1,n)]
    h = [D(1)]
    for j in range(1,n):
        h.append(h[-1]*lam/j)
    gran = 10**75
    coeff = [int((gran*sum(A[j-i]*h[i] for i in range(j+1))).to_integral_value())
             for j in range(n)]
    # A(-z)=e^{lambda z} sum_i coeff[i] (-z)^i/gran after rounding.
    assert coeff[0] == gran
    H = heights(lam,J)
    tail = sum(abs(sum((-1)**i*a*H[j-i] for i,a in enumerate(coeff) if i<=j))
               for j in range(1,J+1))
    return Fraction(tail,H[0]*gran),width,it+1,method


def measure(lam,k):
    J = lam**2
    err,roots,moves = exact(lam,k,J)
    with localcontext() as c:
        c.prec = 138
        low,offset,gap = dual(lam,k,J)
        high,width,iterations,method = signed(lam,k,J)
    assert 0<low<=min(1,err) and err<=high
    x = action(lam,k+1)
    return dict(lam=lam,k=k,J=J,roots=roots,pivots=moves,exact_loss=float(err),
                delta=float(min(err,1)),bessel_lower=float(low),wiener_upper=float(high),
                ratio=float(high/low),cost_tilt=x,asymptotic=exp(-x),
                dual_n=offset,dual_b=gap,cutoff_width=width,iterations=iterations,method=method)


def run():
    return [measure(lam,k) for lam in (8,16,24)
            for k in (2*lam-round(2*lam**(1/3)),2*lam,2*lam+round(2*lam**(1/3)))]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Use assertions")
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    rows=run()
    if args.check:
        saved=json.loads(Path(__file__).with_suffix('.json').read_text())
        for row,expected in zip(rows,saved['rows']):
            for key,val in row.items():
                if isinstance(val,float):
                    assert abs(val-expected[key])<1e-11*max(1,abs(val))
                else:
                    assert val==expected[key]
        assert len(rows)==len(saved['rows'])
        print('OK exact primal and dual certificates',len(rows))
    else:
        print(json.dumps(rows,sort_keys=True))

