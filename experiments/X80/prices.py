#!/usr/bin/env python3
"""Prime constraints on short divisor sums. Exact checks, then a sparse solve.
Usage: python3 -B prices.py. Standard library only. No integer sampling.
"""
import json
from array import array
from fractions import Fraction as F
from math import gcd, fsum, isqrt, log, log1p


def sieve(D):
    mu, phi, primes = array('b', [1])*(D+1), array('I', range(D+1)), []
    for p in range(2, D+1):
        if phi[p] != p:
            continue
        primes.append(p)
        for r in range(p, D+1, p):
            phi[r] -= phi[r]//p
            mu[r] *= -1
        for r in range(p*p, D+1, p*p):
            mu[r] = 0
    return mu, phi, primes


def solve(a, rhs):
    """Exact over Q or numerical over floats. SPD, Gaussian elimination."""
    n = len(rhs)
    rows = [a[i][:] + [rhs[i]] for i in range(n)]
    for k in range(n):
        v = rows[k]
        assert v[k] > 0
        for i in range(k+1, n):
            u = rows[i]
            f = u[k]/v[k]
            if f:
                for j in range(k+1, n+1):
                    u[j] -= f*v[j]
    ans = [0]*n
    for i in reversed(range(n)):
        u = rows[i]
        ans[i] = (u[-1]-sum(u[j]*ans[j] for j in range(i+1, n)))/u[i]
    return ans


def direct_min(known, matrix):
    D = len(matrix)-1
    free = [i for i in range(1, D+1) if i not in known]
    sol = solve([[matrix[i][j] for j in free] for i in free],
                [-sum(matrix[i][j]*k for j, k in known.items()) for i in free])
    f = dict(known)
    f.update(zip(free, sol))
    value = sum(k*sum(matrix[i][j]*l for j, l in f.items()) for i,k in known.items())
    return f, value


def exact(D, B):
    mu, phi, ps = sieve(D)
    labels = [1] + [p for p in ps if p <= B]
    c = [1] + [-1]*(len(labels)-1)
    known = dict(zip(labels, c))
    v = [[p*mu[r//p] if r and r%p == 0 else 0 for r in range(D+1)] for p in labels]
    gram = [[sum(F(a[r]*b[r],phi[r]) for r in range(1,D+1))
             for b in v] for a in v]
    w = solve(gram, c)
    beta = [0] + [sum(u[r]*wi for u,wi in zip(v,w))/phi[r] for r in range(1,D+1)]
    coef = {d:d*sum(mu[k]*beta[k*d] for k in range(1,D//d+1)) for d in range(1,D+1)}
    forms = []
    for mode in ['crt', 'window']:
        mat = [[F(0)]*(D+1) for _ in range(D+1)]
        for d in range(1,D+1):
            for e in range(1,D+1):
                l = d*e//gcd(d,e)
                mat[d][e] = (F(1,l) if mode == 'crt'
                             else F((3*D*D)//l-(D*D-1)//l,2*D*D))
        opt, value = direct_min(known, mat)
        if mode == 'crt':
            assert coef == opt and value == sum(u*t for u,t in zip(w,c))
        else:
            rows = [F(0)]*(3*D*D+1)
            for d, z in opt.items():
                for j in range(((D*D+d-1)//d)*d,len(rows),d):
                    rows[j] += z
            assert sum(x*x for x in rows) == 2*D*D*value
        forms.append(value)
    val = sparse(D, [D//B] if D%B == 0 else [1])[0][0]['cost']
    if D%B == 0:
        assert abs(val-float(forms[0])*log(D)) < 1.e-7
    # Removing square moduli changes the finite minimum.
    sqfree = dict(known)
    sqfree.update({i:0 for i in range(1,D+1) if not mu[i]})
    sq = [[F(gcd(i,j),i*j) if i*j else F(0) for j in range(D+1)] for i in range(D+1)]
    _, limited = direct_min(sqfree,sq)
    assert limited > forms[0]
    return dict(D=D, p_cut=B, exact_crt=str(forms[0]), integer_decimal=round(float(forms[1]),10),
                integer_fraction_sizes=[forms[1].numerator.bit_length(), forms[1].denominator.bit_length()],
                squarefree_extra=round(float(limited-forms[0]),10), exact_coefficients_checked=D)


def constant(terms=20000):
    def term(j):
        z = (j+1)*(j+2)
        l = (-1)**j/z
        return (2*j+3)*l/(z*(1.-l))
    return fsum(term(j) for j in range(terms))


def sparse(D, ratios=(1,2,3,5,10)):
    """Remove all primes > sqrt(D) by diagonal Schur complements."""
    mu,phi,ps = sieve(D)
    A = array('d', [0.0])
    for k in range(1,D+1):
        A.append(A[-1]+mu[k]**2/phi[k])

    def one(z, p):
        # A_p(z) = A(z) - A_p(z//p)/(p-1).
        v, g = 0., 1.
        while z:
            v += g*A[z]
            g /= 1-p
            z //= p
        return v

    def two(z, p, q):
        v, g = 0., 1.
        while z:
            v += g*one(z,q)
            g /= 1-p
            z //= p
        return v

    def mixed(p,q):
        return (p/(p-1))*(q/(q-1))*two(D//(p*q), p, q)

    small = [1] + [p for p in ps if p*p <= D]
    k = len(small)
    G = [[0.]*k for _ in range(k)]
    G[0][0] = A[D]
    for i, p in enumerate(small[1:],1):
        G[i][0] = -p/(p-1)*one(D//p,p)
        G[i][i] = -p*G[i][0]+p/(p-1)*one(D//(p*p),p)
        for j in range(1,i):
            G[i][j] = mixed(p,small[j])
    c = [1.] + [-1.]*(k-1)
    base = 0.
    pos = k-1
    ans = []
    T = log(D)
    b0 = fsum(log1p(1./n)/A[n] for n in range(1,D))-log(A[D])
    for ratio in sorted(ratios,reverse=True):
        assert D//ratio >= small[-1]
        while pos < len(ps) and ps[pos] <= D//ratio:
            p = ps[pos]
            pos += 1
            cross = [-p/(p-1)*A[D//p]]
            diag = -p*cross[0]
            for j in range(1,k):
                if small[j]*p>D:
                    break
                cross.append(mixed(p,small[j]))
            base += 1./diag
            for i,gi in enumerate(cross):
                h = gi/diag
                c[i] += h
                row = G[i]
                for j in range(i+1):
                    row[j] -= h*cross[j]
        for i in range(k):
            for j in range(i):
                G[j][i] = G[i][j]
        w = solve(G, c)
        value = T*(base+fsum(x*y for x,y in zip(w,c)))
        drop = fsum(log1p(1./n)/A[n] for n in range(1,ratio))
        ans.append(dict(divisor=ratio,constraints=pos+1, cost=round(value,8),
                        asymptotic_drop=round(drop,8),
                        inferred_C=round(value-log(T)-b0+drop,8)))
    ans.reverse()
    for r in ans:
        r['drop'] = round(ans[0]['cost']-r['cost'],8)
    return ans, dict(D=D,dense_size=k,b0_estimate=round(b0,8))


def main():
    out = dict(C=round(constant(),10), exact=[exact(30,15), exact(60,60), exact(84,28)], grid=[])
    for D in (2**10, 2**14, 2**17, 2**20):
        records, meta = sparse(D)
        out['grid'].append(dict(meta, rows=records))
    print(json.dumps(out,sort_keys=True,ensure_ascii=False,indent=2))


if __name__ == '__main__':
    main()
