"""Reproduce the two complete histograms and a sharp integer cut. Standard library."""
from collections import Counter
from functools import lru_cache
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path


def sieve(n):
    p = bytearray([1])*(n+1)
    p[0] = p[1] = 0
    rough = bytearray([1])*(n+1)
    for q in range(2, isqrt(n)+1):
        if p[q]:
            p[q*q::q] = bytes(len(p[q*q::q]))
            if q**5 <= n:
                rough[::q] = bytes(len(rough[::q]))
    return p, rough


def sets(n):
    """B and V are read separately. Use row intersection only for the final audit."""
    assert n % 2 == 0 and n >= 65528
    p, rough = sieve(n)
    start, h = n//4, n//32
    U = [x for x in range(start, start+h) if rough[x] and rough[n-x]]
    V = [x for x in U if not p[x]]
    B = [x for x in U if p[n-x]]
    return U, V, B, p


def strides(n, k):
    first = (n//32+1)//2*2
    return list(range(first, first+2*k, 2))


def legal(n, W):
    start, h = n//4, n//32
    return all(w % 2 == 0 and w >= h and start-5*w >= 2
               and start+h+5*w <= n//2 for w in W)


def score(p, x, w):
    return sum((6-j)*(p[x-j*w]+p[x+j*w]) for j in range(1, 6))


def table(n, W):
    U, V, B, p = sets(n)
    assert legal(n, W)
    return U, V, B, {x: tuple(score(p, x, w) for w in W) for x in U}


def gram(rows, f):
    col = list(zip(*[(1,)+f[x] for x in rows]))
    return [[sum(a*b for a,b in zip(r,s)) for s in col] for r in col]


def subtract(X, Y):
    return [[v-w for v,w in zip(r,s)] for r,s in zip(X,Y)]


def inertia(M):
    """Symmetric fraction-free elimination. Return positive, negative, zero, determinant."""
    A = [list(map(int,r)) for r in M]
    n = len(A)
    prev = 1
    pos = neg = 0
    for i in range(n):
        if A[i][i] == 0:
            j = next((s for s in range(i+1,n) if A[s][s]), None)
            if j is not None:
                A[i],A[j] = A[j],A[i]
                for row in A:
                    row[i], row[j] = row[j], row[i]
            else:
                nz = next(((r,s) for r in range(i,n) for s in range(r+1,n) if A[r][s]), None)
                if nz is None:
                    return (pos,neg,n-i,0)
                r,s = nz
                A[i],A[r] = A[r],A[i]
                for row in A:
                    row[i], row[r] = row[r], row[i]
                # Congruence e_i -> e_i + e_s, with zero diagonals.
                for j in range(i,n):
                    A[i][j] += A[s][j]
                for j in range(i,n):
                    A[j][i] += A[j][s]
        pivot = A[i][i]
        if pivot*prev > 0:
            pos += 1
        else:
            neg += 1
        for j in range(i+1,n):
            for l in range(j,n):
                q,r = divmod(A[j][l]*pivot-A[i][j]*A[i][l],prev)
                assert r == 0
                A[j][l] = A[l][j] = q
        prev = pivot
    return (pos,neg,0,prev)


def hist(rows, f):
    return [Counter(f[x][i] for x in rows) for i in range(2)]


def mixed(rows, f):
    return sum(prod(f[x]) for x in rows)


def dual(U, V, f, need, d):
    # Lower bound on mixed cost + penalty times the number outside V.
    u, v = d['u'], d['v']
    r = {x: i*j + d['cost']*(x not in V) - u[i] - v[j] for x,(i,j) in f.items()}
    constant = sum(cnt[i]*w[i] for cnt,w in zip(need,[u,v]) for i in cnt)
    return constant + sum(min(0,r[x]) for x in U), r


def reachable(U, V, f, need, r, budget, hits):
    """Every exact optimum pays |r| for each deviation from the sign cut.
    Enumerate the low-slack rows by first label, keeping column capacities."""
    assert budget >= 0
    fixed = [x for x in U if r[x] < -budget]
    hits -= len(set(fixed)-V)
    fixed_hist = hist(fixed, f)
    options = []
    for i in sorted({a for a,_ in f.values()}):
        choices = [x for x in U if f[x][0] == i and abs(r[x]) <= budget]
        need_i = need[0][i]-fixed_hist[0][i]
        if not 0 <= need_i <= len(choices):
            return 0
        group = set()
        for S in combinations(choices, need_i):
            cost = sum(abs(r[x]) for x in choices if (x in S) != (r[x]<0))
            if cost <= budget:
                group.add((cost,len(set(S)-V),tuple(sorted(f[x][1] for x in S))))
        options.append(sorted(group))
    options.sort(key=len)
    cols = tuple(need[1][j]-fixed_hist[1][j] for j in range(1+max(t[1] for t in f.values())))

    @lru_cache(None)
    def count(i, left, g, capacity):
        if left < 0 or g < 0 or min(capacity) < 0:
            return 0
        if i == len(options):
            return int(left == g == 0 and not any(capacity))
        total = 0
        for cost, nh, values in options[i]:
            c = list(capacity)
            for j in values:
                c[j] -= 1
            total += count(i+1, left-cost, g-nh, tuple(c))
        return total
    return count(0, budget, hits, cols)


def sharp():
    w = json.loads(Path(__file__).with_name('witness.json').read_text())
    U, V, B, f = table(w['N'],w['W'])
    V = set(V)
    need = hist(B,f)
    holes = set(w['leave_out_from_V'])
    fake = V-holes
    four = set(w['four_in_U'])
    assert holes <= V and four <= set(U)
    assert hist(fake,f) == hist(four,f) == need
    target = mixed(B,f)
    assert mixed(four,f) == target and len(four-V) == 4
    C, Q = gram(V,f), gram(B,f)
    M = subtract(C,Q)
    a,b,c = w['square']
    square = lambda rows: sum((a+b*f[x][0]+c*f[x][1])**2 for x in rows)
    assert square(V) < square(B)
    hv = hist(V,f)
    hx, hy = [sorted((v-u).elements()) for v,u in zip(hv,need)]
    top = sum(i*j for i,j in zip(hx,hy))
    assert top < M[1][2]
    cut,_ = dual(U,V,f,need,w['dual'][0])
    assert mixed(fake,f) == cut > target
    d = w['dual'][1]
    lower,r = dual(U,V,f,need,d)
    assert target+2*d['cost'] < lower
    budget = target+3*d['cost']-lower
    assert reachable(U,V,f,need,r,budget,3) == 0
    assert sum(abs(r[x]) for x in U if (x in four) != (r[x]<0)) == budget+d['cost']
    return dict(N=w['N'], W=w['W'], sizes=[len(U),len(V),len(B)], gram_V=C, gram_B=Q,
                difference=M, inertia=inertia(M), square=[square(V),square(B)],
                hist_B=[dict(sorted(r.items())) for r in need], sorted_max=top,
                needed=M[1][2], fake_min=cut, observed=target, dual_min=lower,
                slack_for_3=budget, integer_min=4, actual=len(set(B)-V))


def minimal():
    n = 65542
    W = strides(n,8)
    U,V,B,f = table(n,W)
    M = subtract(gram(V,f), gram(B,f))
    cuts = []
    for i in range(len(M)):
        S = [row[:i]+row[i+1:] for j,row in enumerate(M) if i!=j]
        p,q,z,det = inertia(S)
        assert p == 8
        cuts.append(det)
    assert inertia(M)[1] == 1
    return dict(N=n,W=W,difference=M,inertia=inertia(M),deleted_determinants=cuts)


def nearby():
    n = 65542
    U,V,B,p = sets(n)
    W = [12,18]
    f = {x: tuple(score(p,x,w) for w in W) for x in U}
    t = len(V)-len(B)
    holes,need = [],[]
    for j in (0,1):
        diff = sum(f[x][j] for x in V)-sum(f[x][j] for x in B)
        need.append(diff)
        ways = [dict() for _ in range(t+1)]
        ways[0][0] = []
        for x in V:
            for k in range(t,0,-1):
                for u,prior in ways[k-1].items():
                    if u+f[x][j] <= diff:
                        ways[k].setdefault(u+f[x][j],prior+[x])
        chosen = ways[t][diff]
        assert len(set(chosen)) == t and sum(f[x][j] for x in chosen) == diff
        holes.append(chosen)
    top = sum(sorted(sum(f[x]) for x in V)[-t:])
    assert sum(need)-top==13
    return dict(N=n,W=W,holes=holes,need=need,top=top)


if __name__ == '__main__':
    print(json.dumps(dict(nearby=nearby(),transport=sharp(),minimal=minimal()),indent=2))
