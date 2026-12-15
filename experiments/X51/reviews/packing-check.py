"""X51. Read-only replay with --check. No project imports or external tables."""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import comb, cos, isqrt, log, pi, prod, tan
from pathlib import Path

DEST = Path(__file__).with_suffix('.json')
N0 = 490854
SEED = 1155000


def sieve(M):
    v = bytearray([1])*(M+1)
    v[0] = v[1] = 0
    for j in range(2, isqrt(M)+1):
        if v[j]:
            v[j*j::j] = bytes((M-j*j)//j+1)
    return v


def split(n):
    out = []
    for j in range(2, isqrt(n)+1):
        if j*j > n:
            break
        while n%j == 0:
            out.append(j)
            n //= j
    return out + ([n] if n>1 else [])


def source(v):
    # Search by three distinct primes. No claim of least N.
    for a,b,c in combinations([i for i in range(3,100) if v[i]],3):
        t = a*b*c
        pairs = ((a,b),(b,c),(a,c))
        lo = max([4*t//3+1]+[4*x*x*y//3+1 for x,y in pairs])
        hi = min([3*t//2,a**4-1,len(v)-1]+[3*x*y*y//2 for x,y in pairs])
        for N in range(lo+lo%2,hi+1,2):
            def ok(n):
                return 2*N<=3*n and 4*n<3*N and v[N-n]
            if not ok(t):
                continue
            doubles = [next((n for n in (x*x*y,x*y*y) if ok(n)),None) for x,y in pairs]
            if None in doubles:
                continue
            def single(q):
                if ok(q**3):
                    return q**3
                L = max(isqrt(N)+1, (2*N+3*q-1)//(3*q))
                U = (3*N+4*q-1)//(4*q)
                return next((q*j for j in range(L,U) if v[j] and ok(q*j)),None)
            singles = [single(q) for q in (a,b,c,1)]
            if None not in singles:
                return N, (a,b,c), [[t]+singles[:3],doubles+singles[3:]]
    raise AssertionError('no example')


def direct(N, bags):
    tables,rows = [],[]
    for i,B in enumerate(bags):
        M = Counter()
        for n in B:
            p = N-n
            assert N%2 == 0 and 4*p>N and 3*p<=N and split(p)==[p]
            labels = [d for d in range(1,isqrt(N)+1) if n%d==0]
            # All ordered pairs including the unit and repeated labels.
            M.update((a,b) for a in labels for b in labels)
            rows.append(dict(side=i,n=n,p=p,factors=split(n),short=labels))
        tables.append(M)
    assert tables[0]==tables[1]
    truth = [sum(len(split(n))==1 for n in B) for B in bags]
    assert truth==[0,1] and len(set(sum(bags,[])))==8
    return dict(N=N,rows=rows,prime_counts=truth,ordered_per_side=isqrt(N)**2,
                nonzero=[[a,b,c] for (a,b),c in sorted(tables[0].items())])


# Values B_j(1) via (1-exp(-t))G(t)=t.
def moments(n):
    b = [Q(1)]
    while len(b)<=n:
        m = len(b)
        b.append(sum((-1)**(m+1-j)*comb(m+1,j)*b[j] for j in range(m))/(m+1))
    return b


B = moments(36)


def linear(i,j):
    return sum((-1)**r*comb(j,r)*B[i+r] for r in range(j+1))


def conditioning():
    for k in range(1,len(B)):
        assert linear(0,k)==B[k]
        if k>=3 and k%2:
            assert B[k]==0
    return [dict(k=2*m,balanced=str(comb(2*m,m)*linear(m,m))) for m in (1,2,3,4,6,8,10,12,15,18)]


def subsets(R):
    for i in range(len(R)+1):
        yield from combinations(R,i)


def audit(N,v):
    # Each A_d for d=de', (d/e',e')=1, is counted once per row.
    S = isqrt(N)
    H = log(N)
    a = lambda q: (1+1j*tan(pi*log(q)/(2*H)))/2
    exact,phase = {},{}
    all_rows,square_rows = Counter(),Counter()
    aggregate,bad = Counter(),Counter()
    total = 0.
    top = dict(raw=0.,collapsed=0.,bound_ratio=0.)
    for n in range((2*N+2)//3,(3*N+3)//4):
        if not v[N-n]:
            continue
        factors = split(n)
        R = sorted(set(q for q in factors if q<=S))
        k = len(R)
        sq = len(set(factors)) == len(factors)
        truth = int(len(factors)==1)
        assert truth==int(k==0)
        small = {prod(T):T for T in subsets(R) if prod(T)<=S}
        f = sum((-1)**len(T) for T in small.values())
        # Build the observable linear forms from their pair coefficients.
        coeff,weight = Counter(),Counter()
        for d,D in small.items():
            for e,E in small.items():
                if not set(D).isdisjoint(E):
                    continue
                sign = (-1)**(len(D)+len(E))
                coeff[d*e] += sign*linear(len(D),len(E))
                z = sign*prod(a(q) for q in D)*prod(1-a(q) for q in E)
                top['raw'] = max(top['raw'],abs(z))
                weight[d*e] += z
        packable = n in coeff
        for d in coeff:
            # Remove visible squarefree full rows by their own A_n.
            value = coeff[d] - (sum(coeff.values()) if d==n else 0)
            assert exact.setdefault(d,value)==value
            assert abs(phase.setdefault(d,weight[d])-weight[d])<1e-11
            top['collapsed'] = max(top['collapsed'],abs(weight[d]))
            assert abs(weight[d])<=2+1e-11
            all_rows[d] += 1
            square_rows[d] += int(sq)
        got = sum(exact[d] for d in coeff)
        if sq:
            assert got==truth,(n,factors,R,f,packable,got,truth,coeff)
            if k>0 and f!=0 and not packable:
                assert k>=3 and k%2
                aggregate['odd_hidden_'+str(k)] += 1
        elif got!=truth:
            assert k>=2 and k%2==0 and f!=0
            bad[str(k)] += 1
        raw = sum(weight.values())
        closed = 1 if not k else f*(prod(a(q) for q in R)+prod(1-a(q) for q in R))
        assert abs(raw-closed)<1e-10 and abs(raw.imag)<1e-10
        total += abs(raw-truth)
        if k>0:
            assert abs(f)<=comb(k-1,(k-1)//2)
            if f!=0:
                bound = pi*log(N/prod(R))/H*2**(1-k)*abs(f)
                top['bound_ratio'] = max(top['bound_ratio'],abs(raw)/bound)
                assert abs(raw)<=bound+1e-10
        aggregate['rows'] += 1
        aggregate['squarefree'] += int(sq)
        aggregate['primes'] += truth
        aggregate['visible_full'] += int(packable)
    est = sum(exact[d]*y for d,y in square_rows.items())
    assert est==aggregate['primes']
    z = sum(phase[d]*y for d,y in all_rows.items())
    assert abs(z.imag)<1e-8 and abs(z.real-aggregate['primes'])<=total+1e-8
    return dict(N=N,count=dict(aggregate),observed_coordinates=len(all_rows),
                bernoulli_squarefree=str(est),bernoulli_all=str(sum(exact[d]*y for d,y in all_rows.items())),
                bernoulli_bad_rows_by_k=dict(bad),phase_all=round(z.real,7),
                phase_total_absolute_leakage=round(total,7),maxima={k:round(x,7) for k,x in top.items()})


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    v=sieve(SEED)
    N,abc,bags=source(v)
    assert N==N0 and abc==(67,71,73)
    data=dict(trade=direct(N,bags),conditioning=conditioning(),audit=[audit(m,v) for m in (N,SEED)])
    payload=json.dumps(data,indent=2,sort_keys=True)+'\n'
    if args.check:
        assert DEST.read_text()==payload
    else:
        DEST.write_text(payload)
    print(json.dumps(data,sort_keys=True))


if __name__=='__main__':
    main()
