"""Reproducible exact queries, controls and new integer panels. No dependencies."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
from random import Random
import json

from radii import infer, verify, value, extremal

HERE = Path(__file__).resolve().parent
RADII = [F(1,4), F(4), F(16), F(64), F(256)]
# Query cost is for these upper bounds. No data at z=1, or on the real axis.
PHASES = [(F(a,5), F(b,5)) for a,b in [(-4,3),(-3,4),(0,5),(3,4),(4,3)]]
GRID = 32


def modulus_sq(p, x, y):
    a, b = F(0), F(0)
    for t in reversed(p):
        a, b = a*x - b*y + t, a*y + b*x
    return a*a+b*b


def blinded(p, centre, radii):
    data = []
    for r in radii:
        best = min(modulus_sq(p, centre+r*x, r*y) for x,y in PHASES)
        scaled = best * (GRID**2)
        k = isqrt(int(scaled))
        data.append([str(r), str(F(k + (k*k < scaled), GRID))])
    return data


def decide(degree, caps, centre):
    out = infer(degree, caps)
    assert verify(degree, caps, out)
    bound = value(list(map(F, out["coeff"])), abs(1-centre))
    return dict(caps=caps, basis=out["radii"], coeff=out["coeff"],
                upper=str(bound), positive=bound<1)


def sample(p, radii):
    out = {}
    for centre in (0,1):
        table = blinded(p, centre, radii)
        decision = decide(len(p)-1, table, centre)
        assert abs(sum(p)) <= F(decision["upper"])
        out[str(centre)] = decision
    return out


def sieve(n):
    a = bytearray(b'\1')*(n+1)
    a[:2] = b'\0\0'
    for p in range(2, isqrt(n)+1):
        if a[p]:
            a[p*p::p] = b'\0'*((n-p*p)//p+1)
    return a


def panel(N, drop=False):
    """Read p primality and divisibility only up to sqrt N during construction.
    Audit n=N-p primality separately. A synthetic deletion is only an audit control.
    """
    assert N >= 10 and not N%2
    prime = sieve(N)
    lo, hi = (N+2)//3, (2*N)//3
    cuts = [2,4,6,8]
    nbin = len(cuts)-1
    status = bytearray([nbin])*(hi-lo+1)
    for q in range(2, isqrt(N)+1):
        if not prime[q]:
            continue
        k = next((i for i,u in enumerate(cuts[1:]) if q**u > N), -1)
        for m in range(((lo+q-1)//q)*q, hi+1, q):
            if status[m-lo]==nbin:
                status[m-lo] = (k if k >= 0 else nbin+1)
    H = sum(prime[lo:hi+1])
    label = bytearray(prime[lo:hi+1][::-1])
    assert len(label)==len(status)
    if drop:
        displaced = 0
        for i in range(len(label)):
            if label[i] and prime[lo+i]:
                label[i] = 0
                displaced += 1
        if drop == "swap":
            for i,k in enumerate(status):
                if k < nbin and not label[i] and displaced:
                    label[i] = 1
                    displaced -= 1
            if displaced:
                raise ValueError('too few composite addresses in the rough pool')
    B = [status.count(i) for i in range(nbin)]
    Y = len(status)-status.count(nbin+1)
    A = [0]*nbin
    X = 0
    for i,hit in enumerate(label):
        if hit:
            k = status[i]
            if k <= nbin:
                X += 1
                if k < nbin:
                    A[k] += 1
    assert X and Y and H
    p = [F(Y*a-X*b,X*H) for a,b in zip(A,B)]
    obs = sample(p, RADII[:nbin+1])
    # Held-out audit with actual two-prime labels, and with the same raw counts.
    truth = sum(label[i]*prime[lo+i] for i in range(len(label)))
    assert truth == X-sum(A) and H == Y-sum(B)
    assert 1-sum(p) == F(truth*Y, H*X)
    if drop:
        assert sum(p)==1 and not any(d["positive"] for d in obs.values())
    kind = "move_within_pool" if drop == "swap" else "all_PP_removed" if drop else "actual"
    return dict(N=N, kind=kind,
                cuts=cuts, X=X,Y=Y,H=H,A=A,B=B, observation=obs,
                audit=dict(pairs=truth, same_input=X-sum(A), coeff=list(map(str,p)),
                           deviation=str(sum(p)), absolute=str(sum(map(abs,p)))))


def controls():
    # Same unsigned distribution about zero, sharp separation about 1.
    p = [F(9,10),F(1,10)]
    q = [p[0],-p[1]]
    a, b = sample(p, RADII[:3]), sample(q, RADII[:3])
    assert a["0"]==b["0"] and not a['1']['positive'] and b['1']['positive']
    # A degree-two extension that was not used in the choice of phases.
    x, y = p+[F(0)], q+[F(0)]
    return dict(plus=a, minus=b, transfer=[sample(x,RADII),sample(y,RADII)],
                target=["0","1/5"])


def certificate_tests():
    rng = Random(109)
    for n in range(5):
        for _ in range(16):
            rows = [[x,rng.randrange(13)] for x in rng.sample(range(1,35),n+4)]
            rows.append([rows[0][0], rows[0][1]+3])
            cert = infer(n, rows)
            assert verify(n, rows, cert)
            a = list(map(F,cert["coeff"]))
            # Every other interpolant from the unduplicated rows is an upper bound.
            for subset in combinations(sorted([(F(x),F(y)) for x,y in rows[:-1]]), n+1):
                assert all(x<=y for x,y in zip(a,extremal(subset)))
            assert not verify(n, rows, dict(cert,coeff=[str(a[0]+1)]+cert['coeff'][1:]))
            assert verify(n,rows[:n],infer(n,rows[:n]))
    return dict(generated=80, corrupt_rejected=80, insufficient=80)


def write(name, obj):
    (HERE/(name+'.json')).write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')


def main():
    write("checks", certificate_tests())
    write("pair", controls())
    panels = dict(trial=[panel(n) for n in (2**18, 510510)],
                  transfer=[panel(n) for n in (2**21+2, 3000030)],
                  synthetic=[panel(n,True) for n in (2**18, 2**21+2)])
    write("integers",panels)
    for phase,group in panels.items():
        for t in group:
            a=t["audit"]
            print(phase, t['N'], a['pairs'],
                  *[round(float(F(v)),4) for v in [a['deviation'],a['absolute']]+
                    [obs['upper'] for obs in t['observation'].values()]])


if __name__ == "__main__":
    main()
