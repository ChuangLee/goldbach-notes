"""One N -> propagation, survival beyond central pairs, a rational motion and its descent."""
from math import log,ceil,gcd
from collections import Counter
from motion import rows, pins, match, diagram, primes
from escape import flood
import json,sys


def probe(n):
    assert n >= 10 and n % 2 == 0
    j = ceil(10*log(log(n)))
    pairs = match(n,"sum")
    depths = flood(n,pairs)
    parts = list(diagram(n,pairs))
    good = [v for v,d in parts if not d]
    hist = Counter(depths)
    result = dict(N=n, J=j, U_J=sum(v for i,v in hist.items() if i<0 or i>j),
                  U_infty=hist[-1], V=sum(len(v) for v in good),
                  b=len(parts), r=len(good), black=[hist[i] for i in range(max(hist)+1)])
    # Prefer a nontrivial orbit and clear the denominators.
    if good:
        v = max(good,key=len)
        scale = 1
        for x in v.values():
            scale = scale*x.denominator//gcd(scale,x.denominator)
        D = {k:int(scale*x) for k,x in sorted(v.items())}
        assert all(D.get(k,0)==0 for k in pins(n))
        assert all(D.get(x,0)+D.get(y,0)==0 for x,y in pairs)
        assert all(D.get(z,0)==a*D.get(b,0) for a,b,z in rows(n))
        x = min(D,key=lambda a: abs(D[a]))
        result["witness"] = D
        result["pair"] = sorted([x,n-x])
    # Independent labels only after the witness and the pair have been selected.
    P = primes(n)
    pairs0 = [(x,y) for x,y in pairs if x != y and x in P and y in P]
    if good:
        assert tuple(result["pair"]) in pairs0
    assert result["V"] <= result["U_infty"] <= result["U_J"]
    result["audit"] = dict(g_distinct=len(pairs0),central=sum(3*x>n for x,y in pairs0))
    return result


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        print(json.dumps(probe(int(arg)),separators=(",",":")))
