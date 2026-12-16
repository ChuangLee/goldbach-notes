"""Replay a parity coupling on both pre-existing prime panels. No Gaussian sampling."""
from collections import Counter
import itertools
import json
import math
from pathlib import Path
import sys

from observe import run
from trial import addresses, signs, sieve, three

E = Path(__file__).resolve().parent


def joints():
    worlds = list(itertools.product([-1, 1], repeat=8))
    tables = {
        "independent": worlds,
        "same_first_three": [w for w in worlds if w[:3] == w[4:7]],
        "same_four": [w for w in worlds if w[:4] == w[4:]],
        "same_product": [w for w in worlds if math.prod(w) == 1],
        "opposite_product": [w for w in worlds if math.prod(w) == -1],
    }
    answer = {}
    for name, samples in tables.items():
        first = None
        for k in range(1, 9):
            if any(len({tuple(w[i] for i in S) for w in samples}) != 2**k
                   for S in itertools.combinations(range(8), k)):
                first = k
                break
        for a in [0,4]:
            counts = Counter(w[a:a+4] for w in samples)
            assert len(counts) == 16 and len(set(counts.values())) == 1
        raw = sum(math.prod(w) for w in samples)
        assert raw % len(samples) == 0
        answer[name] = dict(rows=len(samples), first_relation=first,
                            correlation=raw//len(samples))
    # Independently compare every marginal of each deletion of one sign.
    for i in range(8):
        hist = [Counter(w[:i]+w[i+1:] for w in tables[l])
                for l in ["same_product", "opposite_product"]]
        assert hist[0] == hist[1] and len(hist[0]) == 128
    return answer


def replay():
    fixtures = json.loads((E/"trial.json").read_text())
    ops = json.loads((E/"observe.json").read_text())
    assert all(run(ops[n]["spec"])["visible"] == answer for n, answer in
               [("link_seven",False),("link_eight",True),
                ("same_pilot",True),("fresh_pilot",False)])
    tables = joints()
    cases = {}
    primes = sieve(1 << 21)
    for name, obj in fixtures.items():
        N = obj["N"]
        first, rows = addresses(N.bit_length()-1, obj["slope"], primes)
        xs = [p*u*v*w for u,v,w in rows for p in first]
        # Coefficients only involve observed arithmetic cells. The common factors
        # L^2 / N^2 have been omitted from the cross moment.
        xscores = [(signs(x)[1] * int(bool(three(N-x,primes))),
                    int(math.gcd(N-x,15)==1)) for x in xs]
        m = sum(a for a,b in xscores)
        b = sum(b for a,b in xscores)
        assert m == obj["probes"]["actual"]["twists"][1] and b
        pair_total = sum(a*d for a,_ in xscores for _,d in xscores)
        assert pair_total == m*b
        cases[name] = dict(N=N, cells=len(xs), signed=m, reference=b,
                           cross={k:pair_total*r["correlation"] for k,r in tables.items()})
    return dict(couplings=tables,scale="multiply by (log N/N)^2",panels=cases)


if __name__ == "__main__":
    answer = replay()
    if sys.argv[1:] == ["--check"]:
        assert answer == json.loads((E/"link.json").read_text())
        print("ok", len(answer["couplings"]), "couplings")
    else:
        print(json.dumps(answer,indent=2))
