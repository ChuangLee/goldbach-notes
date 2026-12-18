"""Stationary ternary blocks. Enumerate word weights before evaluating any traces."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
import json

ABC = range(3)
EDGES = ((0, 1), (1, 2), (2, 0))
# A term (c,i,j,k) adds c*T(w_i,w_j,w_k) to the raw weight.
BASE = [(2, 0, 2, 3), (-1, 0, 1, 3)]
CASES = {
    "four": (4, 12, BASE),
    "five": (5, 21, [(9, 0, 3, 4), (-9, 0, 2, 4), (2, 0, 1, 4)]),
    "seam": (8, 12, BASE + [(2, 4, 6, 7), (-1, 4, 5, 7), (-4, 0, 3, 4)]),
}
TESTS = ((F(1, 4), F(1, 4)), (F(1, 2), F(1, 2)), (F(9, 10), F(9, 10)),
         (F(1, 3), F(2, 3)))


def distribution(length, base, terms):
    weights = {}
    for w in product(ABC, repeat=length):
        weights[w] = base + sum(c*(0, -1, 1)[(w[i]+w[j]+w[k]) % 3]
                                for c, i, j, k in terms)
    assert min(weights.values()) >= 0 and sum(weights.values()) == base*3**length
    return weights


def marginal(weights, positions):
    prob = Counter()
    for w, count in weights.items():
        prob[tuple(w[i] for i in positions)] += count
    norm = sum(prob.values())
    return {w: F(count, norm) for w, count in prob.items()}


def window(weights, length, k=4):
    # Integrate over starting phase, including every straddling window.
    prob = Counter()
    for start in range(length):
        end = min(length, start+k)
        first = marginal(weights, range(start, end))
        second = marginal(weights, range(start+k-end))
        for u, a in first.items():
            for v, b in second.items():
                prob[u+v] += a*b/length
    assert sum(prob.values()) == 1
    return prob


def directed(weights, length):
    counts = {edge: Counter() for edge in EDGES}
    for w, mass in weights.items():
        for t, j in enumerate(w):
            for v in range(1, t+1):
                if w[t-v] != j:
                    continue
                for u in range(1, t+1):
                    i = w[t-u]
                    if i != j:
                        sign = 1 if (i, j) in counts else -1
                        edge = (i, j) if sign == 1 else (j, i)
                        counts[edge][u, v] += sign*mass
    norm = sum(weights.values())*length
    polys = [{k: F(v, norm) for k, v in row.items() if v} for row in counts.values()]
    assert polys[0] == polys[1] == polys[2]
    return polys[0]


def predict(length, base, terms, backwards):
    p = Counter()
    for c, i, j, k in terms:
        u, v = k-i, (j-i if backwards else k-j)
        for key in ((u, v), (v, u)):
            p[key] += F(2*c, 27*length*base)
    return {k: n for k, n in p.items() if n}


def evaluate(p, a, b):
    return sum(v*a**u*b**t for (u, t), v in p.items())


def check():
    results, tables = {}, {}
    for name, (length, base, terms) in CASES.items():
        weights = distribution(length, base, terms)
        for i, j in combinations(range(length), 2):
            assert marginal(weights, (i, j)) == {ij: F(1, 9) for ij in product(ABC, repeat=2)}
        f = directed(weights, length)
        rev = directed({w[::-1]: n for w, n in weights.items()}, length)
        flip = directed({tuple(2-i for i in w): n for w, n in weights.items()}, length)
        assert f == predict(length, base, terms, False)
        assert rev == predict(length, base, terms, True)
        assert flip == {k: -n for k, n in f.items()}
        tables[name] = window(weights, length)
        results[name] = dict(length=length, terms=terms, weight_base=base,
                             words=len(weights), masses=sum(weights.values()),
                             min_weight=min(weights.values()),
                             forward=[[s,t,str(n)] for (s,t),n in sorted(f.items())],
                             rewind=[[s,t,str(n)] for (s,t),n in sorted(rev.items())],
                             values=[dict(a=str(a), b=str(b), forward=str(evaluate(f,a,b)),
                                          rewind=str(evaluate(rev,a,b))) for a,b in TESTS])
    assert tables["four"] == tables["seam"]
    assert F(results["four"]["values"][2]["forward"]) > 0 > F(results["seam"]["values"][2]["forward"])
    assert [F(v["rewind"]) > 0 for v in results["five"]["values"][:3]] == [True, False, True]
    return dict(cases=results, common_four_window={
        ''.join("XYZ"[i] for i in w): str(p) for w, p in sorted(tables["four"].items())})


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
