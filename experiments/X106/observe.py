"""Synthesize joint observations with hidden sign flips or unknown attenuation."""
from __future__ import annotations

import argparse
from fractions import Fraction
from functools import reduce
from itertools import combinations
import json
from math import gcd, lcm, prod
from operator import xor
from pathlib import Path
from random import Random
import sys


def members(w):
    return [i for i in range(w.bit_length()) if w >> i & 1]


def mask(indices):
    return reduce(xor, (1 << i for i in indices), 0)


def eliminate(w, data, basis):
    for pivot in sorted(basis, reverse=True):
        if w >> pivot & 1:
            w ^= basis[pivot][0]
            data ^= basis[pivot][1]
    return w, data


def signs(spec):
    """Coordinates are active (nonzero). The signs of known coordinates may be used."""
    b = spec["columns"]
    n = len(b)
    assert all(isinstance(x, int) and x >= 0 for x in b)
    assert all(0 <= i < n for i in spec.get("known", []) + spec["target"])
    limit = spec.get("degree", max(n, 4))
    if limit < 4:
        raise ValueError("unknown covariance model uses degree >= 4")
    target = mask(spec["target"])
    basis, laws = {}, []

    def register(w, opname, order, probes):
        rem, data = eliminate(w, 1 << len(laws), basis)
        if rem:
            basis[rem.bit_length()-1] = (rem, data)
            laws.append(dict(take=members(w), via=opname, order=order, indices=probes))

    for j in spec.get("known", []):
        register(1 << j, "known", 0, [j])
    packets = spec["packets"]
    for mode, active in packets:
        assert mode in ("cos", "phase")
        assert len(set(active)) == len(active) and all(0 <= j < n for j in active)
    for k in range(1, min(limit, n)+1):
        for j, (mode, active) in enumerate(packets):
            if mode == "cos" and k % 2:
                continue
            for inds in combinations(active, k):
                w = mask(inds)
                if eliminate(w, 0, basis)[0] == 0:
                    continue
                if reduce(xor, (b[i] for i in inds), 0):
                    continue
                # A non-minimal relation would already be spanned by proper ones.
                probes = list(inds) if k != 2 else [inds[0]]*3+[inds[1]]
                register(w, j, len(probes), probes)
    rem, witness = eliminate(target, 0, basis)
    result = dict(rank=len(basis), basis=laws, visible=not rem)
    if not rem:
        result["assemble"] = members(witness)
    else:
        # A dual assignment annihilating every available word, not the target.
        flip = 1 << (rem.bit_length()-1)
        for pivot in sorted(basis):
            if (basis[pivot][0] & flip).bit_count() % 2:
                flip |= 1 << pivot
        assert (target & flip).bit_count() % 2 == 1
        assert all((flip & w).bit_count() % 2 == 0 for w, _ in basis.values())
        result["flip"] = members(flip)
    return result


def scalar(spec):
    """Integer representatives of a rational nullspace basis. No logarithms of data."""
    freq = spec["frequencies"]
    assert len(set(freq)) == len(freq) and all(isinstance(x, int) and x > 0 for x in freq)
    cols = [[Fraction(x)**k for k in spec["nuisance"]] for x in freq]
    basis, laws = {}, []
    for i, v in enumerate(cols):
        w = [Fraction(j == i) for j in range(len(freq))]
        for k in sorted(basis):
            if v[k]:
                col, weights = basis[k]
                w = [a-v[k]*b for a, b in zip(w, weights)]
                v = [a-v[k]*b for a, b in zip(v, col)]
        if any(v):
            j = next(j for j,x in enumerate(v) if x)
            basis[j] = ([x/v[j] for x in v], [x/v[j] for x in w])
            continue
        mult = lcm(*(x.denominator for x in w))
        z = [int(x*mult) for x in w]
        div = gcd(*z)
        z = [x//div for x in z]
        moment = lambda a: sum(x*y**a for x,y in zip(z,freq))
        assert all(not moment(a) for a in spec["nuisance"])
        first = next(a for a in range(2, 2*len(freq)+1, 2) if moment(a))
        laws.append(dict(weights=z, first_even=first, power_sum=moment(first),
                         copies=[sum(x for x in z if x > 0), -sum(x for x in z if x < 0)]))
    return dict(rank=len(basis), laws=laws)


def run(spec):
    return scalar(spec) if "frequencies" in spec else signs(spec)


def oracle(spec, result):
    """Independent finite character averages, with zero noise (or same added Gaussian)."""
    cols = spec["columns"]
    n = len(cols)
    degree = spec.get("degree", max(n, 4))
    width = max(cols).bit_length()
    outcomes = [[(-1)**((v & j).bit_count()) for v in cols] for j in range(1 << width)]
    moments = {1 << j for j in spec.get("known", [])}
    for mode, inds in spec["packets"]:
        for k in range(1, min(degree, len(inds))+1):
            if mode == "cos" and k % 2:
                continue
            for ix in combinations(inds, k):
                if sum(prod(row[j] for j in ix) for row in outcomes):
                    moments.add(mask(ix))
    blind = [v for v in range(1 << n) if all(not ((w & v).bit_count() & 1) for w in moments)]
    assert len(blind) == 1 << (n-result["rank"])
    if result["visible"]:
        assert mask(spec["target"]) == reduce(xor, (mask(result["basis"][j]["take"])
                                                    for j in result["assemble"]), 0)
    else:
        assert mask(result["flip"]) in blind
    return len(blind)


def cases():
    tri = [1,2,3]
    one = [0,1,2]
    six = list(range(6))
    dual = tri + [4,8,12]
    known = dict(columns=[1,1], packets=[["cos",[0,1]]], target=[0], known=[1])
    specs = {
        "triangle_cos":dict(columns=tri, packets=[["cos",one]],target=one),
        "triangle_phase":dict(columns=tri, packets=[["phase",one]],target=one),
        "separate":dict(columns=dual,packets=[["cos",one],["cos",six[3:]]],target=six),
        "together_four":dict(columns=dual,packets=[["cos",six]],degree=4,target=six),
        "together_six":dict(columns=dual,packets=[["cos",six]],degree=6,target=six),
        "one_triangle_of_two":dict(columns=dual,packets=[["cos",six]],target=one),
        "same_pilot":known,
        "fresh_pilot":dict(known, columns=[1,2]),
        "two_marginals":dict(known, packets=[["cos",[0]],["cos",[1]]]),
        "link_seven":dict(columns=[1,2,4,8,16,32,64,127],
                          packets=[["cos",list(range(8))]],degree=7,target=list(range(8))),
        "link_eight":dict(columns=[1,2,4,8,16,32,64,127],
                          packets=[["cos",list(range(8))]],degree=8,target=list(range(8))),
        "heat":dict(frequencies=[1,2],nuisance=[2]),
        "added_cauchy":dict(frequencies=[1,2],nuisance=[2,1]),
        "third_frequency":dict(frequencies=[1,2,3],nuisance=[2,1]),
    }
    out = {}
    for k, spec in specs.items():
        result = run(spec)
        if "columns" in spec:
            result["blind_flips"] = oracle(spec, result)
        out[k] = dict(spec=spec,result=result)
    assert {k for k,r in out.items() if r["result"].get("visible")} == {
        "triangle_phase","together_six","same_pilot","link_eight"}
    assert not out["added_cauchy"]["result"]["laws"]
    assert out["third_frequency"]["result"]["laws"][0]["weights"] == [3,-3,1]
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", nargs="?", help="a JSON specification or - for stdin")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        expected = json.loads(Path(__file__).with_name("observe.json").read_text())
        assert expected == cases()
        rng = Random(106)
        for _ in range(96):
            n = rng.randrange(1,9)
            def subset():
                return rng.sample(range(n),rng.randrange(n+1))
            spec = dict(columns=[rng.randrange(8) for _ in range(n)],
                        packets=[[rng.choice(["cos","phase"]),subset()]
                                 for _ in range(1+rng.randrange(3))],
                        degree=rng.randrange(4,9),
                        known=subset() if rng.randrange(3)==0 else [],target=subset())
            oracle(spec, signs(spec))
        print("ok", len(expected), "observations and 96 independent checks")
    elif args.input:
        spec = json.loads(sys.stdin.read() if args.input == "-" else Path(args.input).read_text())
        print(json.dumps(run(spec), ensure_ascii=False))
    else:
        print(json.dumps(cases(), indent=2))


if __name__ == "__main__":
    main()
