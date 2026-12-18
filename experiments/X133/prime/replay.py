"""Finite tests for X133/prime.  Python 3.10+, standard library only."""
from array import array
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import isqrt, prod
from pathlib import Path
import sys


def root8(n):
    return isqrt(isqrt(isqrt(n)))


def largest_factors(n):
    out = array("I", [0]) * (n + 1)
    for p in range(2, n + 1):
        if out[p] == 0:
            out[p::p] = array("I", [p]) * (n // p)
    return out


class Ledger:
    def __init__(self, T, h=1, X=None):
        self.T, self.h = T, h
        self.X = X if X is not None else T * isqrt(T)
        assert X is not None or isqrt(T) ** 2 == T
        self.Y, self.seed_limit = root8(T**7), root8(T**5)
        self.lpf = largest_factors(2 * self.X + h)
        self.primes = [p for p in range(2, T + 1) if self.lpf[p] == p]
        self.bit = {p: 1 << i for i, p in enumerate(self.primes)}
        self.full = (1 << len(self.primes)) - 1
        self.seeds = self.mask(p for p in self.primes if p <= self.seed_limit)
        self.rows = []
        digest = sha256()
        self.degree = {p: 0 for p in self.primes}
        self.witness = self.degree.copy()
        for x in range(self.X + 1, 2 * self.X + 1):
            if self.lpf[x] <= self.Y and self.lpf[x+h] <= T:
                right = tuple(self.factors(x+h))
                self.rows.append((x, self.mask(self.factors(x)), self.mask(right)))
                digest.update(f"{x} {x+h}\n".encode("ascii"))
                for p in right:
                    self.degree[p] += 1
                    limit = self.seed_limit if p <= self.seed_limit else root8(p**7)
                    self.witness[p] += self.lpf[x] <= limit
        self.digest = digest.hexdigest()

    def factors(self, n):
        while n > 1:
            p = self.lpf[n]
            yield p
            while n % p == 0:
                n //= p

    def mask(self, primes):
        return sum(self.bit[p] for p in set(primes))

    def members(self, mask):
        return [p for p in self.primes if self.bit[p] & mask]

    def lost(self, E, directed):
        return {x for x, left, right in self.rows
                if right & E and (not directed or not left & E)}

    def closure(self, blocked):
        known = self.seeds
        trace = [known.bit_count()]
        while True:
            new = known
            for x, left, right in self.rows:
                if x not in blocked and left & known == left:
                    new |= right
            if new == known:
                return self.full ^ known, trace
            known = new
            trace.append(known.bit_count())

    def edges(self, sums):
        return [(p, N-p) for N in sums for p in self.primes
                if 2*p <= N and N-p in self.bit]

    def verify_by_multiplication(self):
        def generate(primes):
            seen = {1}
            for p in primes:
                for n in list(seen):
                    while n*p <= 2*self.X + self.h:
                        n *= p
                        seen.add(n)
            return seen
        small = generate(p for p in self.primes if p <= self.Y)
        all_products = generate(self.primes)
        assert {x for x, _, _ in self.rows} == {
            x for x in small if self.X < x <= 2*self.X and x+self.h in all_products}

    def metric(self, E):
        primes = self.members(E)
        return dict(n=len(primes), H=round(sum(1/p for p in primes), 9),
                    V=round(prod(1-1/p for p in primes), 9),
                    B=len(self.lost(E, False)), D=len(self.lost(E, True)))

    def info(self):
        return dict(T=self.T, X=self.X, Y=self.Y, seed_limit=self.seed_limit,
                    h=self.h, rows=len(self.rows), sha256=self.digest)


def all_cuts(T):
    tab = Ledger(T)
    tab.verify_by_multiplication()
    masks = [0]
    for p in tab.members(tab.full ^ tab.seeds):
        masks += [m | tab.bit[p] for m in masks]
    cuts = {}
    closure_strict = 0
    for E in masks:
        blocked = tab.lost(E, True)
        missing, _ = tab.closure(blocked)
        assert missing & E == E
        closure_strict += missing != E
        assert tab.lost(missing, True) <= blocked
        weight = sum((Fraction(1, p) for p in tab.members(E)), Fraction(0))
        cuts[E] = weight, len(blocked)
    evens = list(range(T//2, T+1, 2))
    examples = []
    worse = 0
    for sums in [(N,) for N in evens] + list(combinations(evens, 2)) + [tuple(evens)]:
        edges = tab.edges(sums)
        edge_masks = [tab.bit[p] | tab.bit[q] for p, q in edges]
        covers = [E for E in cuts if all(E & edge for edge in edge_masks)]
        light = min(covers, key=lambda E: (cuts[E], E))
        best = min(covers, key=lambda E: (cuts[E][1], cuts[E][0], E))
        if len(sums) == 1:
            light_expected = tab.mask(q for p, q in edges)
            assert light == light_expected
        gap = cuts[light][1] > cuts[best][1]
        worse += gap
        if (gap and len(examples) < 2) or len(sums) > 2:
            blocked = tab.lost(best, True)
            missing, trace = tab.closure(blocked)
            assert all(missing & edge for edge in edge_masks)
            examples.append(dict(sums=sums, edges=len(edges), tau=str(cuts[light][0]),
                                 light=tab.members(light), D_light=cuts[light][1],
                                 best=tab.members(best), D_min=cuts[best][1],
                                 actual_missing=tab.members(missing), trace=trace))
    return dict(**tab.info(), cuts=len(masks), strict_supersets=closure_strict,
                families=len(evens)*(len(evens)+1)//2+1,
                weight_min_costlier=worse, examples=examples)


def scale(T):
    tab = Ledger(T)
    if T <= 256:
        tab.verify_by_multiplication()
    missing, trace = tab.closure(set())
    edges = tab.edges((T,))
    larger = tab.mask(q for p, q in edges)
    smaller = tab.mask(p for p, q in edges)
    blocked = tab.lost(larger, True)
    assert larger & tab.seeds == 0
    after, blocked_trace = tab.closure(blocked)
    assert after & larger == larger
    shifted, shifted_trace = tab.closure(set(x for x, _, _ in tab.rows[:len(blocked)]))
    still = sum(not shifted & (tab.bit[p] | tab.bit[q]) for p, q in edges)
    def interval(counts):
        v = [k*p/tab.X for p, k in counts.items()]
        return [round(min(v), 6), round(max(v), 6)]
    p = tab.primes[-1]
    row = next((x for x, _, right in tab.rows if tab.bit[p] & right), None)
    assert tab.degree[p] == len(tab.lost(tab.bit[p], False))
    if row:
        sample = dict(x=row, left=list(tab.factors(row)), right=list(tab.factors(row+1)))
    else:
        sample = None
    return dict(**tab.info(), pi=len(tab.primes), rounds=trace, missing=tab.members(missing),
                p_degree_over_X=interval(tab.degree), p_witness_over_X=interval(tab.witness),
                zero_witness=[p for p in tab.primes if not tab.witness[p]],
                least_unseeded_degree=min(tab.degree[p] for p in tab.primes if p>tab.seed_limit),
                largest_prime=p, degree=tab.degree[p], sample=sample, G=len(edges),
                larger=tab.metric(larger), smaller=tab.metric(smaller),
                larger_blocked_rounds=blocked_trace, actual_missing=after.bit_count(),
                first_K_instead=dict(rounds=shifted_trace, G=still))


def controls():
    tab = Ledger(256, h=3)
    tab.verify_by_multiplication()
    both = tab.metric(tab.bit[3])
    assert both["B"] > both["D"] == 0
    tab0 = Ledger(101, h=99, X=101)
    assert tab0.degree[101] == 0 and tab0.lpf[103] == 103
    basic = Ledger(256)
    empty = basic.metric(basic.full)
    assert empty["D"] == 0 and empty["B"] == len(basic.rows)
    return dict(dividing_h=dict(**tab.info(), delete=[3], counts=both),
                epsilon_zero=dict(**tab0.info(), p=101, only_x=103, degree=0),
                delete_all=dict(**basic.info(), counts=empty))


def main():
    report = dict(test_exponents=dict(epsilon="1/2", beta="5/8", eta="1/8"),
                  scales=[scale(T) for T in (64, 256, 1024, 4096, 10000)],
                  exhaustive=[all_cuts(T) for T in (36, 64)], controls=controls())
    blob = json.dumps(report, sort_keys=True, indent=2, ensure_ascii=False) + "\n"
    if sys.argv[1:] == ["--check"]:
        assert blob == Path(__file__).with_name("counts.json").read_text(encoding="utf-8")
        print("OK")
    else:
        print(blob, end="")


if __name__ == "__main__":
    main()
