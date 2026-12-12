"""Exact-weight search over F_p. Run with Python 3; no third-party packages."""

from functools import cache
from itertools import product
from math import comb
from pathlib import Path
from random import Random


CASES = ((2, 2), (2, 3), (3, 2), (5, 2), (3, 3))
RANDOM_PER_WEIGHT = 140
SEED = 27001


def weight(word):
    return sum(value != 0 for value in word)


def order_at_one(word, p):
    """Successive synthetic divisions by X-1, independent of block recursion."""
    coefs = list(word)
    for order in range(len(coefs)):
        if sum(coefs) % p:
            return order
        accum = 0
        for i in range(len(coefs) - 1, 0, -1):
            accum = (accum + coefs[i]) % p
            coefs[i] = accum
        coefs = coefs[1:]
    return len(word)


@cache
def column_choices(p, b):
    """One word for each attainable weight, classified by its b-th coefficient."""
    zero = {}
    one = {}
    for word in product(range(p), repeat=p):
        order = order_at_one(word, p)
        if order > b:
            zero.setdefault(weight(word), word)
        elif order == b:
            leading = sum(comb(t, b) * word[t] for t in range(b, p)) % p
            if leading == 1:
                one.setdefault(weight(word), word)
    return zero, one


@cache
def distributions(p, q, b, h):
    """All sums of h leading-one and q-h leading-zero column weights."""
    zero, one = column_choices(p, b)
    witnesses = {0: ()}
    for column in range(q):
        options = one if column < h else zero
        new = {}
        for subtotal, prefix in witnesses.items():
            for value in options:
                new.setdefault(subtotal + value, prefix + (value,))
        witnesses = new
    return witnesses


@cache
def possible_words(p, a):
    """A witness for every feasible (exact order, exact weight) in length p^a."""
    if not a:
        return {(0, 1): (1,)}
    q = p ** (a - 1)
    shorter = possible_words(p, a - 1)
    words = {}
    for b in range(p):
        zero, one = column_choices(p, b)
        for (s, h), leading_word in shorter.items():
            occupied = [r for r, value in enumerate(leading_word) if value]
            free = [r for r, value in enumerate(leading_word) if not value]
            for k, lengths in distributions(p, q, b, h).items():
                key = (b*q + s, k)
                if key in words:
                    continue
                word = [0] * (p*q)
                for r, ell in zip(occupied + free, lengths):
                    coeff = leading_word[r]
                    col = one[ell] if coeff else zero[ell]
                    scale = coeff or 1
                    for t, value in enumerate(col):
                        word[r + t*q] = (scale * value) % p
                words[key] = tuple(word)
    return words


def digit_bound(p, a, k):
    """Evaluate the exact-weight digit formula in the report."""
    m = p**a
    reduced = k
    s = 0
    while reduced % p == 0:
        reduced //= p
        s += 1
    if p == 2:
        return m - m // (2**s)
    if k == m:
        return m - 1
    digits = [p-1] * s
    remaining = a - s
    room = min(p**remaining - reduced, reduced // (p-1))
    residues = [((-1)**j * reduced) % p for j in range(remaining+1)]
    ell = max([0] + [j for j in range(1, remaining+1)
                      if (p-1)**(j-1)*residues[j] <= room
                      and residues[j] <= p**(remaining-j)])
    digits.extend([p-2] * ell)
    if ell < remaining:
        available = reduced if ell == 0 else min(p**(remaining-ell), room // (p-1)**(ell-1))
        groups = 1 + (available - residues[ell]) // p
        deficit = p - residues[ell]
        digits.append(p-1 - (deficit+groups-1)//groups)
        if ell+1 < remaining:
            digits.append(groups-1)
    digits.extend([0] * (a-len(digits)))
    assert len(digits) == a and all(0 <= digit < p for digit in digits)
    return sum(digit * p**j for j, digit in enumerate(reversed(digits)))


def main():
    rng = Random(SEED)
    lines = ["M\tk\tlambda\tcoefficients_mod_p"]
    for p, a in CASES:
        m = p**a
        words = possible_words(p, a)
        for (i, k), word in words.items():
            assert order_at_one(word, p) == i and weight(word) == k
        exhaustive = 0
        if m <= 9:
            observed = set()
            for word in product(range(p), repeat=m):
                k = weight(word)
                if k:
                    observed.add((order_at_one(word, p), k))
                    exhaustive += 1
            assert observed == set(words)
        samples = 0
        for k in range(1, m + 1):
            for _ in range(RANDOM_PER_WEIGHT):
                word = [0] * m
                for pos in rng.sample(range(m), k):
                    word[pos] = rng.randrange(1, p)
                assert (order_at_one(word, p), k) in words
                samples += 1
        maxima = [max(i for i, size in words if size == k) for k in range(1, m + 1)]
        for k, i in enumerate(maxima, start=1):
            assert i == digit_bound(p, a, k), (p, a, k, i, digit_bound(p, a, k))
            coefficients = ",".join(map(str, words[i, k]))
            lines.append(f"{m}\t{k}\t{i}\t{coefficients}")
        print(f"M={m} pairs={len(words)} exhaustive={exhaustive} stratified={samples}")
        print("Lambda =", maxima)
    Path(__file__).with_name("extremizers.tsv").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
