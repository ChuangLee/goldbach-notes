"""Independent exact convolution, three-colour prime tests and finite certificates."""

import argparse
from math import isqrt

import numpy as np


def prime_power_sieve(limit):
    prime = np.ones(limit + 1, dtype=bool)
    prime[:2] = False
    for q in range(2, isqrt(limit) + 1):
        if prime[q]:
            prime[q * q :: q] = False
    primes = np.flatnonzero(prime).tolist()
    omega = np.zeros(limit + 1, dtype=np.uint8)
    for q in primes:
        power = q
        while power <= limit:
            omega[power::power] += 1
            power *= q
    return primes, omega


def convolution(omega, limit, moduli):
    # Each coefficient is at most limit. A whole number of bytes per
    # coefficient lets int.to_bytes extract all coefficients without carries.
    width = (limit.bit_length() + 7) // 8
    counts = omega[: limit + 1]
    largest_grade = int(counts.max())
    for m in moduli:
        mask = (counts == 1 if m > largest_grade else counts % m == 1).astype(np.uint8)
        digits = bytearray(width * len(mask))
        digits[::width] = mask.tobytes()
        poly = int.from_bytes(digits, "little")
        square = (poly * poly).to_bytes(width * (2 * limit + 1), "little")
        coefficients = np.frombuffer(square, dtype=np.uint8).reshape(-1, width)
        holes = np.flatnonzero(~coefficients[2 : limit + 1].any(axis=1)) + 2
        line = [m, limit]
        for parity in (0, 1):
            part = holes[holes % 2 == parity]
            line.extend([len(part), max(part, default=0), int(part.sum())])
        print(*line, flush=True)


def diagonal(n, grade):
    witnesses = [None, None, None]
    missing = 3
    for a in range(1, n // 2 + 1):
        r = grade[a]
        if witnesses[r] is None and grade[n - a] == r:
            witnesses[r] = a
            missing -= 1
            if not missing:
                break
    return witnesses


def first_defect(p, c, grade):
    for x in range(1, p // 2 + 1):
        y = c * x % p
        if grade[min(y, p - y)] != (grade[x] + 1) % 3:
            return x
    return None


def prime_checks(primes, omega, limit):
    grade = (omega % 3).tobytes()
    primes = [p for p in primes if 3 < p <= limit]
    print("primes examined:", len(primes), "above 101:", sum(p > 101 for p in primes))
    for k in (1, 2):
        holes = [[], [], []]
        for p in primes:
            for r, a in enumerate(diagonal(k * p, grade)):
                if a is None:
                    holes[r].append(p)
        print("k, missing primes by grade:", k, holes)
    small = [p for p in primes if p <= 2000]
    for c in (2, 3):
        print("exact multiplier up to 2000:", c, len(small),
              [p for p in small if first_defect(p, c, grade) is None])
    print("p  D(p)  D(2p)  first defect at 2,3 (positive representatives)")
    for p in (5, 7, 11, 13, 17, 19, 23, 37, 61, 101, 103):
        if p > limit:
            continue
        masks = ["".join(str(r) for r, a in enumerate(diagonal(k * p, grade))
                         if a is not None) or "-" for k in (1, 2)]
        print(p, *masks, *(first_defect(p, c, grade) for c in (2, 3)))


def finite_checks(primes, omega):
    grade = (omega % 3).tobytes()
    print("incomplete in [102,10201]:",
          [n for n in range(102, 10202) if None in diagonal(n, grade)])
    print("target exceptions in [2,101]:",
          [n for n in range(2, 102) if diagonal(n, grade)[1] is None])
    print("q, first full power q^k, a_0, a_1, a_2")
    for q in primes:
        if q > 101:
            break
        power = q
        while power <= 10201:
            witnesses = diagonal(power, grade)
            if None not in witnesses:
                print(q, power, *witnesses)
                break
            power *= q
        else:
            raise RuntimeError(f"no certificate for {q}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--convolution", type=int, default=0, metavar="X")
    parser.add_argument("--primes", type=int, default=0, metavar="P")
    parser.add_argument("--finite", action="store_true")
    parser.add_argument("--moduli", type=int, nargs="+", default=list(range(2, 21)))
    args = parser.parse_args()
    limit = max(args.convolution, 2 * args.primes, 10201 if args.finite else 0)
    if limit < 2 or any(m < 2 for m in args.moduli):
        parser.error("choose a range of at least two and moduli >= 2")
    primes, omega = prime_power_sieve(limit)
    if args.primes:
        prime_checks(primes, omega, args.primes)
    if args.finite:
        finite_checks(primes, omega)
    if args.convolution:
        convolution(omega, args.convolution, args.moduli)


if __name__ == "__main__":
    main()
