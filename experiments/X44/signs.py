"""Prescribed signs on six primes. Add one dependent row as a control."""
from itertools import product
from math import isqrt, prod
import json

S = (3, 5, 7, 11, 13, 17)


def sign(a, p):
    t = pow(a, (p-1)//2, p)
    assert t in (1, p-1)
    return '+' if t == 1 else '-'


first = {}
dependent = set()
for ell in range(37, 20000, 4):
    if any(ell % d == 0 for d in range(2, isqrt(ell)+1)):
        continue
    pattern = ''.join(sign(p, ell) for p in S)
    assert pattern == ''.join(sign(ell, p) for p in S)
    first.setdefault(pattern, ell)
    assert (sign(15, ell) == '+') == (pattern[0] == pattern[1])
    dependent.add(pattern + sign(15, ell))
    if len(first) == 2**len(S):
        break
assert set(first) == set(map(''.join, product('+-',repeat=len(S))))
assert len(dependent) == 64 and '-------' not in dependent
assert all(sign(p*q, first['+++-+-']) == '+' for p in S[:3] for q in S[:3])
print(json.dumps(dict(primes=S,modulus=4*prod(S),start=37,first=first,
                      last=max(first.values()),after_adding_15=len(dependent)),
                 sort_keys=True, indent=1))
