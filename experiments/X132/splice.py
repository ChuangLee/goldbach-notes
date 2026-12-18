"""Independent CRT, digit and single deletion checks for SPLICE. Python 3."""
import hashlib
import itertools
import json
import math
import random


def crt(label, x, y, mods):
    whole = math.prod(mods)
    return sum(u * (whole // v) * pow(whole // v, -1, v)
               for u, v in zip((label, x, y), mods)) % whole


def split(k, a, b, seed):
    p = math.prod(j for j in range(2, k + 1)
                  if all(j % d for d in range(2, j)))
    mods = p, a, b
    m = p * a * b
    units = [i for i in range(1, p) if math.gcd(i, p) == 1 and i % 7 in (1, 2, 4)]
    z1, z2, z3, z4 = units[:4]
    rng = random.Random(seed)
    left = {j for j in units[4:] if rng.randrange(2)}
    right = set(units[4:]) - left
    diffs = {(i-j) % p for i in left for j in right}
    assert diffs == set(range(2, p, 2))
    # Work in CRT coordinates first. Private channels span each external fibre.
    zero = {(0, 0)}
    xaxis = {(x, 0) for x in range(a)}
    yaxis = {(0, y) for y in range(b)}
    axis = xaxis | yaxis
    def sub(u, v):
        return [((x-i) % a, (y-j) % b) for x, y in u for i, j in v]
    full = set(itertools.product(range(a), range(b)))
    assert set(sub(axis, axis)) == full
    u0 = {z1: xaxis, z2: xaxis - zero, z3: zero, z4: zero}
    v0 = {z1: yaxis - zero, z2: zero, z3: zero, z4: zero}
    off = sub(u0[z1], v0[z1]) + sub(u0[z2], v0[z2])
    assert len(off) == len(set(off)) and set(off) == full - zero
    def lift(private, public):
        return {crt(i, x, y, mods) for i in private | public.keys()
                for x, y in public.get(i, axis)}
    u, v = lift(left, u0), lift(right, v0)
    pairs = [crt(i, 0, 0, mods) for i in (z3, z4)]
    assert u & v == set(pairs)
    all_labels = u | v
    assert all(0 < i < m and math.gcd(i, p) == 1 and math.gcd(i, a*b) > 1
               for i in all_labels)
    assert not all_labels & {m-i for i in all_labels}
    # Independent exhaustive residue test in the smaller instance.
    if k <= 11:
        d0 = {(i-j) % m for i in u - set(pairs) for j in v - set(pairs)}
        assert d0 == set(range(2, m, 2))
    info = dict(cutoff=k, axes=[a,b], moduli=[p,m], seed=seed, reserved=units[:4],
                sizes=[len(left),len(right),len(u),len(v)],
                private_diffs=len(diffs), external_zero_fibre=len(off),
                distinguished=pairs, exhaustive=k<=11,
                checksum=hashlib.sha256(str((sorted(u),sorted(v))).encode()).hexdigest())
    return m, pairs, info


def digits(k, swap):
    lengths = [1,2,3,4,5,6,7,8] if not swap else [2,3,4,5,6,7]
    left = sum(1 << i for j in range(0,len(lengths),2)
               for i in range(sum(lengths[:j]), min(k,sum(lengths[:j+1]))))
    if swap:
        left ^= (1<<k)-1
    return left


def test(k, a, b, seed, width, swap):
    m, (l3, l4), record = split(k,a,b,seed)
    mask = digits(width,swap)
    n = 1 << width
    uv = [(t&mask, t&~mask) for t in range(n)]
    aa, bb = [sorted(set(g)) for g in zip(*uv)]
    assert len(aa)*len(bb)==n and sorted(i+j for i in aa for j in bb)==list(range(n))
    ui = [aa[-2], aa[1], aa[len(aa)//2]]
    vi = [bb[-2], bb[1]]
    L = lambda label, u: label+m*(1+u)
    R = lambda label, v: m-label+m*(1+v)
    def kill(s,t):
        gone = {L(l3,i) for i in s}|{R(l4,j) for j in t}
        holes = []
        for idx,(u,v) in enumerate(uv):
            if not idx:
                continue
            n0 = m*(3+idx)
            pairs = [(L(y,u),R(y,v)) for y in (l3,l4)]
            assert all(i+j==n0 for i,j in pairs)
            if all(gone.intersection(pair) for pair in pairs):
                holes.append(idx)
        assert holes==sorted(i+j for i in s for j in t if i+j>0)
        return holes
    states = [kill(s,t) for s,t in [((),()),(ui[:1],()),((),vi[:1]),
                                    (ui[:1],vi[:1]),(ui,vi[:1]),(ui,vi),(ui[1:],vi)]]
    # The same two removed positions split or align after changing the digit address.
    record.update(bits=width, left_mask=mask, side_sizes=[len(aa),len(bb)],
                  union_mass_single_side=[len({i+j for i in z for j in z}) for z in (aa,bb)],
                  toggles=[ui,vi], missing_t=states,
                  removed=[L(l3,ui[0]),R(l4,vi[0])],
                  single_missing=m*(3+states[3][0]))
    return record


if __name__ == '__main__':
    print(json.dumps([test(13,17,19,0,16,False), test(11,13,17,0,13,True)],
                     indent=2, ensure_ascii=False))
