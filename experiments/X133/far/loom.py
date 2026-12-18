"""Replay the coloured tablet at individual picks, without assuming phrase boundaries."""
import json
from collections import deque
from functools import lru_cache
from itertools import product


def other(side):
    return "B" if side == "A" else "A"


def chart(weights):
    """One isolating row, then w-1 alternating triples, for each phrase."""
    colour, rows = 'A', []
    for w in weights:
        rows.append(colour)
        colour = other(colour)
        for _ in range(w - 1):
            rows.extend([colour] * 3)
            colour = other(colour)
    assert colour == 'A'
    return ''.join(rows)


def turns(w, sign):
    return [sign] + [sign, sign, -sign, -sign, sign, sign] * (w - 1) + [sign]


def span4(rows):
    """Start at a colour change and stay in [0,4], with switch point 2."""
    assert len(set(rows)) == 2
    j = next(i for i, c in enumerate(rows) if c != rows[i-1])
    rows = rows[j:] + rows[:j]
    word, i = [], 0
    while i < len(rows):
        j = i + 1
        while j < len(rows) and rows[i] == rows[j]:
            j += 1
        s = 1 if rows[i] == 'B' else -1
        word += [s, s, -s, -s] * ((j-i)//2)
        if (j-i) % 2:
            word += [s, -s]
        i = j
    return word, ''.join(c*2 for c in rows)


def top(z, i):
    return i == z or i == (z-1) % 4


@lru_cache(None)
def step(z, age, direction):
    """Each of the four threads has its own above/below run length."""
    zp = (z + direction) % 4
    shown = z if direction == 1 else zp
    ap = tuple(age[i]+1 if top(z,i) == top(zp,i) else 1 for i in range(4))
    return ('AABB'[shown], zp, ap)


def inspect(word, start, target):
    z, age, x, lo, hi, longest = start, (1,)*4, 0, 0, 0, 0
    assert len(word) == len(target) and len(word) >= 4
    for _ in range(2):
        for d, wanted in zip(word, target):
            colour, z, age = step(z, age, d)
            assert wanted == colour
            x += d
            lo, hi = min(lo,x), max(hi,x)
            longest = max(longest, *age)
        assert x == 0 and z == start
    return [hi-lo, longest]


@lru_cache(None)
def histories(limit):
    states = {(z, (1,)*4) for z in range(4)}
    for _ in range(limit):
        new = set()
        for z, age in states:
            for d in (-1, 1):
                _, zp, ap = step(z, age, d)
                if max(ap) <= limit:
                    new.add((zp,ap))
        states = new
    return sorted(states)


def girth(edges):
    """Length of shortest directed cycle in a predecessor relation. None if acyclic."""
    while True:
        vertices = set(edges)
        smaller = {s: ns & vertices for s, ns in edges.items() if ns & vertices}
        edges = smaller
        if len(edges) == len(vertices):
            break
    best = None
    for root in edges:
        queue, seen = deque([(root, 0)]), {root}
        while queue:
            u, d = queue.popleft()
            if best is not None and d+1 >= best:
                break
            if root in edges[u]:
                best = d + 1
                break
            for v in edges[u] - seen:
                queue.append((v, d+1))
                seen.add(v)
    return best


def seam(rows, width, limit, offset=0):
    """Exact seam relation, bit i means the whole history can start at state i."""
    start = [(x,z,age) for x in range(width+1) for z,age in histories(limit)]
    layer = {s:1 << i for i,s in enumerate(start)}
    target = ''.join(c*2 for c in rows)
    for requested in target[offset:] + target[:offset]:
        nxt = {}
        for (x,z,age), mask in layer.items():
            for d in (-1, 1):
                c, zp, ap = step(z,age,d)
                if c == requested and 0 <= x+d <= width and max(ap) <= limit:
                    s = (x+d,zp,ap)
                    nxt[s] = nxt.get(s,0) | mask
        layer = nxt
    pred = {}
    for u, bits in layer.items():
        pred[u] = set()
        while bits:
            one = bits & -bits
            pred[u].add(start[one.bit_length()-1])
            bits ^= one
    return pred


def shortest(rows, width, limit):
    return girth(seam(rows, width, limit))


def cycle(a, L):
    w, P = [L,L-a+1,a], 2*a
    assert a >= 2 and L > 4*a-2
    rows = chart(w*2)
    assert (rows+rows).find(rows,1) == len(rows)
    lower, cross = L+P-1, 2*L-P+1
    x, joins, word = 0, [], []
    for _ in range(P):
        signs = [1,-1,1 if x == 0 else -1]
        joins.append(x)
        for size,sign in zip(w,signs):
            word += turns(size,sign)
            x += sign*size
    assert x == 0
    target = ''.join(c*2 for c in rows) * a
    assert inspect(word,1,target[1:] + target[0]) == [2*lower, 3]
    simple = []
    for sign in [1,-1]:
        for size,d in zip(w,[sign,-sign,sign]):
            simple += turns(size,d)
    one = target[:2*len(rows)]
    assert inspect(simple,1,one[1:] + one[0]) == [2*cross, 3]
    short, text = span4(rows)
    assert inspect(short,2,text) == [4,4]
    tests = []
    for b,f,expected in [(2*lower-1,3,None), (2*lower,3,a), (2*cross-1,3,a),
                         (2*cross,3,1), (3,4,None), (4,4,1)]:
        observed = shortest(rows,b,f)
        assert observed == expected, (a,L,b,f,expected,observed)
        tests.append([b,f,observed])
    ans = dict(weights=w, motif_rows=len(rows), at_start=joins,
               tests_width_float_min_laps=tests)
    if a == 3:
        ans['chart_from_whole_row'] = rows
        ans['turns_from_middle_of_first_row'] = ''.join('F' if x > 0 else 'B' for x in word)
    return ans


def main():
    checked = 0
    for n in range(2, 10):
        for cs in product("AB", repeat=n):
            rows = ''.join(cs)
            if len(set(rows)) < 2:
                continue
            word, target = span4(rows)
            b,f = inspect(word,2,target)
            assert b <= 4 and f <= 4
            if 'AA' in rows*2 and 'BB' in rows*2:
                assert shortest(rows,3,4) is None
            checked += 1
    assert shortest("AAABBB", 60, 3) is None
    assert shortest("AAABBB", 4, 4) == 1
    examples = [cycle(a,L) for a,L in [(2,7),(3,15),(5,30),(7,32)]]
    print(json.dumps(dict(all_nonconstant_up_to_9=checked, examples=examples),
                     indent=2))


if __name__ == '__main__':
    main()
