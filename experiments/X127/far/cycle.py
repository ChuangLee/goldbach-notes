"""Rebuild X127/far from integer addresses. Standard library only."""
from collections import Counter, defaultdict
from itertools import product, combinations
from math import comb, isqrt
from pathlib import Path
import json


def census(n, z):
    prime = bytearray(b'\1') * (n+1)
    prime[:2] = b'\0\0'
    rough = bytearray(b'\1') * (n+1)
    for p in range(2, isqrt(n)+1):
        if prime[p]:
            prime[p*p::p] = bytes(len(prime[p*p::p]))
            if p <= z:
                rough[::p] = bytes(len(rough[::p]))
    groups = defaultdict(list)
    for x in range((n+3)//4, n//2):
        if rough[x] and rough[n-x]:
            groups[x%5, (n-x)%7].append((x, prime[x], prime[n-x]))
    cells = []
    for key, addresses in sorted(groups.items()):
        m = len(addresses)
        l = sum(a for x, a, b in addresses)
        r = sum(b for x, a, b in addresses)
        d = sum(a*b for x, a, b in addresses)
        cells.append([*key, m, l, r, max(0, l+r-m), d])
    return cells, groups


def cross_block(r, l, a, b):
    """r rows, l columns. Static first sheet takes first a rows.
    Right mark on second sheet chooses b columns in each row.
    Allow one extra dependency and move as few first-sheet ones as possible.
    """
    assert 0 <= a <= r and 0 <= b <= l
    if not r*l:
        return 0, 0
    # Row i marks [i*b, (i+1)*b) modulo l.  hits in each column
    # equal counts of its residue below r*b and, on the first a rows, a*b.
    high, rem = divmod(r*b, l)
    top, extra = divmod(a*b, l)
    joint = flips = 0
    boundaries = sorted({0, l, rem, extra})
    for start, end in zip(boundaries, boundaries[1:]):
        height = high + int(start < rem)
        occupied = top + int(start < extra)
        vacancies = r-a-(height-occupied)
        moved = min(occupied, vacancies)
        joint += (end-start)*(occupied-moved)
        flips += (end-start)*2*moved
    assert joint == max(0, a*l+b*r-r*l)
    assert flips == 2*(a*b-joint)
    return joint, flips


def explicit_block(r, l, a, b):
    """Construct both sheets on the crossed rectangle, checking raw quota lines."""
    columns = [{i for i in range(r) if (j-i*b)%l < b} for j in range(l)]
    assert all(sum(i in c for c in columns)==b for i in range(r))
    before = set(range(a))
    joint = flips = 0
    for c in columns:
        src = sorted(before & c)
        dst = sorted(set(range(r))-before-c)
        after = before.copy()
        for x,y in zip(src,dst):
            after.remove(x)
            after.add(y)
        assert len(after) == a
        flips += len(after ^ before)
        joint += len(after & c)
    assert (joint,flips)==cross_block(r,l,a,b)


def brute_block(r, l, a, b):
    """Enumerate all choices in small rectangles. Minimize hits then edits."""
    rows = list(combinations(range(l), b))
    cols = list(combinations(range(r), a))
    choices = []
    for mat in product(rows, repeat=r):
        total = edits = 0
        for j in range(l):
            best, cost = min((sum(j in mat[i] for i in c), 2*sum(i>=a for i in c))
                             for c in cols)
            total += best
            edits += cost
        choices.append((total, edits))
    assert min(choices)==cross_block(r,l,a,b)


def audit(cells, index):
    total = sum(c[index] for c in cells)
    joint = flips = 0
    for i,j in product(cells, repeat=2):
        h, d = cross_block(i[4], j[3], i[index], j[index])
        joint += h
        flips += d
    assert flips == 2*(total**2-joint)
    return dict(single=total, same_order=total**2, opposite=joint,
                flips_one_bit=flips,
                triple_slack=min(min(c[3],c[4])-2*c[index] for c in cells))


def trial(n,z=None):
    if z is None:
        z = 6*isqrt(isqrt(n))//5
    cells, groups = census(n,z)
    summary = dict(N=n,z=z,addresses=sum(c[2] for c in cells),
                   L=sum(c[3] for c in cells), R=sum(c[4] for c in cells),
                   raw_balance=sum(c[3]+c[4]-c[2] for c in cells),
                   margins=audit(cells,5), paired=audit(cells,6),cells=cells)
    if n==314158 and z==27:
        for i,j in product(cells,repeat=2):
            for index in [5,6]:
                explicit_block(i[4],j[3],i[index],j[index])
        rows=groups[1,1]
        summary['example_addresses']=[next(row for row in rows if row[1:]==kind)
                                      for kind in [(1,1),(1,0),(0,1)]]
    return summary


def witness(k):
    """First coordinate flexible on L, all others on R. Single inversion at 0."""
    outputs = []
    for x in product(range(3), repeat=k):
        out=[]
        for i,t in enumerate(x):
            bit = (x[i-1] % 2) ^ (i==0)
            fixed, adaptive = int(t<2), int(t==2 or t==bit)
            out.append((adaptive,fixed) if i==0 else (fixed,adaptive))
        outputs.append(tuple(out))
    assert not any(all(a and b for a,b in out) for out in outputs)
    hits = Counter(sum(a*b for a,b in out) for out in outputs)
    histogram = [hits[j] for j in range(k+1)]
    assert histogram == [comb(k,j)*(2**(k-j)-(-1)**(k-j)) for j in range(k+1)]
    assert sum(j*hits[j] for j in hits) == k*3**(k-1)
    for side in (0,1):
        counts = Counter(tuple(t[side] for t in out) for out in outputs)
        for word in product(range(2),repeat=k):
            assert counts[word]==2**sum(word)
    # Checking every codimension-one projection suffices for all proper subsets.
    for i in range(k):
        counts = Counter(out[:i]+out[i+1:] for out in outputs)
        assert len(counts)==3**(k-1) and set(counts.values())=={3}
    return dict(k=k,all_inputs=len(outputs),joint=0,histogram=histogram,one_end_words=2**k,
                proper_projections=k, table=outputs if k==2 else None)


def main():
    checked=0
    for r,l in product(range(1,5),repeat=2):
        for a,b in product(range(r+1),range(l+1)):
            brute_block(r,l,a,b)
            checked+=1
    cases=[trial(n) for n in (314158,1234570,2456788,4194338,8388608,10000)]
    cases.extend([trial(314158,7),trial(314158,13)])
    for c in cases:
        print(c['N'],c['z'],c['addresses'],c['raw_balance'],c['margins'],c['paired'])
    data=dict(fields=['x%5','(N-x)%7','m','l','r','f','d'],cases=cases,
              brute_rectangles=checked,cycles=[witness(k) for k in range(2,9)])
    path=Path(__file__).with_name('cycle.json')
    path.write_text(json.dumps(data,ensure_ascii=False,indent=1)+'\n')


if __name__=='__main__':
    main()
