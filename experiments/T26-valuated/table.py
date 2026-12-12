"""Look up a labelled Fourier minor in a precomputed numerical table."""
import argparse
import bisect
import csv
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, inf
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PRIME = {4: 2, 8: 2, 9: 3, 16: 2, 25: 5, 27: 3}
BLOCK = 1 << 20


def vp(x, p):
    if not x:
        return inf
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def vand(points, p):
    return sum(p ** vp(x-y, p) for x, y in combinations(points, 2))


def points(mask):
    return tuple(i for i in range(mask.bit_length()) if mask & (1 << i))


def canonical(n, xs):
    if not xs:
        return 0
    return min(sum(1 << ((u*x+a) % n) for x in xs)
               for u in range(1, n) if gcd(u, n) == 1 for a in range(n))


class Table:
    def __init__(self, n, raw=None):
        self.n, self.p = n, PRIME[n]
        self.masks = [[] for _ in range(n//2+1)]
        self.sizes = [[] for _ in self.masks]
        with (HERE / f'orbits-{n}.tsv').open() as f:
            for r in csv.DictReader(f, delimiter='\t'):
                k = int(r['k'])
                self.masks[k].append(int(r['mask']))
                self.sizes[k].append(int(r['size']))
        offset = 0
        self.starts, self.bases = [], []
        for k, masks in enumerate(self.masks):
            assert masks == sorted(masks) and sum(self.sizes[k]) == comb(n, k)
            self.starts.append(offset)
            self.bases.append(vand(range(k), self.p))
            offset += len(masks)*(len(masks)+1)//2
        self.length = offset
        self.raw = Path(raw).open('rb') if raw is not None else None
        self.zip = None if self.raw else ZipFile(HERE / f'table-{n}.zip')
        self.read_block = lru_cache(maxsize=4)(self._block)

    def close(self):
        self.read_block.cache_clear()
        (self.raw or self.zip).close()

    def _block(self, i):
        if self.raw:
            self.raw.seek(i*BLOCK)
            return self.raw.read(BLOCK)
        return self.zip.read(f'{i:05d}')

    def index(self, k, row, col):
        i, j = max(row, col), min(row, col)
        pos = self.starts[k]+i*(i+1)//2+j
        block, loc = divmod(pos, BLOCK)
        byte = self.read_block(block)[loc]
        return inf if byte == 255 else self.bases[k]+byte

    def lookup(self, rows, cols):
        n = self.n
        r, s = set(rows), set(cols)
        if len(r) != len(rows) or len(s) != len(cols) or len(r) != len(s):
            raise ValueError('each side must be a set and the sizes must agree')
        whole = set(range(n))
        if not (r | s) <= whole:
            raise ValueError(f'indices must belong to [0,{n})')
        k = len(r)
        shift = 0
        if k > n//2:
            shift = (2*k-n)*vp(n,self.p)*(n-n//self.p)//2
            r, s, k = whole-r, whole-s, n-k

        def orbit_id(xs):
            mask = canonical(n, xs)
            i = bisect.bisect_left(self.masks[k], mask)
            assert self.masks[k][i] == mask
            return i

        return self.index(k, orbit_id(r), orbit_id(s))+shift


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('M', type=int, choices=PRIME)
    parser.add_argument('rows', help='comma-separated indices, or - for empty')
    parser.add_argument('cols', help='comma-separated indices, or - for empty')
    args = parser.parse_args()
    sides = [() if side == '-' else tuple(map(int, side.split(','))) for side in (args.rows,args.cols)]
    t = Table(args.M)
    w = t.lookup(*sides)
    lower = max(vand(xs,t.p) for xs in sides)
    print(f'omega={w}  lower={lower}  excess={w-lower}')
    t.close()
