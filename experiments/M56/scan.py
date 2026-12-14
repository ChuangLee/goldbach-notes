"""Two steps, disjoint rows, fixed blocks. Search uses only 4 x 9 edge sums."""
from itertools import combinations
from pathlib import Path
import json
import sys

import numpy as np
import ring
from five import relabel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'M54'))
from ghost import sets

J = np.array(ring.UVD)
CUTS = np.array([ring.chsh(p, s) for p in ring.CODES for s in ring.SIGNS], float)
CG = np.array([ring.ternary(p) for p in ring.PERMS], float)
CG[:, :9] -= 2  # subtract 2m once


def rectangles(offset, ok, h, k):
    pos = offset[offset < len(ok)-h-k]
    for o in (h, k, h+k):
        pos = pos[ok[pos+o]]
    used = set()
    for u in pos.tolist():
        row = (u, u+h, u+h+k, u+k)
        if used.isdisjoint(row):
            used.update(row)
            yield row


def blocks(n, atlas):
    U, V, B, _ = sets(n)
    start, size, m = n//4, n//32, 5
    offset = np.asarray(U)-start
    fields = np.zeros((size, 3), dtype=np.int16)
    fields[offset, 0] = 1
    fields[np.asarray(V)-start, 1] = 1
    fields[np.asarray(B)-start, 2] = 1
    ok = fields[:, 0].astype(bool)
    tested = positive = binary = 0
    hits = []
    for h, k in combinations(range(210, 210*65, 210), 2):
        rows = list(rectangles(offset, ok, h, k))
        count = len(rows)//m
        if not count:
            continue
        tested += count
        X = fields[rows[:m*count]].reshape(count, m, 4, 3)
        raw = np.einsum('rmei,rmej->reij', X, np.roll(X,-1,axis=2))
        edges = J @ raw @ J.T
        ix = np.flatnonzero(edges.min(axis=(1,2,3)) >= 0)
        if not len(ix):
            continue
        positive += len(ix)
        T = edges[ix].reshape(-1,36).astype(float)
        # All entries and partial sums fit exactly even in binary64.
        cut = (T @ CUTS.T).max(1)
        excess = (T @ CG.T).max(1)
        binary += int((cut > 0).sum())
        for j in np.flatnonzero((cut <= 0) & (excess > 0)):
            r = int(ix[j])
            sample = [[start+u for u in row] for row in rows[r*m:(r+1)*m]]
            # Independent trial division, integer transforms and explicit binary lifts.
            cert = ring.certify(n, sample)
            assert cert['LRD'] == edges[r].reshape(4,9).tolist()
            assert cert['score']-2*m == excess[j]
            canonical = list(map(list, relabel(cert['LRD'],cert['permutation'])))
            vc = atlas['VC_table_I'][atlas['classes'][0].index(canonical)]
            hits.append(dict(h=h, k=k, block=r, rows=sample, permutation=cert['permutation'],
                             VC_table_I=vc, score=cert['score'], actual=cert['actual']))
    return dict(N=n, tested=tested, nonnegative=positive, binary_violation=binary,
                ternary_only=len(hits), hits=hits)


if __name__ == '__main__':
    atlas = json.loads(Path(__file__).with_name('five.json').read_text())
    data = [blocks(1<<e,atlas) for e in range(21,27)]
    print(json.dumps(data, separators=(',',':')))
