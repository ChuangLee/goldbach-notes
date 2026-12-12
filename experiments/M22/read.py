"""Keep the row fixed, split the witnesses, then exchange the two ends."""
from pathlib import Path
import json
import sys
import numpy as np

from mature import get, save
from contact import touch
from grow import encode, make


def reverse(s, tape):
    # The two joins use AC and BC. Each keeps a full mask of possible rows.
    def arms(axis):
        a, c = s[axis], s[2]
        radix = int(c.max())+1
        labels = np.unique(a.astype(np.int64)*radix+c)
        pairs = np.array(tape['links'][axis+1])
        x, y = np.r_[pairs, pairs[:, ::-1]].T
        hits = np.isin(a[:, x].astype(np.int64)*radix+c[:, y], labels)
        direct, back = {}, {}
        for u, v, rows in zip(x.tolist(), y.tolist(), hits.T):
            if rows.any():
                direct.setdefault(v, []).append((u, rows))
                back.setdefault(u, []).append((v, rows))
        return direct, back

    def couple(left, right):
        return {(u,v,w): np.flatnonzero(a & b).tolist()
                for w in left.keys() & right.keys()
                for u,a in left[w] for v,b in right[w] if u != v and (a & b).any()}

    forward, reverse = [couple(l, r) for l, r in zip(arms(0), arms(1))]
    assert forward.keys() == set(map(tuple, tape['joint']))
    gone, = forward.keys() - reverse.keys()
    born, = reverse.keys() - forward.keys()
    return dict(remove=gone, insert=born, rows=[forward[gone], reverse[born]])


def read(tmp, n, bound):
    def load(key):
        return json.loads((tmp/f'{key}{n}.json').read_text())
    t, edit = load('touch'), load('edit')
    base, fresh = [[np.load(tmp/f'{letter}{n}-{i}.npy') for i in range(3)]
                   for letter in ('s','x')]
    flip = reverse(base, t)
    assert list(flip['insert']) == edit['missing']
    new = touch(fresh)
    old = set(map(tuple, t['joint']))
    assert old <= set(new['joint'])
    extra = sorted(set(new['joint']) - old)
    assert flip['insert'] in extra
    p = edit['row']
    double = np.load(tmp/f'y{n}.npy')
    twin = fresh[2]
    mismatch = np.flatnonzero(twin[p] != twin[n]).tolist()
    ids = [p,n]
    _, bit = np.unique(twin[np.ix_(ids,ids)], return_inverse=True)
    block = bit.reshape(2,2)
    counts = [int(np.count_nonzero(twin == twin[p,i])) for i in ids]
    assert np.array_equal(double[p], double[n]) and np.array_equal(double[n], double[n+1])

    # Restore M15's original permutation only after the new tables exist.
    tags, *_ = encode(bound, make())
    missing = tags[edit['missing']]
    label = int(tags[p]+missing[0]-missing[2])
    tags = np.r_[tags, label]
    def named(e):
        return tags[list(e)].tolist()
    tri = {tuple(sorted(named(row))) for row in old}
    numbers = set(tags[:-1].tolist())
    wanted = {(a,a+d,a+6) for a in numbers for d in (2,4)
              if a+d in numbers and a+6 in numbers}
    assert tri <= wanted and len(wanted - tri) == 1
    x,v = np.array(get(f'M16/fork{n}.json')['axes'])
    delta = []
    for z, s, endpoint in zip((3*x-v,3*x-2*v,2*x-v), fresh, missing):
        i = int(np.flatnonzero(tags == endpoint)[0])
        z = np.r_[z, z[p]+z[i]-z[edit['missing'][2]]]
        sums = np.add.outer(z,z)
        reps = np.unique(s, return_index=True)[1]
        assert np.array_equal(sums, sums.ravel()[reps][s])
        delta.append(len(reps)-len(np.unique(sums)))
    out = dict(n=n, flip=flip, after=extra, row=p, twin=n, mismatch=mismatch,
               block=(block ^ block[0,0]).tolist(), counts=counts, surplus=delta,
               classes=[int(a.max()+1) for a in [base[2], twin, double]],
               names=dict(swap=[named(flip[key]) for key in ('remove','insert')],
                          row=int(tags[p]), added=label, gained=list(map(named, extra)),
                          triplets=[len(tri), len(wanted)]))
    print(n, out['names'], out['block'], out['classes'], flush=True)
    return out


if __name__ == '__main__':
    tmp = Path(sys.argv[1])
    save(tmp/'readout.json', [read(tmp, n, b) for n,b in ((563,4096),(1899,16384))])
