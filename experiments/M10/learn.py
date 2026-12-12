"""Learn a code by folding whole observed states, then predicting unseen branches."""
from base64 import b85encode
from collections import Counter
import json
import lzma

import numpy as np

from machine import HERE, HIDDEN, path

KEYS = sorted(json.loads((HERE.parent/'M07/alphabet.json').read_text()).values())
BLOCKED = (HIDDEN,1953)
PROBES = np.array([i for i in KEYS if i not in BLOCKED])
LIMIT = 24


def records(filename):
    return np.memmap(filename,dtype='<u4',mode='r').reshape(-1,96)


def words(r):
    return [int.from_bytes(row.tobytes(),'little') for row in r[:,:64]]


def packed(items):
    return np.frombuffer(b''.join(v.to_bytes(256,'little') for v in items),np.uint8).reshape(-1,256)


def array(items):
    return np.unpackbits(packed(items),axis=1,bitorder='little')


class Tree:
    def __init__(self, pool, mass):
        self.words = pool
        self.tree = []
        self.used = [0]*len(pool)
        self.freq = np.asarray(mass,dtype=np.int64)
        digits = array(pool)
        def split(rows, used):
            if len(rows)==1:
                self.used[rows[0]] = used
                return ~int(rows[0])
            v = digits[rows]
            f = self.freq[rows]
            raw = np.einsum('ij,i->j',v,f,dtype=np.int64)
            p = np.minimum(raw,f.sum()-raw)
            p[list(BLOCKED)] = 0
            if p.max()==0:
                raise ValueError('collision outside hidden address')
            i = int(p.argmax())
            k = len(self.tree)
            self.tree.append(None)
            test = v[:,i] > 0
            self.tree[k] = [i,split(rows[~test],used|1<<i),split(rows[test],used|1<<i)]
            return k
        split(np.arange(len(pool)),0)

    def route(self, value):
        return path(self.tree,value)

    def export(self):
        data = packed(self.words).tobytes()
        return dict(keys=KEYS,tree=self.tree,
                    blob=b85encode(lzma.compress(data,preset=3)).decode())


def train(rows, cut=LIMIT):
    h = rows[:,64:64+cut-12].sum(axis=1)
    assert h.sum()==(1<<(cut-1))-1
    raw = words(rows)
    ids = np.flatnonzero(h)
    return Tree([raw[k] for k in ids],h[ids])


def history(rows,limit=LIMIT):
    # Innovations from earlier prefixes are the input tokens for a second policy.
    ws = words(rows)
    for cut in range(14,limit,2):
        h = rows[:,64:64+cut-12].sum(axis=1)
        live = rows[:,64+cut-12:64+cut-10].sum(axis=1)
        model = train(rows,cut)
        for i in np.flatnonzero((h==0)&(live>0)):
            g = model.words[model.route(ws[i])]
            yield ws[i]^g,int(live[i])


def cover(diffs, cap, forbidden=0):
    if not diffs or not cap:
        return []
    bits = array(diffs)
    mass = np.fromiter(diffs.values(),np.int64)
    mass[[bool(d&forbidden) for d in diffs]] = 0
    result = []
    while len(result)<cap and len(mass)>0:
        votes = np.einsum('ij,i->j',bits,mass,dtype=np.int64)
        votes[list(BLOCKED)] = 0
        i = int(votes.argmax())
        if not votes[i]:
            break
        result.append(i)
        left = bits[:,i]==0
        bits, mass = bits[left],mass[left]
    return result


def legacy():
    miss = json.loads((HERE.parent/'M09/miss.json').read_text())
    return Counter({int(v,16):c for v,c in miss})


def ghosts(tree, files):
    out = [Counter() for _ in tree.words]
    for f in files:
        data = records(f)
        for word in words(data):
            i = tree.route(word)
            d = word ^ tree.words[i]
            if d:
                out[i][d] += 1
    return out


def shared(tree, guard):
    return [[i for i in guard if not mask>>i & 1] for mask in tree.used]
