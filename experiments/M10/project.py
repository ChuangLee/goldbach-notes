"""Search projections in a restricted anonymous alphabet. Keep counterexamples as instructions."""
import sys

import numpy as np

from learn import HERE
sys.path.insert(0,str(HERE.parent/'M09'))
from stream import ADDRESSES,tokens
LABELS = {ADDRESSES[tag]:v for tag,v in tokens()}


def allow(i):
    e,j,op,mask=LABELS[i]
    return mask not in (7,10,13) and e!=1 and (e!=2 or j==0) and op in (6,9)


def obligations(x,y):
    # Each pair of opposite labels must separate at one or more queried bits.
    p = np.unique(x[y],axis=0)
    q = np.unique(x[~y],axis=0)
    return np.concatenate([q^a for a in p])


def antichain(rows):
    if not rows.any(axis=1).all():
        raise ValueError('unresolved pairs in the input')
    blocks = np.packbits(rows,axis=1,bitorder='little')
    vocab = set(int.from_bytes(r.tobytes(),'little') for r in blocks)
    core=[]
    for mask in sorted(vocab,key=lambda m:(m.bit_count(),m)):
        if not any(a&mask==a for a in core):
            core.append(mask)
    return core


def bits(word):
    while word:
        bit=word & -word
        yield bit.bit_length()-1
        word ^= bit


def solutions(core, n, budget):
    covers = [0]*n
    for k,event in enumerate(core):
        for i in bits(event):
            covers[i] |= 1<<k
    def dfs(active, todo, left):
        if not active:
            yield ()
            return
        if not left:
            return
        first = (active & -active).bit_length()-1
        for i in bits(core[first]&todo):
            todo ^= 1<<i
            rest = active & ~covers[i]
            if left==1 and rest:
                continue
            for path in dfs(rest,todo,left-1):
                yield (i,*path)
    return dfs((1<<len(core))-1,(1<<n)-1,budget)
