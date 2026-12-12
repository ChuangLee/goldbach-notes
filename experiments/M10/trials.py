"""Probe policies on a chosen extension band. No observations from this band in fit."""
from collections import Counter
import sys

import numpy as np
from learn import HERE, KEYS, Tree, array, cover, ghosts, history, records, shared, train, words
from machine import HIDDEN, PULSE

N = len(KEYS)
PULSE_MASK = sum(1<<i for i in PULSE)


def queries(tree, data, cut, end):
    counts = data[:,64+cut-12:64+end-12].sum(axis=1)
    seq = []
    for word, count in zip(words(data),counts):
        if count:
            t = tree.route(word)
            seq.append((t,word^tree.words[t],int(count),bool(((word&PULSE_MASK).bit_count()^word>>HIDDEN)&1)))
    return seq


def score(tree, queries, guards, details=False):
    masks = [sum(1<<i for i in p) for p in guards]
    reads = [u.bit_count()+len(g) for u,g in zip(tree.used,guards)]
    total = fresh = fired = calls = wrong = bits = hidden = 0
    freq = Counter()
    for t,delta,count,pulse_error in queries:
        total += count
        fresh += bool(delta)*count
        if delta & masks[t]:
            fired += count
            calls += (N-1)*count
            delta = int(pulse_error)<<HIDDEN
        else:
            calls += reads[t]*count
        if delta:
            wrong += count
            bits += count*delta.bit_count()
            hidden += count*(delta>>HIDDEN & 1)
            freq[delta]+=count
    res = dict(total=total,novel=fresh,full=fired,wrong=wrong,bits=bits,hidden=hidden,
               reads=calls,avg=round(calls/total,5))
    if details:
        return res,freq
    return res


def history_pool(data,cut):
    bag = Counter()
    for v,c in history(data,cut):
        bag[v]+=c
    return bag


if __name__=='__main__':
    data = records(sys.argv[1])
    cut = int(sys.argv[2])
    m = train(data,cut)
    q = queries(m,data,cut,cut+2)
    def show(name, guards):
        a = score(m,q,guards)
        print(name, a['wrong'],a['bits'],a['hidden'],a['avg'],flush=True)
    pool = history_pool(data,cut)
    saved = cover(pool,80)
    for width in [0,4,8,12,16,24,32,50]:
        show(str(width),shared(m,saved[:width]))
    g = ghosts(m,sys.argv[3:])
    for v in [1,4,8,16,32]:
        plans = [cover(lookup,v) for lookup in g]
        show('ghost'+str(v), plans)
