"""Recover an additive alphabet from anonymous coincidence observations."""
from pathlib import Path
import json
import sys
from functools import reduce
from operator import xor

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'M07'
sys.path.insert(0,str(OLD))
from words import tokens, search, BANK
sys.path.pop(0)
ADDRESSES = json.loads((OLD/'alphabet.json').read_text())
PRIME = ADDRESSES['11110110001']


def corpus(n):
    data = {}
    raw = {k:search.raw_tape(n, [g for i,g in enumerate(BANK) if k >> i & 1])
           for k in {p[-1] for _,p in tokens()}}
    old,graph = None,None
    for key,(e,j,op,mask) in sorted(tokens(),key=lambda pair:pair[1]):
        if (e,j)!=old:
            old,graph = (e,j),None
            graph = list(search.events(n,e,j))
        data[ADDRESSES[key]] = search.bits(search.apply(raw[mask],graph,op))
    return sorted(data), [data[k] for k in sorted(data)]


def indices(word):
    while word:
        lo = word & -word
        yield lo.bit_length()-1
        word ^= lo


def insert(rows, v):
    while v:
        k = v.bit_length()-1
        if k not in rows:
            rows[k] = v
            return True
        v ^= rows[k]
    return False


def coordinates(n, rows):
    codes, free = [], []
    for i in range(n):
        if i in rows:
            codes.append(reduce(xor,(codes[j] for j in indices(rows[i] ^ (1<<i))),0))
        else:
            codes.append(1<<len(free))
            free.append(i)
    return codes, free


def triples(words):
    index = {w:i for i,w in enumerate(words)}
    for i,x in enumerate(words):
        for j,y in enumerate(words[:i]):
            k = index.get(x^y)
            if k is not None and k<j:
                yield (1<<i)|(1<<j)|(1<<k)


def pairs(words, rows):
    # Map each observed sum to the first occurrence. Keep only independent ties.
    first, basis = {}, []
    hits = 0
    units = [1<<i for i in range(len(words))]
    for i,x in enumerate(words):
        for j,y in enumerate(words[:i]):
            code = (i<<11) | j
            sig = x^y
            if sig in first:
                hits += 1
                other = first[sig]
                rel = units[i]^units[j]^units[other>>11]^units[other&2047]
                if insert(rows,rel):
                    basis.append(rel)
            else:
                first[sig] = code
    return hits, basis


def dependencies(columns):
    rows = {}
    out = []
    for i,x in enumerate(columns):
        v = 1<<i
        while x:
            k = x.bit_length()-1
            if k not in rows:
                rows[k] = x,v
                break
            dx,dv = rows[k]
            x ^= dx
            v ^= dv
        if not x:
            out.append(v)
    return out



def build(words):
    assert words[0]==0 and len(words)==len(set(words))
    rows = {0:1}
    chosen = []
    count = 0
    for v in triples(words):
        count += 1
        if insert(rows,v):
            chosen.append(v)
    three = coordinates(len(words),rows)
    hits,extra = pairs(words,rows)
    four = coordinates(len(words),rows)
    return three,four,chosen+extra,dict(triples=count,pair_ties=hits,tri_basis=len(chosen),quad_basis=len(extra))


def unconstrained(words):
    return coordinates(len(words),{x.bit_length()-1:x for x in dependencies(words)})


def residual(words, model):
    codes,free=model
    return [w^reduce(xor,(words[free[j]] for j in indices(c)),0) for w,c in zip(words,codes)]


def combine(words):
    out = 0
    for w in words:
        out |= w
    return out
