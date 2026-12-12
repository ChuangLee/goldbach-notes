"""One-hop machines learned from window queries. No sieve labels in this module."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import runpy

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / 'M05'
VM = runpy.run_path(str(OLD / 'run.py'))
PARENTS = json.loads((OLD / 'program.json').read_text())['solutions']
BANK = sorted({tuple(g) for p in PARENTS for g in p[2]})
H = (0, 2, 6, 12, 20, 26, 30, 32, 36, 42, 48, 50, 56, 60, 68, 72, 78, 86,
     90, 92, 98, 102, 110, 116, 120, 126, 132, 138, 140, 146, 152, 156,
     158, 162, 168, 170, 176, 180, 182, 186)
TRAIN = 4095
TABLES = [bytes((code >> i) & 1 for i in range(4)) for code in range(16)]


def events(n, e, j):
    for src in range(3, n+1, 2):
        for dst in VM['edges'](src, n, e, j):
            yield src, dst


def apply(raw, graph, code):
    # Only a target state can change. A source always reads the frozen input.
    state, table = raw.copy(), TABLES[code]
    for src, dst in graph:
        state[dst] = table[2*state[dst] + raw[src]]
    return state


def bits(v):
    return int(''.join('01'[x] for x in reversed(v[3::2])), 2)


def raw_tape(n, genes):
    return VM['generate'](n, [0, 0, genes])


def library(n=TRAIN):
    inputs = []
    for k in range(1, len(BANK)+1):
        for genes in combinations(BANK, k):
            inputs.append((genes, raw_tape(n, genes)))
    grouped = defaultdict(list)
    for e in range(7):
        for j in range(9):
            graph = list(events(n, e, j))
            for genes, raw in inputs:
                for code in range(16):
                    grouped[bits(apply(raw, graph, code))].append((e, j, code, genes))
    return grouped


@lru_cache(None)
def observe(word, mode):
    if mode == 'cell':
        return word
    offsets = H[:-1] if mode == 'cut' else H
    any_hit = many = parity = 0
    for h in offsets:
        x = word >> (h//2)
        many |= any_hit & x
        any_hit |= x
        parity ^= x
    return (many if mode == 'two' else parity) & ((1 << ((TRAIN-max(offsets)-1)//2))-1)


def choose(pool, mode, used):
    # Add bit planes to count votes at all translations. An unused error
    # credit grants two extra votes. No access to the teacher here.
    planes, size = [], 0
    for w, credit in pool.items():
        for _ in range(1+2*credit):
            mask = observe(w, mode)
            size += 1
            j = 0
            while mask:
                if j == len(planes):
                    planes.append(0)
                planes[j], mask = planes[j] ^ mask, planes[j] & mask
                j += 1
    best, index = 0, None
    for i in range(max((x.bit_length() for x in planes), default=0)):
        if (mode, i) in used:
            continue
        count = sum(((x >> i) & 1) << j for j, x in enumerate(planes))
        balance = min(count, size-count)
        if balance > best:
            best, index = balance, i
            if best == size//2:
                break
    return index


@lru_cache(None)
def work(e, j):
    return sum(1 for _ in events(TRAIN, e, j))


def cost(program):
    e, j, code, genes = program
    table = TABLES[code]
    reads = table[0] != table[1] or table[2] != table[3]
    return (work(e, j), reads, len(genes), code.bit_count(), e+j, program)


def learn(grouped, modes, query, budget=0):
    pool = dict.fromkeys(grouped, budget)
    transcript, used = [], set()
    while len(pool) > 1:
        for mode in modes:
            i = choose(pool, mode, used)
            if i is not None:
                break
        else:
            break
        used.add((mode, i))
        at = 3+2*i
        bit = query(mode, at, len(transcript))
        next_pool = {}
        for word, credit in pool.items():
            left = credit - (((observe(word, mode) >> i) & 1) != bit)
            if left >= 0:
                next_pool[word] = left
        pool = next_pool
        transcript.append([mode, at, bit, len(pool)])
    programs = sorted((p for w in pool for p in grouped[w]), key=cost)
    return dict(queries=transcript, words=len(pool), solutions=len(programs),
                winner=programs[0] if programs else None), programs, list(pool)


def oracle(parent, flip=-1):
    def query(mode, start, step):
        if mode == 'cell':
            return parent[start] ^ (step == flip)
        offsets = H[:-1] if mode == 'cut' else H
        count = sum(parent[start+h] for h in offsets)
        bit = int(count >= 2) if mode == 'two' else count % 2
        return bit ^ (step == flip)
    return query


def compile_model(grouped):
    parent = VM['generate'](TRAIN, PARENTS[0])
    assert parent == VM['generate'](TRAIN, PARENTS[1])
    records = {}
    for mode in ('two', 'cell', 'parity'):
        records[mode], _, pool = learn(grouped, [mode], oracle(parent))
    records['parity']['pair_distance'] = (pool[0]^pool[1]).bit_count() if len(pool)==2 else None
    modes = ['parity', 'cut']
    rec, programs, _ = learn(grouped, modes, oracle(parent))
    records['adaptive'] = rec
    robust, _, _ = learn(grouped, modes, oracle(parent), budget=1)
    records['robust'] = robust
    trials = []
    for step in range(len(robust['queries'])):
        r, _, _ = learn(grouped, modes, oracle(parent, step), budget=1)
        trials.append([step, len(r['queries']), r['words'], int(r['winner'] == rec['winner'])])
    return dict(train=TRAIN, H=H, programs=sum(map(len, grouped.values())),
                words=len(grouped), modes=records, single_flip=trials,
                survivors=programs, winner=rec['winner'])


def generate(n, model):
    e, j, code, genes = model
    return apply(raw_tape(n, genes), events(n, e, j), code)
