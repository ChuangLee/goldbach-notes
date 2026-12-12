"""Learn a second correction alphabet and two sets of probes for the M08 panel."""
import json
from collections import Counter
from functools import reduce
from math import gcd
import sys

from stream import HERE, OLD, READ, load
from atlas import indices

HIDE = 1222
JOINT = READ['plans']['joint']
BASE = READ['free']
TRAIN, LIMIT = 524287, 16777215


def mask(keys):
    return sum(1<<k for k in keys)


def subtract(v, basis):
    for i,row in basis:
        if v>>i & 1:
            v ^= row
    return v


def train(values):
    basis=[]
    for d in sorted(values):
        v = subtract(d,basis)
        if v:
            i = next(k for k in indices(v) if k!=HIDE)
            basis.append([i,v])
    return basis


def guard(values, keys):
    out = keys.copy()
    seen = mask(keys)
    pending = [d for d in values if d and not d & seen]
    while pending:
        counts = Counter(i for d in pending for i in indices(d) if i!=HIDE)
        i = max(sorted(counts),key=counts.get)
        pending = [d for d in pending if not (d>>i & 1)]
        out.append(i)
    return out


def score(test, gate, basis, verify):
    first = mask(gate)
    second = first | mask(verify)
    passes = fires = wrong = bits = target = 0
    misses = []
    calls = len(BASE) + len(gate)
    extra = len(set(verify+gate+[i for i,_ in basis])) - len(gate)
    for v,count in Counter(test.values()).items():
        if first & v:
            fires += count
            v = subtract(v,basis)
            if v & second:
                passes += count
                continue
        if v:
            wrong += count
            bits += count*v.bit_count()
            target += count*((v>>HIDE)&1)
            misses.append([hex(v),count])
    total = (LIMIT-TRAIN)//2
    return dict(gate=len(gate),fires=fires,second=extra,full=passes,wrong=wrong,bits=bits,
                hidden=target,reads=total*calls+fires*extra+passes*(len(READ['codes'])-calls-extra)),misses


def main(fwd, rev, syn):
    f = load(fwd)
    old = {n:d for n,d in f.items() if n<=TRAIN}
    base = set(old.values())
    # Only old errors and artificial worlds train the machine.
    missed = [n for n,v in old.items() if not v&mask(JOINT)]
    assert missed==[178605,464373]
    factor = reduce(gcd,missed)
    reverse = set(load(rev).values())
    random = set(load(syn).values())
    basis = train(base)
    tests = {'base':base, 'reverse':base|reverse, 'mixed':base|reverse|random}
    plans = {}
    for name,cloud in tests.items():
        gate = guard(cloud,JOINT)
        verify = guard({subtract(v,basis) for v in cloud},gate)[len(gate):]
        plans[name]=dict(gate=gate,verify=verify)
    spec = dict(train=TRAIN, factor=factor, basis=[[i,hex(v)] for i,v in basis], plans=plans)
    (HERE/'code.json').write_text(json.dumps(spec,separators=(',',':'))+'\n')
    test = {n:d for n,d in f.items() if n>TRAIN}
    examples = {v for v in test.values() if v not in base}
    missed = {n:v for n,v in test.items() if not v&mask(JOINT)}
    report = dict(columns=(LIMIT-TRAIN)//2, active=len(test), old=len(base), rank=len(basis),
                  novel=len(examples), reversed=len(reverse), reused=len(examples & reverse),
                  multiples=sum(n%factor==0 for n in missed), missed=len(missed),
                  pulse_bad=sum((v>>1222^v>>176^v>>1897)&1 for v in test.values()),
                  original=score(test,JOINT,[],[])[0])
    failures = {}
    for name,plan in plans.items():
        report[name],failures[name]=score(test,basis=basis,**plan)
    (HERE/'scores.json').write_text(json.dumps(report,indent=2)+'\n')
    (HERE/'miss.json').write_text(json.dumps(failures['mixed'],separators=(',',':'))+'\n')
    print(report)


if __name__=='__main__':
    main(*sys.argv[1:])
