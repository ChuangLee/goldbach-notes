"""Fit the observation program on the M06 codebook only."""
from random import Random
from fit import eliminate, learn, address
from words import tapes, tokens, multiply, prepare, stage, mix

TRAIN = 4095
SOURCE = (2,32)


def mixes(columns):
    out = [[0]*len(columns[0])]
    for col in columns:
        out.extend([[a^b for a,b in zip(prev,col)] for prev in out])
    return out


def profile(data):
    # All nonzero unequal masks. Gray order updates the left register.
    raw = list(zip(*(v[1] for v in data)))
    linear = mixes(raw)
    full = [i for i,v in enumerate(linear) if len(set(v)) == len(data)]
    stretched = list(zip(*(v[0] for v in data)))
    basis = [[None]*8 for _ in range(8)]
    for i in range(8):
        for j in range(i,8):
            basis[i][j] = basis[j][i] = [multiply(a,b,256) for a,b in zip(stretched[i],stretched[j])]
    left = [[0]*len(data)]*8
    last = 0
    scores = []
    for k in range(1,256):
        a = k^(k>>1)
        idx = (a^last).bit_length()-1
        last = a
        for i,col in enumerate(basis[idx]):
            left[i] = [x^y for x,y in zip(left[i],col)]
        for b,vals in enumerate(mixes(left)):
            if b>a:
                scores.append((len(set(vals)),a,b))
    source = basis[1][5]
    fused = [len({x^y for x,y in zip(v,source)}) for v in linear]
    return dict(linear_full=full, seed=len(set(source)), products=len(scores),
                best=max(scores), seed_full=[i for i,n in enumerate(fused) if n==len(data)])


def synthesize(data, first, seed=77):
    # Grow a cascade. Keep the largest gain in rank, then the fewest taps.
    rng = Random(seed)
    flat, reg = [0]*len(data), [0]*len(data)
    path, trace = [], []
    for level in range(5):
        choices = [first] if not level else [tuple(rng.sample(range(1,256),3)) for _ in range(5)]
        trials = []
        for op in choices:
            nxt = [stage(row,v,op,256) for row,v in zip(data,reg)]
            z = [x | (y << (level*256)) for x,y in zip(flat,nxt)]
            trials.append((-len(eliminate(z,0)),sum(t.bit_count() for t in op),op,nxt,z))
        rank, _, op, reg, flat = min(trials)
        path.append(op)
        bank, steps = learn(flat, 11, seed, 12)
        trace.append([op,-rank,steps])
        if steps[-1][2]==0:
            return path,bank,trace,flat
    raise ValueError('capacity exceeded')


def fit():
    names, data = zip(*[(name,prepare(v)) for name,v in tapes(TRAIN,tokens())])
    info = profile(data)
    first = (*SOURCE,info['seed_full'][0])
    ops,bank,trace,rows = synthesize(data,first)
    direct = [mix(d[1],first[2]) for d in data]
    parallel = [sum(stage(d,0,op,256) << (256*j) for j,op in enumerate(ops)) for d in data]
    controls = {}
    for name, inputs in [('linear',direct),('parallel',parallel)]:
        _,steps = learn(inputs,11,77,12)
        controls[name] = [len(eliminate(inputs,0)),steps[-1][1]]
    labels = [address(row,bank) for row in rows]
    assert len(set(labels)) == len(names)
    model = dict(width=256,ops=ops,bank=[hex(x) for x in bank])
    return model, dict(profile=info, fit=trace, control=controls), dict(zip(names,labels))


if __name__ == '__main__':
    model, stats, ids = fit()
    print(stats, len(ids))
