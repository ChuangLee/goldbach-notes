"""Frozen arithmetic trial. Preserve the full (V,W) histogram for replay."""
from hashlib import sha256
from itertools import combinations
import json
import numpy as np
from theory import HERE, score, weigh

plan = (HERE/'plan.json').read_bytes()
assert sha256(plan).hexdigest()=='2b4f50016f686494cd0480608cedde0ead0b22685b33731487ea9f09b3edcabb'
PLAN = json.loads(plan)
H = PLAN['h']
n = PLAN['n']
spec = score(n)
words = [format(i,'05b') for i in range(32)]


def sieve(end):
    p = np.ones(end+1,np.int8)
    p[:2] = 0
    for i in range(2,int(end**.5)+1):
        if p[i]:
            p[i*i::i] = 0
    return p


def layout(N):
    lo = N//4
    x = np.arange(lo+(lo%2==0),lo+N//32-4*H,2)
    return x[(np.gcd(x,H)==1)&(np.gcd(N-x,H)==1)]


def select(bits,pattern):
    return np.array(weigh.vector(pattern,n,True))[bits]


def table(terms):
    v,w = np.indices((32,32))
    out = np.zeros_like(v)
    for c,L,R in terms:
        a,b = [sum(16>>i for i in s) for s in (L,R)]
        out += c*((v&a)==a)*((w&b)==b)
    return out


Q = table(spec['terms'])
F = table(score(n,True)['terms'])
RED = {m:table(weigh.solve(dict(spec,weights=m),True)['reduced']) for m in PLAN['weights']}
classes = []
for k in range(n+1):
    level = []
    for sites in combinations(range(n),k):
        rays = weigh.solve(dict(spec,allow=list(sites)))['rays']
        level.append((sites,[[int(s,2) for s in r['states']] for r in rays]))
        assert all(set(r['states'].values())=={1} for r in rays)
    classes.append(level)


def price(totals):
    # Retrospective upper envelope. Separately maximize for each N.
    result = []
    for level in classes:
        best = -1
        for sites,components in level:
            take = [g for g in components if sum(totals[j] for j in g)>0]
            value = sum(sum(totals[j] for j in g) for g in take)
            if value>best:
                best = value
                choice = dict(allow=sites,maximum=int(best),
                              select=sorted(words[i] for g in take for i in g))
        result.append(choice)
    return result


def pack(starts):
    # Equal widths, maximum overlap on one physical position. Greedy packing
    # gives an independent truth count on disjoint selected windows.
    depth = {}
    last = {}
    keep = []
    for i,x in enumerate(starts.tolist()):
        for j in range(5):
            y = x+j*H
            depth[y] = depth.get(y,0)+1
        if x>last.get(x%H,-1):
            keep.append(i)
            last[x%H] = x+4*H
    return max(depth.values(),default=1),keep


def sample(N,p):
    x = layout(N)
    left = sum((1-p[x+i*H])*(16>>i) for i in range(5)).astype(int)
    # Choose the mask before the opposite flags enter.
    chosen = select(left,'1000*')==1
    depth,keep = pack(x[chosen])
    right = sum((1-p[N-x-i*H])*(16>>i) for i in range(5)).astype(int)
    hist = np.bincount(left*32+right,minlength=1024).reshape(32,32)
    values = {}
    for m in PLAN['weights']:
        s = select(np.arange(32),m)[:,None]
        values[m] = dict(count=int((s*hist).sum()),raw=int((s*F*hist).sum()),
                         Q=int((s*Q*hist).sum()),normal=int((RED[m]*hist).sum()))
    total = values['1000*']['Q']
    truth = sum(p[x[chosen]+i*H]*p[N-x[chosen]-i*H] for i in range(5))
    disjoint_truth = int(truth[keep].sum())
    bound = max(0,-(-total//(14*depth)))
    assert int(truth.sum())>=bound
    return dict(N=N,starts=len(x),masks=values,overlap=depth,forced=bound,
                packed=len(keep),truth_packed=disjoint_truth,
                actual_distinct=int(len({int(t+i*H) for t in x[chosen] for i in range(5)
                                         if p[t+i*H]*p[N-t-i*H]})),
                totals=(hist*Q).sum(axis=1).tolist(),
                frontier=price((hist*Q).sum(axis=1)),hist=hist.tolist())


def run():
    t = PLAN['N']
    ns = range(t['base']+t['from'],t['base']+t['to']+1,t['step'])
    p = sieve(ns[-1])
    return [sample(N,p) for N in ns]


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
