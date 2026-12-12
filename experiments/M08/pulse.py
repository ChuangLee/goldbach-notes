"""Identify a hidden address on the guard bits alone, without refill."""
import json
from itertools import combinations
from collections import Counter,defaultdict
from atlas import HERE, corpus, indices, residual, combine, PRIME
from detect import CALIB
from probe import Panel


def learn(examples,width):
    for k in range(1,width+1):
        gates=[]
        for cells in combinations(range(width),k):
            mask = sum(1<<i for i in cells)
            table = {}
            for x,y in examples:
                if table.setdefault(x & mask,y)!=y:
                    break
            else:
                gates.append([mask,sorted(v for v,b in table.items() if b)])
        if gates:
            return gates
    raise ValueError('nonfunctional')


def main():
    p = Panel()
    ids,w = corpus(CALIB)
    m = ([p.masks[k] for k in ids],[ids.index(k) for k in p.free])
    d = residual(w,m)
    g = [ids.index(k) for k in p.guards]
    samples = [(sum(((d[i]>>j)&1)<<k for k,i in enumerate(g)),(d[ids.index(PRIME)]>>j)&1)
               for j in indices(combine(d))]
    examples = sorted(set([(0,0)]+samples))
    gates = learn(examples,len(g))
    model = dict(target=PRIME, guards=p.guards, examples=len(examples), gates=gates)
    (HERE/'pulse.json').write_text(json.dumps(model,separators=(',',':'))+'\n')
    events = json.loads((HERE/'events.json').read_text())
    misses = []
    for n,x,y in events:
        guess = sum((x&mask) in ones for mask,ones in gates)*2>len(gates)
        if guess!=y:
            misses.append(n)
    print('gates',len(gates),'size',gates[0][0].bit_count(),'errors',len(misses))
    stats = dict(events=len(events),multi=sum(x.bit_count()>=2 for n,x,y in events),
                 silent=[n for n,x,y in events if not x],target_errors=len(misses),
                 first=misses[:6], target_positive=sum(y for n,x,y in events),
                 target_singletons=sum(y for n,x,y in events if x.bit_count()==1))
    (HERE/'pulse-test.json').write_text(json.dumps(stats,separators=(',',':'))+'\n')


if __name__=='__main__':
    main()
