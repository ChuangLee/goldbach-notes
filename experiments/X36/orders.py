"""Which layouts suffice to determine the entire space of optimal priorities?"""
from collections import Counter
from itertools import permutations
from functools import reduce
from operator import and_
from policies import read,emit,compile_graph,exposure
import cue

ORDERS=[''.join(u) for u in permutations('12356')]
FULL=(1<<len(ORDERS))-1


def accepted(v):
    return [k for j,k in enumerate(ORDERS) if v>>j&1]


def summary(masks):
    # Equal constraints are interchangeable. Preserve all their addresses.
    grouped={}
    for i,v in enumerate(masks):
        for j,b in enumerate(v):
            grouped.setdefault(b,[]).append([i,j])
    rows=sorted(grouped)
    common=reduce(and_,rows,FULL)
    table={k:[[f'g{j}' for j,v in enumerate(rows) if v>>i&1],[]]
           for i,k in enumerate(ORDERS)}
    triggers=[f'g{j}' for j in range(len(rows))]
    result=cue.compile_table(table,triggers,triggers)
    assert result['match']==accepted(common)
    rules=result['identify'] if common else result['conflict']
    for keys,proof in rules:
        assert reduce(and_,(rows[int(t[1:])] for t in keys),FULL)==common
        for k,w in proof.items():
            assert (k not in table[w][0] and set(keys)-{k}<=set(table[w][0]))
    return dict(survive=accepted(common),by_prior=[accepted(reduce(and_,p,FULL)) for p in zip(*masks)],
                classes=[dict(mask=hex(b),rows=grouped[b]) for b in rows],keys=rules)


def run():
    main,extra,old=exposure()
    n=len(extra)
    raw=compile_graph(extra,orders=True)[2:]
    assert len(raw)==3*n and all(len(t)==120 for t in raw)
    masks=[[int(raw[i+n*j],2) for j in range(3)] for i in range(n)]
    plans=read('policies')['entries']
    original=ORDERS.index('16325')
    for g,t in zip(plans,masks):
        for p,q in zip(g['prices'],t):
            assert bool(q>>original&1)==(p['loss'][0]==p['loss'][3])
    cuts={}
    for key,x in [('orbit',37),('main',len(main)),('extended',n)]:
        out=cuts[key]=summary(masks[:x])
        print(key,len(out['survive']),out['survive'][:4],len(out['classes']),out['keys'][:2])
    first=cuts['orbit']['survive'][0]
    loss=[[i,j] for i,r in enumerate(masks) for j,v in enumerate(r)
          if not v>>ORDERS.index(first)&1]
    print(first,len(loss),loss[:4])
    emit('orders',dict(cuts=cuts,first=first,loss=loss))


if __name__=='__main__':
    run()
