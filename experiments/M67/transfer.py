"""One immutable lower polynomial, applied to 128 other even numbers."""
from itertools import product
import sys
from model import dump, read, digest, ROOT
sys.path.insert(0,str(ROOT/'x/kg'))
from trade import invert
from verify import prime


def price():
    den,*p = read('floors')['real'][3]['price']
    assert den==1 and len(p)==81
    words = list(product(range(16),repeat=2))
    masks = [(u,v) for u,v in words if not u&v]
    # Convert to an addition on each of the 16 histograms before observing any N.
    table = [[sum(a for a,(u,v) in zip(p,masks) if v==t and (u|v)&~z==0)
              for z in range(16)] for t in range(16)]
    for x,y in words:
        assert sum(row[(x&(15-t))|(y&t)] for t,row in enumerate(table))<=(x&y).bit_count()
    return table


def cycle(seq):
    from collections import defaultdict
    groups = defaultdict(list)
    for i,a in enumerate(seq):
        groups[a%210].append(i)
    order = list(range(len(seq)))
    for ids in groups.values():
        assert len(ids)>1
        ids.sort(key=lambda i:digest(seq[i]))
        for i,j in zip(ids,ids[1:]+ids[:1]):
            order[i] = j
    assert sorted(order)==list(range(len(seq)))
    assert all(seq[i]!=seq[j] and (seq[i]-seq[j])%210==0 for i,j in enumerate(order))
    return order


def score(N,table,bank=False,block=False):
    lo = N//4
    seq = list(range(lo|1,lo+N//32-630,2))
    cache = {a:prime(a) for i in range(4) for x in seq for a in (x+210*i,N-x-210*i)}
    X = [sum(cache[x+210*i]<<i for i in range(4)) for x in seq]
    Y = [sum(cache[N-x-210*i]<<i for i in range(4)) for x in seq]
    def run(right):
        hist = [[0]*16 for _ in table]
        for x,y in zip(X,right):
            for t,row in enumerate(hist):
                row[(x&(15-t))|(y&t)] += 1
        fixed = sum(a*b for h,c in zip(hist,table) for a,b in zip(h,c))
        if not bank:
            return fixed
        single = max([0]+[-v for x,y,v in invert(hist)['signed']])
        return single,fixed
    if block:
        order = cycle(seq)
        real = run(Y)[0]
        changed = run([Y[j] for j in order])[0]
        sums = {N+a-seq[j] for a,j in zip(seq,order)}
        assert N not in sums and len(sums)>1
        return [N,len(seq),real,changed,len(sums)]
    return [N,len(seq),run(Y),run(Y[1:]+Y[:1])]


def run():
    table = price()
    anchor = score(65580,table)
    assert anchor[2]==24
    result = dict(histogram_prices=table,digest=digest(table),anchor=anchor)
    for offset in (0,2):
        rows = [score(65580+offset+j*210,table) for j in range(1,65)]
        result[str(offset)] = dict(rows=rows,positive=sum(r>0 for _,_,r,c in rows),
            ahead=sum(r>max(0,c) for _,_,r,c in rows),reverse=sum(c>max(0,r) for _,_,r,c in rows),
            maximum=max(r for _,_,r,c in rows),minimum=min(r for _,_,r,c in rows))
        extra = [score(65580+offset+j*210,table,True) for j in range(65,129)]
        result['next'+str(offset)] = dict(rows=extra,
            positive=sum(r>0 for _,_,(r,_),(c,_) in extra),
            positive_roll=sum(c>0 for _,_,(r,_),(c,_) in extra),
            ahead=sum(r>c for _,_,(r,_),(c,_) in extra),
            reverse=sum(r<c for _,_,(r,_),(c,_) in extra),
            fixed_positive=sum(f>0 for _,_,(r,f),(c,_) in extra))
        test = [score(65580+offset+j*210,table,True,True) for j in range(129,193)]
        result['block'+str(offset)] = dict(rows=test,
            positive=sum(r>0 for _,_,r,c,_ in test),
            positive_control=sum(c>0 for _,_,r,c,_ in test),
            ahead=sum(r>c for _,_,r,c,_ in test),reverse=sum(r<c for _,_,r,c,_ in test),
            min_sums=min(s for *_,s in test))
    return result


if __name__=='__main__':
    print(dump(run()))
