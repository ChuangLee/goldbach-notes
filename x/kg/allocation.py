"""Linear repair with per-column costs and capacities, three-row case.

The exchange graph uses clones (helper index, copy number). Each color
is a vector matroid of evaluations. The minimum-cost union basis for a
fixed number of chains follows from the ordinary matroid greedy theorem.
"""
from collections import deque
from amplify import _forms, _project, _realize


def _evaluations(f, points, s):
    return {i: _forms(f,x,y,s) + [f.mul(g,w) for w in _forms(f,x,y,s-1)]
            for i,x,y,g in points}


def _exchange(f, maps, parts, sources):
    """Find a shortest augmenting path or give the reachable clone set."""
    queue = deque(sources)
    seen = {item:None for item in queue}
    while queue:
        x = queue.popleft()
        for j,(table,part) in enumerate(zip(maps,parts)):
            if x in part:
                continue
            coeff = f.solve([table[i] for i,_ in part],table[x[0]])
            if coeff is None:
                # Move each displaced clone to its next color, in reverse.
                while True:
                    parts[j].append(x)
                    if seen[x] is None:
                        return True, set()
                    prev,j = seen[x]
                    parts[j].remove(x)
                    x = prev
            for item,a in zip(part,coeff):
                if a and item not in seen:
                    seen[item] = (x,j)
                    queue.append(item)
    return False,set(seen)


def _pack(f, points, sizes, cap, price):
    """Greedy over a union matroid, including a directly verifiable bad cut."""
    needed = sum(2*s+1 for s in sizes)
    tables = {s:_evaluations(f,points,s) for s in set(sizes)}
    maps = [tables[s] for s in sizes]
    parts = [[] for _ in sizes]
    b = len(sizes)
    taken,unused = 0,[]
    indices = sorted((pt[0] for pt in points),key=lambda i:(price[i],i))
    for i in indices:
        for j in range(min(cap[i],b)):
            clone = (i,j)
            if _exchange(f,maps,parts,[clone])[0]:
                taken += 1
                if taken == needed:
                    bases = [[i for i,_ in row] for row in parts]
                    for base,table,s in zip(bases,maps,sizes):
                        if f.rank([table[i] for i in base]) != 2*s+1:
                            raise ArithmeticError('invalid interpolation basis')
                    return dict(sizes=sizes,bases=bases,
                                price=sum(price[i] for row in bases for i in row),
                                downloads=needed)
            else:
                unused.append(clone)
    augment,seen = _exchange(f,maps,parts,unused)
    if augment:
        raise ArithmeticError('failed augmentation check')
    # For a helper at its full b uses, unused clones can be put on the
    # inside. They have identical vectors in each of the b summands.
    inside = {i for i,_ in seen} | {i for i in indices if cap[i] > b}
    outside = sum(cap[i] for i in indices if i not in inside)
    ranks = [f.rank([table[i] for i in inside]) for table in maps]
    if outside + sum(ranks) != taken or taken >= needed:
        raise ArithmeticError('invalid blocking cut')
    return dict(sizes=sizes,cut=sorted(inside),outside=outside,ranks=ranks,
                available=taken,required=needed)


def _vector(doc,key,n,default):
    seq = doc.get(key,[default]*n)
    if not isinstance(seq,list) or len(seq)!=n or any(type(x) is not int or x<0 for x in seq):
        raise ValueError(key+' must give a nonnegative integer for each column')
    return seq


def allocate(f, cols, target, r, k, doc):
    n = len(cols)
    cap = _vector(doc,'capacities',n,r)
    price = _vector(doc,'prices',n,1)
    points = _project(f,cols,target,keep_copies=True)
    where = {a[0]:a for a in points}
    total = sum(cap[i] for i in where)
    attempts = []
    best = None
    # For fixed chain count a balanced list suffices, even when prices vary.
    for b in range((r+k-1)//k, min(r,total-2*r)+1):
        length, rem = divmod(r,b)
        sizes = [length+1]*rem + [length]*(b-rem)
        trial = _pack(f,points,sizes,cap,price)
        attempts.append(trial)
        if 'price' in trial and (best is None or trial['price'] < best['price']):
            best = trial
        if best and len(set(price)) == 1:
            break
    out = dict(feasible=best is not None,capacity=total,minimum_count=2*r+(r+k-1)//k,
               attempts=attempts)
    if best:
        loads = [0]*n
        blocks = []
        for size,base in zip(best['sizes'],best['bases']):
            for i in base:
                loads[i] += 1
            blocks.append(dict(_realize(f,cols,target,[where[i] for i in base],size),repeat=1))
        if any(a>c for a,c in zip(loads,cap)):
            raise ArithmeticError('capacity overrun')
        out.update(loads=loads,price=best['price'],downloads=best['downloads'],
                   construction=blocks)
    return out
