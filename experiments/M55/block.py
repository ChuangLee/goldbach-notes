"""Look below the November 2011 example via W in an arithmetic progression."""
from random import Random
from search import seed, odds, hit, rows, crt

OLD = 2795935116574469638


def optimize(s,y,R,weight,restarts):
    """Local changes to a residue can restore rows discarded at an earlier q."""
    rr = list(rows(s,3*R))
    qs = odds(y)
    m = [[sum(1<<j for j,(_,a,x) in enumerate(rr) if hit(s,w,a,x,q))
          for w in range(q)] for q in qs]
    edge = sum(1<<j for j,(_,a,x) in enumerate(rr) if not a)
    full = (1<<len(rr))-1
    score = lambda u: u.bit_count()+(weight-1)*(u&edge).bit_count()
    rng = Random(55)
    todo = list(range(len(qs)))
    table = set()
    for _ in range(restarts):
        labels = [rng.randrange(q) for q in qs]
        changed = True
        while changed:
            changed = False
            rng.shuffle(todo)
            for i in todo:
                free = full
                for j,v in enumerate(labels):
                    if j!=i:
                        free &= ~m[j][v]
                w = min(range(qs[i]),key=lambda v: score(free & ~m[i][v]))
                if labels[i]!=w:
                    changed = True
                    labels[i]=w
            u = free & ~m[i][labels[i]]
        table.add((score(u),tuple(labels)))
    return sorted(table)


def block(s, y, R, weight, lo, hi, count=4, labels=None):
    if labels is None:
        (base,period),trace,rr = seed(s,y,3*R,weight)
    else:
        qs = odds(y)
        base,period = crt(qs,labels)
        trace = []
        rr = list(rows(s,3*R))
        for q,w in zip(qs,labels,strict=True):
            rr = [(t,a,x) for t,a,x in rr if not hit(s,w,a,x,q)]
            e = sum(a==0 for t,a,x in rr)
            trace.append([q,w,e,len(rr)-e])
    start = -((3*base+s-lo)//(3*period))
    w0 = base+start*period
    size = 1+(hi-1-3*w0-s)//(3*period)
    assert 0 < size < 8000000 and w0>3*R+2000
    # Segmented sieve in the index direction. Every remaining edge has a prime x.
    alive = bytearray(b'\1')*size
    primes = [q for q in odds(997) if q>y]
    roots = [(q,pow(3*period,-1,q)) for q in primes]
    rest = []
    for t,a,x in rr:
        if a:
            rest.append((a,x))
            continue
        if alive.count(1)<3000:
            rest.append((0,x))
            continue
        unblocked = alive.copy()
        for q,j in roots:
            k = (x-s-3*w0)*j%q
            if k<size:
                unblocked[k::q] = bytes(1+(size-1-k)//q)
        k = unblocked.find(b'\1')
        while k>=0:
            z = 3*(w0+k*period)+s-x
            if pow(2,z-1,z)==1:
                alive[k]=0
            k=unblocked.find(b'\1',k+1)
    # Check the few remaining shifts in scalar mode.
    from search import unresolved
    found = []
    for k,b in enumerate(alive):
        if not b:
            continue
        w = w0+k*period
        n = 3*w+s
        if not any((not a or unresolved(a*w+x)) and unresolved((3-a)*w+s-x)
                   for a,x in sorted(rest)):
            found.append([k,str(n)])
            if len(found)==count:
                break
    return dict(s=s,y=y,R=R,weight=weight,lo=str(lo),hi=str(hi),base=base,period=period,
                trace=trace,start=start,size=size,scalar=alive.count(1),found=found)


def explore():
    # Replay the search below the November 2011 sample, including the empty seeds.
    history = []
    for r in [2700,2660,2800,2900,3000]:
        history.append(block(2,31,r,6,2**61,OLD))
        if history[-1]['found']:
            return history
    for score,labels in optimize(2,31,2660,6,1500)[:4]:
        d = block(2,31,2660,6,2**61,OLD,labels=labels)
        d['score'] = score
        history.append(d)
        if d['found']:
            return history
    raise ArithmeticError('no witnesses')
