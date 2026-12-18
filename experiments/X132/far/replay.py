"""X132. Exact finite tests for occupation, record plateaus, and closed cycles."""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product, pairwise
from pathlib import Path
import json
import random


class Measure:
    """Step density by its jumps, plus atoms."""
    def __init__(self, bands=(), atoms=()):
        d, a = Counter(), Counter()
        for lo, hi, h in bands:
            assert lo <= hi
            d[Q(lo)] += Q(h)
            d[Q(hi)] -= Q(h)
        for y, mass in atoms:
            a[Q(y)] += Q(mass)
        self.d = {k: v for k, v in d.items() if v}
        self.a = {k: v for k, v in a.items() if v}

    def knots(self):
        return sorted(set(self.d) | set(self.a))

    def level(self, y):
        return sum((h for x, h in self.d.items() if x <= y), Q())

    def pieces(self):
        # Ordered from low to high. An atom is encoded as (y,y,amount).
        prev, h = None, Q()
        for y in self.knots():
            if h:
                yield prev, y, h
            if y in self.a:
                yield y, y, self.a[y]
            prev, h = y, h + self.d.get(y, 0)
        assert not h

    def mass(self):
        return sum(self.a.values(), Q()) - sum((k*v for k,v in self.d.items()), Q())

    def __add__(self, other):
        z = Measure()
        for a,b,c in [(self.a, other.a, z.a), (self.d, other.d, z.d)]:
            for k in a.keys() | b.keys():
                v = a.get(k, 0) + b.get(k, 0)
                if v:
                    c[k] = v
        return z

    def __mul__(self, t):
        z = Measure()
        if t:
            z.d = {k:v*t for k,v in self.d.items()}
            z.a = {k:v*t for k,v in self.a.items()}
        return z

    def __sub__(self, other):
        return self + other*(-1)

    def __eq__(self, other):
        return self.d == other.d and self.a == other.a

    def top(self, amount):
        out = Measure()
        for lo, hi, v in reversed(list(self.pieces())):
            if not amount:
                break
            assert v > 0
            if lo == hi:
                out += atom(lo, min(v, amount))
                amount -= min(v, amount)
            else:
                size = min((hi-lo)*v, amount)
                out += band(hi-size/v, hi, v)
                amount -= size
        assert not amount
        return out


def band(a, b, weight=1):
    return Measure([(a, b, weight)])


def atom(y, mass):
    return Measure(atoms=[(y, mass)])


def total(ms):
    return sum(ms, Measure())


def trace(rows, tops, height, ascent=Q(1,2), split=Q(1,2)):
    """Reconstruct a real piecewise linear profile, including flat stretches."""
    path = [(Q(), Q())]

    def append(y, size):
        assert size >= 0
        if size:
            path.append((path[-1][0]+size, y))

    for row, d in zip(rows, tops):
        append(d, (d-path[-1][1])*ascent)
        parts = list(row.pieces())
        for back, share in [(True, split), (False, 1-split)]:
            for a,b,v in (reversed(parts) if back else parts):
                assert path[-1][1] == (b if back else a)
                append(a if back else b, v*((b-a) or 1)*share)
    append(height, (height-path[-1][1])*ascent)
    return path


def read(path):
    """No use of the original valley partition, assigned cycles, or inverse densities."""
    H, F, S = Measure(), Measure(), Q()
    peak = path[0][1]
    for (x,a),(y,b) in pairwise(path):
        size = y-x
        assert size > 0
        S = max(S, abs(b-a)/size)
        H += (band(min(a,b), max(a,b), size/abs(b-a)) if a != b else atom(a,size))
        if b <= peak:
            F += atom(peak,size)
        else:
            rate = size/(b-a)
            F += atom(peak,(peak-a)*rate) + band(peak,b,rate)
            peak = b
    return H,F,S


def prefix(path, x, speed):
    """Apply the prefix sweep on a single valley with equal endpoint heights."""
    p = [(u,y) for u,y in path if u <= x]
    if p[-1][0] != x:
        a,b = p[-1]
        c,d = path[len(p)]
        p.append((x, b + (d-b)*(x-a)/(c-a)))
    low = min(y for u,y in p)
    end = p[-1][1]
    down = read(p)[0] - band(low, end, Q(1,speed))
    result = [p[0]]
    for a,b,v in reversed(list(down.pieces())):
        assert result[-1][1] == b and v > 0
        result.append((result[-1][0]+v*((b-a) or 1),a))
    if low < end:
        assert result[-1][0]+(end-low)/speed == x
        result.append((x,end))
    assert result[-1] == p[-1]
    return result + path[len(p)-(p[-1] not in path):]


def stationary(columns):
    """Pick a closed class and solve for its stationary current over Q."""
    def reach(j):
        known = {j}
        while True:
            new = known | {i for k in known for i,w in columns[k].items() if w}
            if new == known:
                return sorted(known)
            known = new

    ids = min((reach(j) for j in columns), key=lambda s:(len(s),s))
    rows = [[columns[j].get(i,Q()) - int(i==j) for j in ids] + [Q()] for i in ids[1:]]
    rows.append([Q(1)]*(len(ids)+1))
    for k in range(len(ids)):
        i = next(i for i in range(k,len(ids)) if rows[i][k])
        rows[k], rows[i] = rows[i], rows[k]
        rows[k] = [x/rows[k][k] for x in rows[k]]
        for i in range(len(ids)):
            if i != k:
                rows[i] = [x-rows[i][k]*y for x,y in zip(rows[i],rows[k])]
    result = {j:r[-1] for j,r in zip(ids,rows)}
    assert all(x>0 for x in result.values())
    for i in columns:
        assert result.get(i,0) == sum(v*columns[j].get(i,0) for j,v in result.items())
    return result


def exchange(A, B, tops, end):
    """One side to midpoint by descending heights, as in RESULTS.md."""
    assert total(A) == total(B)
    assert [a.mass() for a in A] == [b.mass() for b in B]
    points = sorted({x for row in A+B for x in row.knots()})
    current = list(A)
    inbox = [[] for _ in A]
    for lo,hi in pairwise(points):
        changes = [(b.level(lo)-a.level(lo))/2 for a,b in zip(A,B)]
        amount = sum(x for x in changes if x>0)
        supplies = {i:-v/amount for i,v in enumerate(changes) if v<0}
        for j,delta in enumerate(changes):
            if delta>0:
                inbox[j].append([lo,hi,delta,supplies])
    target = read(trace(A,tops,end))[:2]
    stages, worst = [], Q()
    while any(inbox):
        cols = {j:box[-1][-1] for j,box in enumerate(inbox) if box}
        rates = stationary(cols)
        step = min((inbox[j][-1][1]-inbox[j][-1][0])*inbox[j][-1][2]/v
                   for j,v in rates.items())
        marks = []
        for f in [Q(), Q(1,3), Q(1,2), Q(1)]:
            trial = list(current)
            for j,v in rates.items():
                lo,hi,h,supply = inbox[j][-1]
                gain = band(hi-f*step*v/h,hi,h)
                trial[j] += gain
                for i,w in supply.items():
                    trial[i] -= gain*w
            path = trace(trial,tops,end)
            H,F,S = read(path)
            assert (H,F) == target and S<=4
            marks.append(S)
            worst = max(worst,S)
        current = trial
        stages.append(dict(rates=sorted(rates.items()), amount=step, slopes=marks))
        for j,v in rates.items():
            top = inbox[j][-1]
            top[1] -= step*v/top[2]
            if top[1] == top[0]:
                inbox[j].pop()
    assert current == [(a+b)*Q(1,2) for a,b in zip(A,B)]
    return dict(stages=stages, peak_slope=worst, midpoint=trace(current,tops,end))


def checks():
    tops = [Q(3),Q(4)]
    A = [band(1,3), band(2,3,2)+band(3,4)]
    B = [band(2,3,2), band(1,4)]
    left, right = trace(A,tops,5), trace(B,tops,5)
    assert read(left) == read(right)
    H,F,S = read(left)
    assert S == 2 and F == band(0,5,Q(1,2))+atom(3,2)+atom(4,3)
    one = exchange(A,B,tops,5)
    two = exchange(B,A,tops,5)
    assert one["peak_slope"] == two["peak_slope"] == 4
    naive = [(a*99+b)*Q(1,100) for a,b in zip(A,B)]
    assert read(trace(naive,tops,5)) == (H,F,200)
    sharp = dict(left=left,right=right,H=H,F=F,cap=S,left_to_mid=one,right_to_mid=two,
                 linear_mix_at_one_percent=200)

    path = [(Q(i),Q(y)) for i,y in enumerate([6,4,4,5,3,4,2,3,5,5,6])]
    sweep = [prefix(path,Q(i,3),Q(2)) for i in range(31)]
    for p in sweep:
        assert read(p)[0] == read(path)[0] and read(p)[2] <= 2
    for i in range(31):
        assert prefix(sweep[-1],Q(i,3),Q(2)) == sweep[-1] or (
            read(prefix(sweep[-1],Q(i,3),Q(2))) == read(sweep[-1]))
    erased = dict(before=path,after=sweep[-1],frames=len(sweep),H=read(path)[0])

    # Normalising an atomic cut. The second valley donates a tail with its own atom.
    a = band(1,3) + atom(3,3)
    tail = band(1,3) + atom(2,Q(1,2))
    b = tail + band(3,4)
    baseline = read(trace([a,b],tops,5))
    atomic = []
    for k in range(21):
        moved = (tail.top(Q(k,10)*tail.mass())*Q(1,2) if k<=10 else
                 tail-tail.top(Q(20-k,10)*tail.mass())*Q(1,2))
        pay = atom(3,moved.mass())
        rows = [a+moved-pay,b-moved+pay]
        p = trace(rows,tops,5)
        h,f,s = read(p)
        assert (h,f)==baseline[:2] and s<=4
        atomic.append([k,s,rows[0].a[3]])
    assert atomic[-1][2]==Q(1,2) and atomic[-1][1]==2
    cuts = dict(first=[a,b],last=rows,frames=atomic)

    # Move several receivers together. Each low row has mass 4.
    def prepare(matrix):
        return [total([band(i+1,i+2,v) for i,v in enumerate(row)])+band(5,5+j)
                for j,row in enumerate(matrix)]

    base = [[1,1,1,1],[0,1,1,2],[0,0,1,3],[0,0,0,4]]
    first, last = prepare(base), prepare(base[-1:]+base[:-1])
    fold = exchange(first,last,[5,6,7,8],9)
    assert [v for j,v in fold['stages'][0]['rates']] == [Q(1,2)]+[Q(1,6)]*3
    panel = dict(first=first,last=last,movement=fold)

    rng = random.Random(1837)
    count,steps,peak=0,0,Q()
    for _ in range(36):
        n = rng.randrange(3,8)
        m = []
        for j in range(n):
            start = rng.randrange(4)
            row = [int(i>=start) for i in range(4)]
            for k in range(11-sum(row)):
                row[rng.randrange(start,4)] += 1
            m.append(row)
        a = prepare(m)
        rng.shuffle(m)
        b = prepare(m)
        for x,y in [(a,b),(b,a)]:
            run = exchange(x,y,list(range(5,n+5)),n+5)
            count += 1
            steps += len(run['stages'])
            peak = max(peak,run['peak_slope'])
    return dict(sharp=sharp, prefix=erased, atomic=cuts, coupled=panel,
                transfer=dict(seed=1837, trajectories=count, stages=steps, peak=peak))


def rainflow(w):
    # Four-point rule on the turning sequence, independently of the input labels.
    r = [w[0]] + [b for a,b,c in zip(w,w[1:],w[2:]) if (b-a)*(c-b)<0] + [w[-1]]
    bars = []
    while len(r)>2:
        i = next(i for i in range(1,len(r)-2)
                 if abs(r[i-1]-r[i])>=abs(r[i]-r[i+1])<=abs(r[i+1]-r[i+2]))
        bars.append(tuple(sorted(r[i:i+2])))
        del r[i:i+2]
    return sorted(bars)


def inside(I,R):
    return R[0]<I[0]<I[1]<R[1]


def cycle_trace(R,I,g,e,end,speed,ascent=Q(1,2)):
    """Assign the slack on each height band to the initial descent."""
    path = [(Q(),Q())]
    for j,(b,d) in enumerate(R):
        path.append((path[-1][0]+(d-path[-1][1])*ascent,d))
        children = sorted((i for i in range(len(I)) if g[i]==j),key=lambda i:I[i][1])
        used = band(b,d,Q(1,speed)) + total([band(*I[i],Q(2,speed)) for i in children])
        for lo,hi,v in reversed(list((e[j]-used).pieces())):
            assert path[-1][1]==hi and v>=Q(1,speed)
            path.append((path[-1][0]+(hi-lo)*v,lo))
        assert path[-1][1]==b
        for y in [y for i in children for y in reversed(I[i])]+[d]:
            path.append((path[-1][0]+abs(y-path[-1][1])/speed,y))
    path.append((path[-1][0]+(end-path[-1][1])*ascent,end))
    H,F,S = read(path)
    assert H == total(e)+band(0,end,ascent)
    assert F == total([atom(d,v.mass()) for (b,d),v in zip(R,e)])+band(0,end,ascent)
    assert S<=speed and rainflow([v for x,v in path])==sorted(R+I)
    return path


def cycle_count(R,I,end):
    # All possible critical words, compared with independent parent choices.
    n = len(I)
    choices = [[j for j,Rj in enumerate(R) if inside(J,Rj)] for J in I]
    formula = 0
    for g in product(*choices):
        ways = 2**n
        for i,J in enumerate(I):
            ways *= 1+sum(g[k]==g[i] and inside(J,K) for k,K in enumerate(I))
        formula += ways
    lows,highs = zip(*(R+I))
    count=0
    for peaks in permutations(highs):
        if [v for i,v in enumerate(peaks) if not i or v>max(peaks[:i])] != [d for b,d in R]:
            continue
        for valleys in permutations(lows):
            word = [0]+[v for pair in zip(peaks,valleys) for v in pair]+[end]
            if any(not (a<b>c) for a,b,c in zip(word[::2],word[1::2],word[2::2])):
                continue
            if rainflow(word)==sorted(R+I):
                count += 1
    assert count==formula
    return dict(outer=R,inner=I,formula=formula,words=count)


def graph(x):
    n,m = len(x),len(x[0])
    adj = [[] for _ in range(n+m)]
    for i,r in enumerate(x):
        for j,t in enumerate(r):
            if t:
                adj[i].append(n+j)
                adj[n+j].append(i)
    return adj


def get_cycle(adj):
    seen=set()
    def descend(i,path):
        seen.add(i)
        for k in adj[i]:
            if k not in seen:
                found = descend(k,path+[k])
                if found:
                    return found
            elif len(path)>1 and k!=path[-2] and k in path:
                loop = path[path.index(k):]
                return loop+[loop[0]]
    for i in range(len(adj)):
        if i not in seen:
            found=descend(i,[i])
            if found:
                return found
    return []


def round_jobs(R,I,x,end):
    n,m=len(I),len(R)
    width = [Q(b-a) for a,b in I]
    assert all(sum(r)==1 for r in x)
    assert all(inside(I[i],R[j]) for i,r in enumerate(x) for j,t in enumerate(r) if t)
    original = [row[:] for row in x]
    def minimum():
        return [band(*R[j])+total([band(*I[i],x[i][j]) for i in range(n)]) for j in range(m)]
    e=minimum()
    masses=[z.mass() for z in e]
    both=total(e)
    steps=[]
    while cycle:=get_cycle(graph(x)):
        edges=[(min(a,b),max(a,b)-n) for a,b in pairwise(cycle)]
        size=min(width[i]*x[i][j] for i,j in edges[::2])
        for k,(i,j) in enumerate(edges):
            delta=size*(1 if k%2 else -1)/width[i]
            x[i][j]+=delta
            e[j]+=band(*I[i],delta)
        assert e==minimum() and [z.mass() for z in e]==masses and total(e)==both
        steps.append(dict(edges=edges,flow=size))

    adj=graph(x)
    assigned=[None]*n
    added=[Q()]*m
    cap=Q(m-1,m)
    seen=set()
    def host(j,parent):
        assert j not in seen
        seen.add(j)
        for i in adj[n+j]:
            if i==parent:
                continue
            children=[v-n for v in adj[i] if v!=n+j]
            for k in children:
                host(k,i)
            target=next((k for k in children if added[k]+1-x[i][k]<=cap),j)
            assigned[i]=target
            added[target]+=1-x[i][target]
            assert added[target]<=cap
    for j in range(m):
        if j not in seen:
            host(j,-1)
    speed=Q(4*m,m+1)
    path=cycle_trace(R,I,assigned,e,end,speed)
    return dict(outer=R,inner=I,initial=original,steps=steps,forest=x,assignment=assigned,
                new_shares=added,ratio=speed/2,path=path,S=read(path)[2])


def partition_case(values):
    B=20
    assert sum(values)==2*B and all(B/4<x<B/2 for x in values)
    R=[(Q(j,20),Q(B+4)+Q(j,20)) for j in [1,2]]
    I=[(2+Q(i,20),2+Q(i,20)+a) for i,a in enumerate(values,1)]
    winners=[]
    for g in product([0,1],repeat=6):
        if sum(a for a,k in zip(values,g) if k==0)!=B:
            continue
        e = [band(*r)+total([band(*J) for J,k in zip(I,g) if k==j]) for j,r in enumerate(R)]
        path=cycle_trace(R,I,g,e,B+6,Q(2))
        winners.append(g)
    return dict(values=values,feasible=len(winners),first=winners[:1])


def cycles():
    counts = [cycle_count([(1,8),(2,9)],[(3,6),(4,7)],10),
              cycle_count([(1,8),(2,9)],[(3,7),(4,6)],10),
              cycle_count([(1,9),(2,10)],[(3,6),(4,7),(5,8)],11)]
    example=round_jobs([(1,12),(2,13),(3,14)],[(4,9),(5,11),(6,10)],
                       [[Q(1,2),Q(1,2),Q()], [Q(1,3)]*3, [Q(1,5),Q(3,5),Q(1,5)]],15)
    assert example['steps']
    tight=[]
    for m in [2,3,7,24]:
        eps=Q(1,10000)
        R=[(2-eps*(m+1-j)/(m+1),3+eps*j/(m+1)) for j in range(1,m+1)]
        run=round_jobs(R,[(2,3)],[[Q(1,m)]*m],4)
        assert run['S']==2*run['ratio']
        tight.append(dict(m=m,eps=eps,needed_at_least=(2+eps)/(1+eps+Q(1,m)),
                          used=run['ratio'],chosen=run['assignment']))
    rng=random.Random(243)
    many=0
    for k in range(90):
        m=rng.randrange(2,7)
        n=rng.randrange(1,8)
        R=[(j,30+j) for j in range(1,m+1)]
        I=[(8+i,20+i) for i in range(n)]
        x=[]
        for i in range(n):
            row=[rng.randrange(4) for j in range(m)]
            row[rng.randrange(m)]+=1
            x.append([Q(v,sum(row)) for v in row])
        run=round_jobs(R,I,x,40)
        many+=len(run['steps'])
    decisions=[partition_case(v) for v in [[6,7,7,6,6,8],[6,6,6,6,7,9]]]
    assert decisions[0]['feasible'] and not decisions[1]['feasible']
    return dict(counts=counts,example=example,tight=tight,three_partition=decisions,
                transfer=dict(seed=243,instances=90,cancellations=many))


def encode(a):
    if isinstance(a,Q):
        return a.numerator if a.denominator==1 else str(a)
    if isinstance(a,Measure):
        return list(a.pieces())
    raise TypeError(type(a).__name__)


if __name__=="__main__":
    result={"format":"A triple [lo,hi,h] means a density h on (lo,hi), or an atom h if lo=hi. Rational strings use p/q.",
            "curves":checks(),"cycles":cycles()}
    dest=Path(__file__).with_name("replay.json")
    dest.write_text(json.dumps(result,default=encode,ensure_ascii=False,indent=2)+"\n")
    print(dest.name, result["curves"]["transfer"], result["cycles"]["transfer"])
