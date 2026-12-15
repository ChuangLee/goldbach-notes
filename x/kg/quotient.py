"""Exact experiments for additive reports on bags of physical rows.

Calibrated rows must span the old reports.  The unknown response is a
rational linear combination of old and proposed columns.  Neither the
coefficients nor the hidden response is consulted while designing the test.
"""
from fractions import Fraction
from math import lcm, gcd


def number(v):
    if type(v) not in (int, str) or isinstance(v, str) and not v.strip():
        raise ValueError("expected an integer or rational string")
    try:
        return Fraction(v)
    except (ZeroDivisionError, ValueError):
        raise ValueError("invalid rational value") from None


def add(x, source, factor):
    for j, v in source.items():
        y = x.get(j, 0) + factor * v
        if y:
            x[j] = y
        else:
            x.pop(j, None)


class Span:
    """Rows in insertion order. Each pivot also stores its origin."""
    def __init__(self):
        self.pivots = {}

    def reduce(self, row):
        rest = dict(row)
        mix = {}
        for j, (line, rep) in self.pivots.items():
            if j in rest:
                c = rest[j]
                add(rest, line, -c)
                add(mix, rep, c)
        return rest, mix

    def insert(self, name, row):
        rest, mix = self.reduce(row)
        if not rest:
            return False
        j = min(rest)
        z = Fraction(1, 1) / rest[j]
        rep = {name: z}
        add(rep, mix, -z)
        self.pivots[j] = ({k: z*v for k,v in rest.items()}, rep)
        return True


def bags(left, right):
    """Clear denominators and retain a common row if a side is empty."""
    diff = {left: Fraction(1)}
    add(diff, right, -1)
    m = lcm(*(x.denominator for x in diff.values()))
    n = gcd(*(int(x*m) for x in diff.values()))
    positive = {i: int(m*x)//n for i,x in diff.items() if x > 0}
    negative = {i: -int(m*x)//n for i,x in diff.items() if x < 0}
    if not positive or not negative:
        for b in positive, negative:
            b[left] = b.get(left, 0)+1
    return [positive, negative]


class Design:
    def __init__(self, data):
        if not isinstance(data, dict) or set(data) != {'columns','base','rows'}:
            raise ValueError('quotient requires columns, base and rows')
        self.columns = data['columns']
        self.base = data['base']
        self.old, self.new, self.cost = {}, {}, {}
        for xs in (self.columns, self.base):
            if (not isinstance(xs, list) or not all(isinstance(i,str) and i for i in xs)
                    or len(set(xs)) != len(xs)):
                raise ValueError('expected unique names')
        if not isinstance(data['rows'],list) or not data['rows']:
            raise ValueError('expected nonempty rows')
        for entry in data['rows']:
            if not isinstance(entry,list) or len(entry)!=4:
                raise ValueError('expected [id, price, profile, menu]')
            i,price,row,vals=entry
            if (not isinstance(i,str) or not i or i in self.cost or type(price)!=int or price<0
                    or not isinstance(row,dict) or any(not isinstance(k,str) or not k for k in row)
                    or not isinstance(vals,list) or len(vals)!=len(self.columns)):
                raise ValueError('bad name, price, report or menu width')
            self.cost[i]=price
            self.old[i]={k: v for k,a in row.items() if (v:=number(a))}
            self.new[i]={j: v for j,a in enumerate(vals) if (v:=number(a))}
        if not set(self.base) <= self.cost.keys():
            raise ValueError('unknown calibration row')
        self.references = Span()
        self.anchors = [i for i in self.base if self.references.insert(i,self.old[i])]
        self.residual, self.mix = {}, {}
        for i, row in self.old.items():
            missing, mix = self.references.reduce(row)
            if missing:
                raise ValueError('calibration does not span old row '+i)
            delta = self.new[i].copy()
            for j,c in mix.items():
                add(delta,self.new[j],-c)
            self.residual[i]=delta
            self.mix[i]=mix

    def plan(self):
        space=Span()
        gratis=set(self.base)
        free=[i for i in self.base if space.insert(i,self.residual[i])]
        by_cost=sorted((self.cost[i],i) for i in self.cost.keys()-gratis)
        query=[]
        bands={}
        for price,i in by_cost:
            if space.insert(i,self.residual[i]):
                query.append(i)
            bands[price]=len(space.pivots)
        def certificate(i):
            return dict(id=i, bags=bags(i,self.mix[i]),
                        delta={self.columns[j]:str(v) for j,v in self.residual[i].items()})
        return dict(anchors=self.anchors, calibration=sum(self.cost[i] for i in gratis),
                    free=free, rank=len(space.pivots), query=query,
                    cost=sum(self.cost[i] for i in query),
                    through=[[p,n] for p,n in bands.items()],
                    old_only=[col for j,col in enumerate(self.columns)
                              if not any(j in self.residual[i] for i in free+query)],
                    certificates=[certificate(i) for i in free+query])

    def decide(self, values):
        plan=self.plan()
        if not isinstance(values,dict) or set(values)!=set(self.base+plan['query']):
            raise ValueError('answers must match the calibration and the selected rows')
        vals={k:number(v) for k,v in values.items()}
        for row in plan['certificates']:
            scores=[sum(vals[k]*n for k,n in bag.items()) for bag in row['bags']]
            if scores[0]!=scores[1]:
                return dict(recoverable=False, id=row['id'], bags=row['bags'],
                            totals=list(map(str,scores)), delta=str(scores[0]-scores[1]))
        # Fit a representative, setting the free old coordinates to zero.
        g={}
        for j,(line,rep) in reversed(list(self.references.pivots.items())):
            g[j]=sum((vals[i]*v for i,v in rep.items()),Fraction(0))-sum(
                 g.get(k,0)*v for k,v in line.items() if k!=j)
        return dict(recoverable=True, kernel={k:str(v) for k,v in g.items()})


def run(data, answers=None):
    design=Design(data)
    if answers is not None:
        return design.decide(answers)
    out=design.plan()
    for row in out['certificates']:
        # delta is per unscaled residual. The two bags may use a multiple.
        scale=row['bags'][0][row['id']]-row['bags'][1].get(row['id'],0)
        row['bag_scale']=scale
    return out


def uncalibrated(data):
    if (not isinstance(data,dict) or set(data)!={'columns','rows'} or
            not isinstance(data['rows'],list) or not data['rows'] or
            not all(isinstance(t,list) and len(t)==4 for t in data['rows'])):
        raise ValueError('expected columns and rows without calibration')
    return Design(dict(data,base=[row[0] for row in data['rows']]))


def observe(data, ids, values=None):
    """Remove the need for free calibration. Verify a proposed set of reads.

    On failure return two programs (zero and an explicitly constructed one)
    agreeing on all paid rows. On success return an expression in just these
    answers for each independent equality required by recoverability.
    """
    # These anchors are used for symbolic elimination only. Their *values*
    # are never requested or assumed to be known.
    universe=uncalibrated(data)
    if (not isinstance(ids,list) or not all(isinstance(i,str) for i in ids)
            or len(set(ids))!=len(ids) or not set(ids)<=universe.cost.keys()):
        raise ValueError('unknown or repeated question')
    if values is not None and (not isinstance(values,dict) or set(values)!=set(ids)):
        raise ValueError('expected exactly the requested observations')
    support=Span()
    old=Span()
    for i in ids:
        a={('a',k):v for k,v in universe.old[i].items()}
        old.insert(i,a)
        a.update({('w',j):v for j,v in universe.new[i].items()})
        support.insert(i,a)
    full=Span()
    targets=[]
    for i,row in universe.residual.items():
        if full.insert(i,row):
            targets.append(i)
    report=dict(rank=len(targets),visible=len(support.pivots)-len(old.pivots),
                query=ids,cost=sum(universe.cost[i] for i in ids))
    tests=[]
    for i in targets:
        t={('w',j):v for j,v in universe.residual[i].items()}
        rest,_=support.reduce(t)
        if rest:
            # Take a free coordinate and solve the annihilating equations.
            pivot=min(rest)
            z={pivot:1/rest[pivot]}
            for j,(row,_) in reversed(list(support.pivots.items())):
                z[j]=-sum((v*z.get(k,0) for k,v in row.items() if k!=j),Fraction(0))
            h={k:str(v) for (a,k),v in z.items() if v and a=='a'}
            w={universe.columns[k]:str(v) for (a,k),v in z.items() if v and a=='w'}
            return dict(report,complete=False,rival=dict(kernel=h,weights=w,
                        against=bags(i,universe.mix[i]),residual_row=i))
        # Use paid rows only. A zero difference is an equality of two
        # integer bags. They need not be samples of equal cardinality.
        tests.append(i)
    if report['visible']!=len(tests):
        raise ValueError('rank certificate inconsistent')
    if not ids:
        return dict(report,complete=True,tests=[],recoverable=True)
    by_id={row[0]:row for row in data['rows']}
    local=Design(dict(columns=data['columns'],base=ids,rows=[by_id[i] for i in ids]))
    checks=local.plan()['certificates']
    if len(checks)!=report['rank']:
        raise ValueError('insufficient paid certificates')
    # Re-evaluate the two integer bags after clearing denominators.
    out=dict(report,complete=True,tests=[e['bags'] for e in checks])
    if values is not None:
        decision=local.decide(values)
        decision.pop('kernel',None)  # extends on paid rows only
        out.update(decision)
    elif not checks:
        out['recoverable']=True
    return out

def optimize(data,limit=20000):
    """Least price to decide, then fewest rows. No free answers.

    Enumerate flats of row coordinates on ker(A^t) disjoint from the
    marked directions. Especially useful when nullity minus rank is small.
    The limit is on distinct flats, not the optimum or numerical precision.
    """
    if type(limit)!=int or limit<1:
        raise ValueError('positive flat limit required')
    design=uncalibrated(data)
    coords={i:{} for i in design.cost}
    columns={}
    anchors=set(design.anchors)
    for i in design.cost.keys():
        if i in anchors:
            continue
        coords[i][i]=Fraction(1)
        for j,c in design.mix[i].items():
            coords[j][i]=-c
        for j,c in design.residual[i].items():
            columns.setdefault(j,{})[i]=c
    targets=Span()
    for j,v in columns.items():
        targets.insert(j,v)
    d=len(coords)-len(anchors)
    r=len(targets.pivots)
    layers=[]
    if not r:
        return dict(observe(data,[]),nullity=d,layers=layers,optimal=1)
    # Each flat is identified by the coordinate rows in its closure.
    # Independent extension outside F+U preserves disjointness from U.
    level={frozenset(i for i,c in coords.items() if not c):()}
    states=0
    for depth in range(d-r+1):
        layers.append(len(level))
        states+=len(level)
        if depth==d-r:
            break
        nxt={}
        for omitted,gens in level.items():
            span=Span()
            for j,v in columns.items():
                span.insert(j,v)
            for i in gens:
                span.insert(i,coords[i])
            for i,c in coords.items():
                if i in omitted or not span.reduce(c)[0]:
                    continue
                basis=gens+(i,)
                flat=Span()
                for j in basis:
                    flat.insert(j,coords[j])
                closure=frozenset(j for j,v in coords.items() if not flat.reduce(v)[0])
                nxt.setdefault(closure,basis)
                if states+len(nxt)>limit:
                    raise ValueError('too many flats, restrict the domain or supply a support')
        level=nxt
    def ask(omitted):
        return [i for i in coords if i not in omitted]
    def key(questions):
        return sum(design.cost[i] for i in questions),len(questions)
    choices=[ask(v) for v in level]
    ids=min(choices,key=lambda t:(key(t),t))
    proposal=observe(data,ids)
    if not proposal['complete'] or proposal['rank']!=r:
        raise ValueError('flat replay failed')
    return dict(proposal,nullity=d,layers=layers,optimal=sum(key(t)==key(ids) for t in choices))

def guard(data,ids,maximum=1):
    """Promote the *whole* former model to the null hypothesis.

    Return its existing checks and the cheapest extra rows predictable
    individually from the original list. Never inspect any hidden output
    or any proposed alternative. A missing single-row test need not mean
    that a joint test is impossible.
    """
    design=uncalibrated(data)
    if (type(maximum)!=int or maximum<0 or not isinstance(ids,list) or
            not all(isinstance(k,str) for k in ids) or len(set(ids))!=len(ids)
            or not set(ids)<=design.cost.keys()):
        raise ValueError('expected distinct known question ids and a nonnegative limit')
    support=Span()
    def model(i):
        return ({('a',k):v for k,v in design.old[i].items()} |
                {('w',k):v for k,v in design.new[i].items()})
    checks=[]
    for i in ids:
        if not support.insert(i,model(i)):
            checks.append(bags(i,support.reduce(model(i))[1]))
    candidates=[]
    offered=0
    for price,i in sorted((design.cost[k],k) for k in design.cost.keys()-set(ids)):
        rem,coef=support.reduce(model(i))
        if not rem:
            offered+=1
            if len(candidates)<maximum:
                candidates.append(dict(id=i,price=price,test=bags(i,coef)))
    return dict(query=ids,model_rank=len(support.pivots),checks=checks,
                unconstrained=not checks,available=offered,extra=candidates)
