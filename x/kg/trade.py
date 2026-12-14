"""Balanced trades of distinct samples. Match each marginal separately."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb


class Pool:
    def __init__(self, panel, columns=None):
        names = panel['reads']
        self.columns = names if columns is None else columns
        if not set(self.columns) <= set(names) or len(set(self.columns)) != len(self.columns):
            raise ValueError('unknown or repeated read')
        indices = [names.index(k) for k in self.columns]
        self.rows = {k:(y,tuple(v[i] for i in indices)) for k,y,v in panel['rows']}
        self.sites = {k:(k,) for k in self.rows}
        self.span = None

    def restrict(self, width, step):
        if self.span is not None:
            raise ValueError('duplicate span')
        if any(not k.isascii() or not k.isdecimal() for k in self.rows):
            raise ValueError('span requires decimal addresses')
        self.span = [width,step]
        self.sites = {k:tuple(int(k)+j*step for j in range(width)) for k in self.rows}

    def group(self, ids):
        if any(k not in self.rows for k in ids):
            raise ValueError('unknown sample')
        values = [self.rows[k][1] for k in ids]
        return (tuple(tuple(sorted(col)) for col in zip(*values)),
                sum(self.rows[k][0] for k in ids),
                frozenset(a for k in ids for a in self.sites[k]))

    def check(self, arms):
        a,b = arms
        if not a or len(a)!=len(b) or len(set(a+b))!=2*len(a):
            raise ValueError('two nonempty disjoint equal arms required')
        u,x,i = self.group(a)
        v,y,j = self.group(b)
        lost = 2*len(a)*(self.span or (1,))[0]-len(i|j)
        mismatch = [k for k,l,r in zip(self.columns,u,v) if l!=r]
        out = dict(size=len(a),reads=self.columns,span=self.span,totals=[x,y],
                   reused=lost,different=mismatch,valid=not lost and not mismatch)
        if out['valid']:
            out.update(gap=x-y,mean=str(Fraction(x-y,len(a))))
        return out

    def match(self, k):
        # Exhaustive on small panels. Never return a truncated optimum.
        n = len(self.rows)
        if 2*k>n:
            return None
        if comb(n,k)>50000:
            raise ValueError('too many groups, supply arms')
        table = defaultdict(list)
        best = None
        budget = 2000000
        for ids in combinations(sorted(self.rows),k):
            key,total,sites = self.group(ids)
            if len(sites)!=k*(self.span or (1,))[0]:
                continue
            bucket = table[key]
            budget -= len(bucket)
            if budget<0:
                raise ValueError('too many comparisons, supply arms')
            for value,other,used in bucket:
                if (best is None or abs(total-value)>best['gap']) and sites.isdisjoint(used):
                    arms = [list(ids),list(other)]
                    if value>total:
                        arms.reverse()
                    best = dict(self.check(arms),arms=arms)
            bucket.append((total,ids,sites))
        return best

    def nohit(self, ids):
        """Recover the unique signed table supported on x&y=0, without reading labels."""
        d = len(self.columns).bit_length()-1
        if not 1<=d<=8 or self.columns!=['T'+str(i) for i in range(1<<d)]:
            raise ValueError('expected all ordered transversal reads, dimension 1..8')
        if not ids or len(set(ids))!=len(ids) or not set(ids)<=self.rows.keys():
            raise ValueError('expected distinct known samples')
        if self.span and len(set(a for k in ids for a in self.sites[k]))!=len(ids)*self.span[0]:
            raise ValueError('overlapping input sites')
        mask = (1<<d)-1
        # After validation only separate histograms enter the inversion.
        hist = [[0]*(1<<d) for _ in range(1<<d)]
        for k in ids:
            row = self.rows[k][1]
            x,y = row[0],row[-1]
            if not 0<=x<=mask or not 0<=y<=mask or any(
                    z!=((x&(mask^t))|(y&t)) for t,z in enumerate(row)):
                raise ValueError('inconsistent transversal reads')
            for h,z in zip(hist,row):
                h[z] += 1
        return invert(hist)


def invert(hist):
    # Obtain every moment E[x_U y_V] by summing supersets under selector V.
    n = len(hist)
    d = n.bit_length()-1
    if (not 1<=d<=8 or n!=1<<d or any(len(row)!=n or
            any(type(v)!=int or v<0 for v in row) for row in hist)):
        raise ValueError('invalid histograms')
    moments = [list(row) for row in hist]
    for row in moments:
        for j in range(d):
            b = 1<<j
            for i in range(n):
                if not i&b:
                    row[i] += row[i|b]
    mass = {(s^v,v):moments[v][s] for s in range(n) for v in range(n) if s&v==v}
    for t,row in enumerate(moments):
        if any(value!=mass[s&~t,s&t] for s,value in enumerate(row)):
            raise ValueError('inconsistent common margins')
    # Product of the three-element posets with 00 below 10 and 01.
    for j in range(d):
        b = 1<<j
        for x,y in mass:
            if not (x|y)&b:
                mass[x,y] -= mass[x|b,y]+mass[x,y|b]
    rows = [[x,y,u] for (x,y),u in sorted(mass.items()) if u]
    return dict(dimension=d,size=sum(hist[0]),nonnegative=all(u>=0 for x,y,u in rows),
                domain='all disjoint binary words, no address constraints',signed=rows)
