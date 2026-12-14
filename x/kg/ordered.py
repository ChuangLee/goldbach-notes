"""Buy monotone questions on the OUTPUT rather than the hidden coordinates.

At any reachable set of labels a zero branch is an order ideal. Conversely
the upward closure of the one branch realizes the split by testing a union
of principal filters. Split costs are bounded below by two unconstrained
binary prefix costs. This bound can eliminate a large family of subproblems.
"""
from collections import Counter
from functools import lru_cache
from heapq import heapify,heappop,heapreplace

from inquire import members
import pivotal


def bitcount(x):
    return bin(x).count('1')


def binary(weights):
    cost=0
    heapify(weights)
    while len(weights)>1:
        v=heappop(weights)+weights[0]
        heapreplace(weights,v)
        cost+=v
    return cost


def bounded(weights,h):
    """Minimize the coin relaxation at a fixed maximum length.

    A leaf of depth d buys one coin of each width 1/2,...,2**-d at
    the leaf's weight. Over all leaves this buys n-1 units. The smallest
    coins must occur in pairs. Keep their cheapest pairs at double width.
    """
    if h>=len(weights)-1:
        return binary(list(weights))
    if len(weights)>1<<h:
        raise ValueError('insufficient code space')
    orig=sorted(weights)
    row=orig
    for _ in range(1,h):
        row=sorted(orig+[a+b for a,b in zip(row[::2],row[1::2])])
    return sum(row[:2*len(weights)-2])


def index(xs):
    return sum(1<<i for i in xs)


class Labels:
    def __init__(self,labels,weights):
        if not labels or len(labels)>64 or not all(isinstance(r,(list,tuple)) and len(r)==len(labels[0])
                and all(type(x) in (int,bool) and x in (0,1) for x in r) for r in labels):
            raise ValueError('expected 1..64 distinct binary output vectors')
        if len(set(map(tuple,labels)))!=len(labels) or len(weights)!=len(labels) or any(
                type(w) is not int or w<=0 for w in weights):
            raise ValueError('distinct vectors and positive integer weights required')
        self.labels=labels
        self.weights=weights
        self.full=(1<<len(labels))-1
        codes=[index(i for i,v in enumerate(r) if v) for r in labels]
        self.order=sorted(range(len(codes)),key=codes.__getitem__)
        self.below=[index(j for j,b in enumerate(codes) if b!=a and b&a==b) for a in codes]
        self.above=[index(j for j,b in enumerate(codes) if b&a==a) for a in codes]
        self.raw=[index(i for i,r in enumerate(labels) if r[j]) for j in range(len(labels[0]))]

    def ideals(self,s):
        # Topological insertion. Each subset is produced once without listing
        # all linear extensions or constructing the full Boolean cube.
        out=[0]
        for j in self.order:
            b=self.below[j]&s
            bit=1<<j
            if bit&s:
                out.extend([a|bit for a in out if a&b==b])
                if len(out)>100000:
                    raise ValueError('too many ideals, factor the output family')
        return out

    def generators(self,column):
        return [i for i in members(column) if not self.below[i]&column]

    def probe(self,yes,active):
        # Prefer an existing output column when it realizes the same split.
        for j in self.raw:
            if j&active==yes:
                return j
        col=0
        for i in members(yes):
            col|=self.above[i]
        if col&active!=yes:
            raise ValueError('nonmonotone split')
        return col

    def plan(self,cap=None,direct=False):
        n=len(self.labels)
        if cap is not None and (type(cap) is not int or cap<0):
            raise ValueError('expected nonnegative maximum calls')
        cap=n-1 if cap is None else min(cap,n-1)
        @lru_cache(180000)
        def bound(s,h):
            w=[self.weights[i] for i in members(s)]
            mass=sum(w)
            return mass,bounded(w,h)
        @lru_cache(125000)
        def visit(s,h):
            if not s&(s-1):
                return 0,None
            if bitcount(s)>1<<h:
                return None
            if not direct and bitcount(s)==1<<h:
                # A complete tree is forced. The first half of any linear
                # extension is an ideal with exactly half the mass of leaves.
                order=[i for i in self.order if s>>i&1]
                return bound(s,h)[0]*h,index(order[:len(order)//2])
            if direct:
                splits={s&~c for c in self.raw}-{0,s}
            else:
                splits=self.ideals(s)[1:-1]
            mass,lower=bound(s,h)
            candidates=[]
            for a in splits:
                b=s^a
                if max(bitcount(a),bitcount(b))>1<<(h-1):
                    continue
                cost=mass+bound(a,h-1)[1]+bound(b,h-1)[1]
                candidates.append((cost,abs(mass-2*bound(a,h-1)[0]),a))
            best=None
            for low,_,a in sorted(candidates):
                if best is not None and low>=best[0]:
                    break
                b=s^a
                l=visit(a,min(h-1,bitcount(a)-1))
                if l is None or (best is not None and l[0]+mass+bound(b,h-1)[1]>=best[0]):
                    continue
                r=visit(b,min(h-1,bitcount(b)-1))
                if r is None:
                    continue
                score=mass+l[0]+r[0]
                if best is None or score<best[0]:
                    best=score,a
                if score==lower:
                    break
            return best
        used={}
        depths=[None]*n
        def render(s,h,d=0):
            _,a=visit(s,h)
            if a is None:
                i=s.bit_length()-1
                depths[i]=d
                return i
            b=s^a
            k=self.probe(b,s)
            used[k]=self.generators(k)
            return [k,render(a,min(h-1,bitcount(a)-1),d+1),render(b,min(h-1,bitcount(b)-1),d+1)]
        try:
            winner=visit(self.full,cap)
            if winner is None:
                raise ValueError('depth cap infeasible for the selected questions')
            tree=render(self.full,cap)
            mass,low=bound(self.full,cap)
            if winner[0]!=sum(a*b for a,b in zip(depths,self.weights)) or max(depths)>cap:
                raise ValueError('inconsistent prefix cost')
            return dict(tree=tree,probes=[[k,v] for k,v in sorted(used.items())],
                        depth=max(depths),lengths=depths,loss=winner[0],mass=mass,unrestricted=low)
        finally:
            visit.cache_clear()
            bound.cache_clear()


def run(tree,read):
    asked=[]
    while type(tree) is list:
        k,a,b=tree
        v=read(k)
        if type(v) is not bool:
            raise ValueError('expected one Boolean answer')
        asked.append([k,int(v)])
        tree=b if v else a
    return tree,asked


def population(groups,select=None):
    """Law of all simultaneous outputs under independent fair active atoms."""
    if isinstance(groups,list):
        groups={str(i):g for i,g in enumerate(groups)}
        if select is None:
            select=list(groups)
    if not isinstance(groups,dict) or not all(isinstance(k,str) for k in groups):
        raise ValueError('expected named or positional supports')
    names=sorted(groups) if select is None else select
    if not isinstance(names,list) or not names or not all(isinstance(k,str) and k in groups for k in names) or len(set(names))!=len(names):
        raise ValueError('expected distinct available output names')
    paths=pivotal.families(groups[k] for k in names)
    true=index(i for i,g in enumerate(paths) if frozenset() in g)
    tot=Counter({true:1})
    blocks=pivotal.components([p for g in paths for p in g if p])
    for b in blocks:
        if len(b)>20:
            raise ValueError('more than 20 active letters in one connected component')
        xs=sorted(b)
        rows=[[index(xs.index(x) for x in p) for p in g if p and p<=b] for g in paths]
        sub=Counter(index(i for i,g in enumerate(rows) if any(p&a==p for p in g))
                    for a in range(1<<len(b)))
        tmp=Counter()
        for k,w in tot.items():
            for j,t in sub.items():
                tmp[k|j]+=w*t
        tot=tmp
        if len(tot)>64:
            raise ValueError('more than 64 simultaneous outputs, split the requested vector')
    labels=[[int(k>>j&1) for j in range(len(names))] for k in sorted(tot)]
    return dict(order=names,atoms=sum(map(len,blocks)),labels=labels,weights=[tot[k] for k in sorted(tot)])


def solve(data,request):
    request={} if request is None else request
    flags=('direct','uniform','share','summary')
    if not isinstance(request,dict) or set(request)-{'cap',*flags} or any(
            type(request.get(k,False)) is not bool for k in flags):
        raise ValueError('expected optional cap, direct, uniform, share and summary')
    if request.get('direct') and request.get('share'):
        raise ValueError('sharing may introduce a new probe')
    labels=data['labels']
    weights=([1]*len(labels) if request.get('uniform') else data['weights'])
    model=Labels(labels,weights)
    plan=model.plan(request.get('cap'),request.get('direct',False))
    if request.get('share'):
        plan['shared']=share(model,plan['tree'])
    if request.get('summary'):
        result={k:plan[k] for k in ('depth','loss','mass','unrestricted')}
        result.update(labels=len(labels),types=len(plan['probes']))
        if 'shared' in plan:
            result.update(shared=len(plan['shared']['probes']),clique=len(plan['shared']['clique']))
        return result
    return plan


def reply(data,request):
    """Issue only the next question. Bind a transcript to its current codebook."""
    from terms import digest
    if not isinstance(request,dict) or set(request)-{'options','bits','book'}:
        raise ValueError('expected options, bits and optional book')
    options=request.get('options',{})
    bits=request.get('bits',[])
    if not isinstance(bits,list) or any(type(b) is not int or b not in (0,1) for b in bits):
        raise ValueError('a list of binary answers is required')
    if not isinstance(options,dict) or options.get('summary'):
        raise ValueError('full policy options required')
    plan=solve(data,options)
    actual=plan.get('shared',plan)
    labels=data['labels']
    order=data.get('order',list(range(len(labels[0]))))
    if len(order)!=len(labels[0]) or len(set(order))!=len(order):
        raise ValueError('invalid output order')
    book=digest([order,labels,actual['tree']])
    if ('book' in request or bits) and request.get('book')!=book:
        raise ValueError('include the current book when replaying answers')
    t=actual['tree']
    possible=list(range(len(labels)))
    for b in bits:
        if type(t) is int:
            raise ValueError('answer after terminal state')
        possible=[i for i in possible if t[0]>>i&1==b]
        t=t[b+1]
    known=[[k,labels[possible[0]][j]] for j,k in enumerate(order)
           if len({labels[i][j] for i in possible})==1]
    out=dict(book=book,bits=bits,remaining=len(possible),known=known)
    if type(t) is int:
        out['done']=True
    else:
        k=t[0]
        cols=Labels(labels,[1]*len(labels)).raw
        out.update(done=False,column=k,any_of=[[s for s,v in zip(order,labels[i]) if v]
                   for i in dict(actual['probes'])[k]])
        if k in cols:
            out['direct']=order[cols.index(k)]
    return out


def coloring(edges):
    """Exact coloring, branching first on the most constrained unseen vertex."""
    vertices=tuple(sorted(range(len(edges)),key=lambda i:-bitcount(edges[i])))
    best_clique=[]
    steps=0
    def clique(sofar,left):
        nonlocal best_clique,steps
        steps+=1
        if steps>900000:
            raise ValueError('clique search exceeded the work limit')
        if len(sofar)>len(best_clique):
            best_clique=sofar
        for j,v in enumerate(left):
            if len(sofar)+len(left)-j<=len(best_clique):
                break
            clique(sofar+[v],[i for i in left[j+1:] if edges[v]>>i&1])
    clique([],vertices)
    best=[[v] for v in vertices]
    start=[[v] for v in best_clique]
    def color(parts,rest):
        nonlocal best,steps
        steps+=1
        if steps>1000000:
            raise ValueError('color search exceeded the work limit')
        if len(parts)>=len(best) or len(best)==len(best_clique):
            return
        if not rest:
            best=parts
            return
        masks=[index(p) for p in parts]
        x=min(rest,key=lambda v:sum(not edges[v]&p for p in masks))
        others=[v for v in rest if v!=x]
        for i,p in enumerate(masks):
            if not edges[x]&p:
                color(parts[:i]+[parts[i]+[x]]+parts[i+1:],others)
        color(parts+[[x]],others)
    color(start,[i for i in vertices if i not in best_clique])
    return best,best_clique


def share(labels,tree):
    """Same orientation, same leaves, same paths. Minimize the probe names."""
    nodes=[]
    def visit(t,s):
        if type(t) is int:
            if s!=1<<t:
                raise ValueError('inconsistent leaf')
            return t
        k,a,b=t
        if not s&k or s&k==s:
            raise ValueError('empty branch')
        pos=len(nodes)
        nodes.append((s&k,s&~k))
        return [pos,visit(a,s&~k),visit(b,s&k)]
    skeleton=visit(tree,labels.full)
    up=[]
    for right,left in nodes:
        col=0
        for i in members(right):
            col|=labels.above[i]
        if col&left:
            raise ValueError('a monotone probe cannot realize this split')
        up.append(col)
    edges=[index(j for j,(_,b) in enumerate(nodes) if up[i]&b or up[j]&a) for i,(_,a) in enumerate(nodes)]
    parts,clique=coloring(edges)
    replace={}
    probes=[]
    for part in parts:
        yes=no=0
        for i in part:
            a,b=nodes[i]
            yes|=a
            no|=b
        k=labels.probe(yes,yes|no)
        probes.append([k,labels.generators(k)])
        replace.update((v,k) for v in part)
    def emit(t):
        if type(t) is int:
            return t
        i,a,b=t
        return [replace[i],emit(a),emit(b)]
    return dict(tree=emit(skeleton),probes=probes,clique=clique,classes=parts)
