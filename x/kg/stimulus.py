"""Repeatedly set some switches to 1, reading ALL conjunctions in parallel.

Identify every switch. For arbitrary monotone targets the all-zero path
argument need not apply. Here each singleton is a target in its own right.
Only an exact coincidence of lower and upper costs is reported as optimal.
"""
from functools import lru_cache

import intervene
import panel
import visibility


def local(edges):
    """For one component generate contexts and solve the weighted cover.

    The useful part of a positive intervention is the union of some
    edge-minus-one sets. Identical exposed sets need only the cheapest row.
    """
    names=sorted(frozenset().union(*edges))
    bits={v:1<<i for i,v in enumerate(names)}
    masks=[sum(bits[v] for v in e) for e in edges]
    full=(1<<len(names))-1
    useful={0}
    for core in sorted({e^(1<<i) for e in masks for i in panel.bits(e)}):
        useful.update([c|core for c in useful])
    best={}
    for c in sorted(useful,key=lambda x:(x.bit_count(),x)):
        seen=0
        for e in masks:
            t=e&~c
            if t and not t&(t-1):
                seen|=t
        if seen:
            best.setdefault(seen,c)
    paid=full & ~next((s for s,c in best.items() if not c),0)
    options=[[] for _ in names]
    for seen,c in best.items():
        if c:
            for i in panel.bits(seen & paid):
                options[i].append((seen,c,c.bit_count()))
    order=sorted(panel.bits(paid),key=lambda i:len(options[i]))

    @lru_cache(None)
    def cover(left,limit):
        if not left:
            return 0,0,()
        if not limit:
            return None
        i=next(i for i in order if left&(1<<i))
        winner=None
        for seen,ctx,weight in options[i]:
            if winner and weight>winner[0]:
                continue
            rem=left&~seen
            suffix=cover(rem,min(limit-1,rem.bit_count()))
            if suffix is None:
                continue
            value=(weight+suffix[0],1+suffix[1],(ctx,)+suffix[2])
            if winner is None or value<winner:
                winner=value
        return winner

    def value(k):
        row=cover(paid,min(k,paid.bit_count()))
        if row is None:
            return None
        return [sorted(names[i] for i in panel.bits(v)) for v in row[2]]
    lightest=value(len(names))
    at_least=0
    while at_least<len(lightest) and value(at_least) is None:
        at_least+=1
    return at_least,lightest,value


def load_bound(m,s,r,c):
    """Lower bound for *additional total pins*, allowing mixed sensors.

    n outside atoms assigned to a sensor, o incumbent atoms assigned to
    it instead of old tests. At least n(n+o-1) outside pins are spent.
    Each old atom saved can be restored separately with <= c old pins.
    Take the best affine minorant with an integer slope in this range.
    """
    if not s:
        return 0
    values=[n*(n-1)+min(n-c,0)*(r-n) for n in range(r+1)]
    return max(m*t+s*min(v-t*n for n,v in enumerate(values))
               for t in range(2*r+c+1))


def align(parts,r):
    """Different components have disjoint pins. Only co-schedule rows."""
    result=[[] for _ in range(r)]
    jobs=[[list(t) for t in v] for v in parts if v]
    for p in jobs:
        p.sort(key=lambda t:(-len(t),t))
    for job in sorted(jobs,key=lambda p:(-len(p[0]),-sum(map(len,p)),p)):
        for t,out in zip(job,sorted(result,key=len)):
            out.extend(t)
    return [sorted(t) for t in result if t]


def recipe(edges,contexts,atoms):
    selections={}
    for row,ctx in enumerate([[],*contexts]):
        pins=set(ctx)
        for j,e in enumerate(edges):
            rest=set(e)-pins
            if len(rest)==1:
                selections.setdefault(rest.pop(),[row,j])
    if set(selections)!=set(atoms):
        raise ArithmeticError('a switch is not exposed')
    return {k:selections[k] for k in sorted(selections)}


def solve(data,rounds=None):
    """An old menu with optional outside atoms, or a visibility plan."""
    if not isinstance(data,dict) or not isinstance(data.get('old'),list):
        raise ValueError('expected old conjunctions')
    if rounds is not None and (type(rounds)!=int or rounds<1):
        raise ValueError('expected a positive limit on nonempty trials')
    old=[visibility.group([group])[0] for group in data['old']]
    inside=frozenset().union(*old)
    goals={}
    if 'tasks' in data and 'table' in data:
        labels=frozenset().union(*(set(v['term']) for v in data['table']))
        unseen=sorted(labels-inside)
        goals={k:[data['table'][j]['term'] for j in goal['terms']]
               for k,goal in data['tasks'].items()}
    elif set(data)<= {'old','unseen'}:
        other=data.get('unseen',[])
        outside=visibility.group([other])[0]
        if len(outside)!=len(other) or outside&inside:
            raise ValueError('unseen atoms must be distinct and new')
        unseen=sorted(outside)
    else:
        raise ValueError('expected old, unseen or a visibility plan')
    info=[]
    for component in intervene.components(old):
        sets=[old[i] for i in sorted(component)]
        need,lightest,choose=local(sets)
        info.append((sorted(component),need,lightest,choose))
    minimum=max((n for _,n,_,_ in info),default=0)
    r=rounds if rounds is not None else max(minimum,1)
    if minimum>r:
        # This refers to old-only reconstruction. Extra sensors could also
        # be spent to compensate for a smaller number of old readings.
        raise ValueError('old-only reconstruction needs at least '+str(minimum)+' trials')
    current=[(L,n,light,light if len(light)<=r else choose(r)) for L,n,light,choose in info]
    base=sum(sum(map(len,light)) for _,_,light,_ in current)
    c=max((min(len(e)-1 for e in old if v in e) for v in inside),default=0)
    m=len(unseen)
    s=(m+r-1)//r
    # Along the empty path keep at most one useful row per atom.
    # Empty slots cannot make a trial cheaper.
    active_limit=min(r,max(1,m+len(inside)))
    extra=[unseen[i::s] for i in range(s)]
    parts=[p for _,_,_,p in current]
    for e in extra:
        if len(e)>1:
            parts.append([e[:i]+e[i+1:] for i in range(len(e))])
    ctx=align(parts,active_limit)
    menu=list(map(sorted,old))+extra
    all_atoms=sorted(inside|set(unseen))
    output=recipe(menu,ctx,all_atoms)
    total=sum(map(len,ctx))
    peak=max(map(len,ctx),default=0)
    lower=max(0,base+load_bound(m,s,active_limit,c))
    peak_lower=(lower+active_limit-1)//active_limit
    if lower>total or peak_lower>peak:
        raise ArithmeticError('incompatible lower bound')
    summary=dict(old_atoms=len(inside),outside=m,old_minimum_rounds=minimum,
                 limit=r,rounds=len(ctx),extra=s,load=list(map(len,ctx)),
                 old_total_lower=base,total_lower=lower,total=total,peak_lower=peak_lower,
                 peak=peak,optimal_total=total==lower,optimal_peak=peak==peak_lower)
    return dict(summary=summary,menu=menu,contexts=ctx,extract=output,goals=goals,
                components=[dict(edges=L,minimum=n,least=sum(map(len,p)),chosen=q)
                            for L,n,p,q in current],
                scope='All listed atoms, initial vector free. Bounds on cost use minimum '
                      'extra conjunctions at this round limit, arbitrary mixed probes.')


def read(plan,answers):
    """Take the initial vector first. Validate all supplied redundant bits."""
    if not isinstance(plan,dict) or not {'menu','extract','contexts'}<=set(plan):
        raise ValueError('missing stimulus design')
    menu=plan['menu']
    if (not isinstance(answers,list) or len(answers)!=len(plan['contexts'])+1 or
            any(not isinstance(row,list) or len(row)!=len(menu)
                or not all(type(b)==bool for b in row) for row in answers)):
        raise ValueError('one Boolean vector for the baseline and each context')
    out={k:answers[i][j] for k,(i,j) in plan['extract'].items()}
    world={k for k,v in out.items() if v}
    for q,row in zip([[],*plan['contexts']],answers):
        trial=world|set(q)
        if any((set(e)<=trial)!=b for b,e in zip(row,menu)):
            raise ValueError('inconsistent answers for a common pre-intervention world')
    return dict(atoms=out,tasks={k:any(set(t)<=world for t in rows)
                                 for k,rows in plan.get('goals',{}).items()})
