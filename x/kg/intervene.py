"""Learn a whole family of simultaneous proof routes by selective withdrawals.

Unlimited repeatable experiments. Width counts premises withdrawn at once.
A permanent extra observation is the survival bit of one named branch,
evaluated after withdrawals. The initial branch list is already available.
"""
from functools import lru_cache
from itertools import combinations
from math import prod

import ability
import panel
import withdraw


def components(S):
    todo=set(range(len(S)))
    parts=[]
    while todo:
        family={min(todo)}
        while True:
            atoms=set().union(*(S[i] for i in family))
            extra={j for j in todo-family if S[j]&atoms}
            if not extra:
                break
            family.update(extra)
        parts.append(frozenset(family))
        todo-=family
    return parts


def states(part,S):
    # Worlds are *closed* families of supports: union the live premises,
    # then include every path that the very same premises would enable.
    unions={frozenset()}
    for i in sorted(part):
        unions.update([u|S[i] for u in unions])
    return sorted({frozenset(i for i in part if S[i]<=u) for u in unions},key=withdraw.ordered)


def covering(sets):
    elements=sorted(set().union(*sets))
    masks=[sum(1<<i for i,a in enumerate(sets) if s in a) for s in elements]
    return tuple(panel.cover(masks,elements,len(sets))[0])


def plan(groups,options=None):
    if options is None:
        options={}
    if (not isinstance(options,dict) or set(options)-{'width','filters'}
            or options.get('filters','single') not in ('single','positive','signed','cells')):
        raise ValueError('expected optional width and filters (single, positive, signed, cells)')
    limit=options.get('width')
    S,B=withdraw.menu(groups)
    if limit is not None:
        limit=ability.natural(limit)
    if any(not e for e in S):
        raise ValueError('expected nonempty supports')
    parts=components(S)
    allrows=frozenset(range(len(S)))
    live=[states(part,S) for part in parts]
    def initial(rows):
        return frozenset().union(*(B[i] for i in rows))
    by_rows={}
    for b in sorted(groups):
        if groups[b]:
            by_rows.setdefault(frozenset(i for i,names in enumerate(B) if b in names),b)
    selectors={b:v for v,b in by_rows.items()}
    style=options.get('filters','single')
    seen=set(selectors.values())
    def include(desc,rows):
        if rows and rows not in seen:
            name=ability.token(desc)
            if name in selectors:
                raise ValueError('filter name already in use')
            seen.add(rows)
            selectors[name]=rows
    if style in ('positive','signed'):
        for (k,v),(r,u) in combinations(list(selectors.items()),2):
            include(['both',k,r],v&u)
            if style=='signed':
                include(['except',k,r],v-u)
                include(['except',r,k],u-v)
    if style=='cells':
        for pattern in sorted(set(tuple(sorted(g)) for g in B)):
            include(['exact',*pattern],frozenset(i for i,g in enumerate(B) if g==set(pattern)))
    queries={None:allrows,**selectors}

    @lru_cache(None)
    def hit(rows,keep=None):
        taboo=frozenset() if keep is None else S[keep]
        return covering([S[i]-taboo for i in sorted(rows)])

    @lru_cache(None)
    def split(a,b):
        if a==b:
            return None
        possible=[hit(y,i) for x,y in [(a,b),(b,a)] for i in sorted(x-y)]
        return min(possible,key=lambda t:(len(t),t))

    @lru_cache(None)
    def offset(t,c):
        return tuple(sorted(x for u,part in enumerate(parts) if u!=t
                            for x in hit(part&queries[c])))

    examples=[]
    for t,part in enumerate(parts):
        outside=initial(allrows-part)
        bins={}
        for v in live[t]:
            bins.setdefault(outside|initial(v),[]).append(v)
        for members in bins.values():
            for a,b in combinations(members,2):
                tests={}
                for c,rows in queries.items():
                    if (a^b).isdisjoint(rows):
                        continue
                    local=split(a&rows,b&rows)
                    tests[c]=len(offset(t,c))+len(local)
                examples.append((t,a,b,tests))

    def worst(mask):
        return max((min(v for c,v in tests.items() if c in mask)
                    for _,_,_,tests in examples),default=0)
    top=worst({None})
    bottom=worst(queries)
    if limit is not None and limit<bottom:
        raise ValueError('requested width is below the best achievable width '+str(bottom))
    chosen=bottom if limit is None else min(limit,top)
    def add_channels(width):
        effects=sorted({tuple(c for c,v in tests.items() if c is not None and v<=width)
                  for _,_,_,tests in examples if tests[None]>width})
        masks=[sum(1<<i for i,t in enumerate(effects) if c in t) for c in selectors]
        return panel.cover(masks,list(selectors),len(effects))[0]
    regimes=[]
    for k in range(bottom,top+1):
        panel_names=add_channels(k)
        if not regimes or regimes[-1]['open']!=panel_names:
            regimes.append(dict(width=k,open=panel_names))
    enabled={None,*add_channels(chosen)}

    def question(t,a,b,c):
        col=queries[c]
        return sorted(offset(t,c)+split(a&col,b&col))
    def show(mask):
        peak=worst(mask)
        if not examples:
            return None
        t,a,b,tests=next(r for r in examples if min(v for c,v in r[3].items() if c in mask)==peak)
        X,Y=[sorted((allrows-parts[t])|v) for v in (a,b)]
        opts=[]
        for c in queries:
            if c in tests:
                opts.append([c,tests[c],question(t,a,b,c)])
        return dict(width=peak,before=sorted(initial(X)),active=[X,Y],options=opts)

    local=[set() for _ in parts]
    for t,a,b,tests in examples:
        c=min((c for c in tests if c in enabled),key=lambda c:tests[c])
        local[t].add((c,tuple(question(t,a,b,c))))
    tasks=[]
    for t,row in enumerate(local):
        names=sorted(initial(allrows-parts[t]))
        asks=sorted(row,key=lambda u:(u[0] is not None,u))
        patterns=[]
        for v in live[t]:
            word=''.join('1' if any(S[i].isdisjoint(drop) for i in v&queries[c]) else '0'
                         for c,drop in asks)
            patterns.append([sorted(v),sorted(initial(v)|set(names)),word])
        if len({(tuple(before),seq) for _,before,seq in patterns})!=len(patterns):
            raise ArithmeticError('unresolved component')
        tasks.append(dict(outside=names,members=sorted(parts[t]),
                          asks=[[c,list(drop)] for c,drop in asks],table=patterns))
    return dict(supports=[sorted(s) for s in S],branches=[sorted(g) for g in B],
                filters={k:sorted(v) for k,v in selectors.items()},
                summary=dict(components=len(parts),worlds=prod(map(len,live)),
                    local_pairs=len(examples),root=top,minimum=bottom,width=chosen,
                    open=sorted(c for c in enabled if c is not None),
                    calls=sum(map(len,local))),prices=regimes,
                root_rival=show({None}),rival=show(enabled),plan=tasks)


def decode(result,seen):
    """Consume the initial branches and one ordered Boolean array per component."""
    if (not isinstance(seen,list) or len(seen)!=len(result['plan'])+1
            or not isinstance(seen[0],list) or any(not isinstance(b,str) for b in seen[0])):
        raise ValueError('expected initial branch names and one list of replies per component')
    active=[]
    for task,replies in zip(result['plan'],seen[1:]):
        if (not isinstance(replies,list) or len(replies)!=len(task['asks'])
                or not all(type(v)==bool for v in replies)):
            raise ValueError('wrong number or type of replies')
        seq=''.join('1' if v else '0' for v in replies)
        before=sorted(set(seen[0])|set(task['outside']))
        options=[s for s,initial,w in task['table'] if before==initial and w==seq]
        if len(options)!=1:
            raise ValueError('incompatible with withdrawal model')
        active+=options[0]
    if sorted(set(seen[0]))!=sorted(set().union(*(result['branches'][i] for i in active))):
        raise ValueError('initial list inconsistent with combined support family')
    return sorted(active)
