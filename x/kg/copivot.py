"""Which goals can move TOGETHER if the same single premise changes?

A trial fixes every other input. Its output is a set of affected goals.
The maximal such sets determine the feasibility of every simultaneous test.
The dual family contains exactly the smallest impossible groups. We keep
an explicit trial for each facet and the covering argument for each hole.
"""
from collections import Counter
from itertools import combinations
from math import comb

import delta
import logic
import visibility

LIMIT=50000


def key(s):
    return len(s),sorted(s)


def ordered(group):
    return [sorted(s) for s in sorted(group,key=key)]


def formulas(plan):
    """Extract just the task formulas, not the old measurement plan."""
    try:
        return {k:[plan['table'][j]['term'] for j in task['terms']]
                for k,task in plan['tasks'].items()}
    except (IndexError,KeyError,TypeError,AttributeError) as exc:
        raise ValueError('expected a visibility report') from exc


def trigger(terms,context):
    return next((t for t in terms if t<=context),None)


def union_basis(clauses,forbidden):
    # Satisfying several positive triggers only requires their union.
    # Removing surplus premises preserves all negative requirements.
    contexts={frozenset()}
    for term in sorted(set(clauses),key=key):
        contexts.update([c|term for c in contexts
                         if not term<=c and trigger(forbidden,c|term) is None])
        if len(contexts)>LIMIT:
            raise ValueError('too many contexts, restrict goals')
    return sorted(contexts,key=key)


def analyze(where,goals,conflicts=()):
    """Only targets with a term involving where need be supplied."""
    bit=frozenset([where])
    sources={k:[v-bit for v in a if where in v] for k,a in goals.items()}
    avoid={k:[v for v in a if where not in v] for k,a in goals.items()}
    ban=logic.minimal(v-bit for v in conflicts)
    if frozenset() in ban:
        return dict(available=False)
    trials=union_basis((s for vs in sources.values() for s in vs),ban)
    universe=frozenset(k for k,s in sources.items() if s)
    def active(c):
        return frozenset(k for k in universe
                         if trigger(sources[k],c) is not None and trigger(avoid[k],c) is None)
    first={}
    for c in trials:
        first.setdefault(active(c),c)
    complements=logic.minimal(universe-f for f in first)
    maximal=[universe-c for c in complements]
    blocked=delta.blocker(complements,limit=LIMIT)
    def exhibit(group):
        # Every successful trial would contain one minimal union. At each
        # such union a task already succeeds without the bit, or it is illegal.
        minimal=[frozenset()]
        for k in sorted(group):
            if len(minimal)*len(sources[k])>LIMIT:
                raise ValueError('too many candidate unions, restrict goals')
            minimal=logic.minimal(s|t for s in minimal for t in sources[k])
        reasons=[]
        for context in minimal:
            conflict=trigger(conflicts,context|bit)
            if conflict is not None:
                reasons.append(dict(on=sorted(context),conflict=sorted(conflict)))
                continue
            failed=next(k for k in sorted(group) if trigger(avoid[k],context) is not None)
            reasons.append(dict(on=sorted(context),already=failed,
                                via=sorted(trigger(avoid[failed],context))))
        proper={k:sorted(next(first[c] for c in maximal if group-{k}<=c)) for k in sorted(group)}
        return dict(group=sorted(group),remove=proper,blocked=reasons)
    return dict(available=True,groups=sorted(universe),contexts=len(trials),
                maximal=[dict(flip=sorted(c),on=sorted(first[c])) for c in sorted(maximal,key=key)],
                holes=[exhibit(b) for b in blocked])


def solve(data,focus=None):
    if not isinstance(data,dict) or set(data)-{'tasks','forbidden'}:
        raise ValueError('expected tasks and optional forbidden combinations')
    tasks=data.get('tasks')
    if not isinstance(tasks,dict) or not all(isinstance(k,str) and k for k in tasks):
        raise ValueError('expected a map of named goals')
    rules={k:visibility.group(t) for k,t in sorted(tasks.items())}
    conflicts=visibility.group(data.get('forbidden',[]))
    if frozenset() in conflicts:
        raise ValueError('no feasible world')
    users={}
    for k,terms in rules.items():
        for atom in frozenset().union(*terms):
            users.setdefault(atom,{})[k]=terms
    if focus is not None and (not isinstance(focus,str) or focus not in users):
        raise ValueError('expected a premise appearing in a minimal term')
    by_atom={a:analyze(a,users[a],conflicts) for a in sorted(users) if focus is None or a==focus}
    active=[r for r in by_atom.values() if r['available']]
    gaps=[dict(premise=a,**g) for a,t in by_atom.items() for g in t.get('holes',[])]
    counts=Counter(len(g['group']) for g in gaps)
    summary=dict(tasks=len(rules),premises=len(by_atom),tested=len(active),
                 contexts=sum(t['contexts'] for t in active),
                 candidates={str(k):sum(comb(len(t['groups']),k) for t in active) for k in (1,2,3)},
                 minimal_impossible={str(k):v for k,v in sorted(counts.items())})
    return dict(summary=summary,exceptions=gaps,changes=by_atom)


def project(report,focus=None):
    if not report['summary']['full_unrestricted']:
        raise ValueError('current tree has conflicts, supply forbidden sets explicitly')
    return solve(dict(tasks=formulas(report['tree'])),focus)


def capacity(d):
    # Two largest adjacent levels. At d=0 the second term vanishes.
    return comb(d+1,(d+1)//2)


def replica(data):
    """Compile any antichain to a new monotone family with the same flip groups.

    For an m-bit template selected at the middle two levels, one positive
    term per incident facet triggers a goal. A point on the upper level
    outside that goal and all points above the two levels are blocked.
    """
    if not isinstance(data,dict) or set(data)-{'maximal','single'} or 'maximal' not in data:
        raise ValueError('expected maximal groups')
    raw=data['maximal']
    if not isinstance(raw,list) or not raw or type(data.get('single',False))!=bool:
        raise ValueError('expected a nonempty family and a Boolean switch')
    family=visibility.group(raw)
    if len(family)!=len(raw):
        raise ValueError('expected incomparable distinct maximal groups')
    n=len(family)
    if data.get('single',False):
        d=n-1
    else:
        d=0
        while capacity(d)<n:
            d+=1
    variables=['c'+str(i) for i in range(d)]
    goals=sorted(frozenset().union(*family))
    tasks={}
    if data.get('single',False):
        points=[frozenset(variables)-{a} for a in variables]+[frozenset(variables)]
        for g in goals:
            p={variables[i] for i in range(d) if g not in family[i]}
            terms=[p|{'x'}]
            if g not in family[-1]:
                terms.append(frozenset(variables))
            tasks[g]=ordered(logic.minimal(terms))
    else:
        level=(d-1)//2 if d else 0
        def layer(k):
            return [frozenset(v) for v in combinations(variables,k)]
        upper=layer(level+1)
        points=(layer(level)+upper)[:n]
        for g in goals:
            yes={p for p,f in zip(points,family) if g in f}
            terms=[p|{'x'} for p in yes]+[p for p in upper if p not in yes]+layer(level+2)
            tasks[g]=ordered(logic.minimal(terms))
    return dict(premise='x',background=variables,tasks=tasks,
                witnesses=[dict(on=sorted(p),flip=sorted(f)) for p,f in zip(points,family)])
