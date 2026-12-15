"""Check if a new monotone task survives projection to the current root tests.

The old instrument knows all enabled supports, even after any withdrawal.
A new probe is a single conjunction on the same premises, read before OR.
Find a minimum set of those probes for the whole requested task family.
"""
from collections import Counter,defaultdict
from functools import lru_cache

import logic
import observer
import panel
import withdraw


def group(a):
    if not isinstance(a,list):
        raise ValueError('expected a list of supports')
    terms=[]
    for row in a:
        if not isinstance(row,list) or not all(isinstance(k,str) and k for k in row):
            raise ValueError('expected supports with named atoms')
        terms.append(frozenset(row))
    return logic.minimal(terms)


def supplement(paths,missing):
    # A candidate probe can always expand to the intersection of all paths
    # it fits inside. This retains every covered (path, required atom).
    obligations=sorted([(t,x) for t,X in enumerate(missing) for x in X])
    if not obligations:
        return [],0
    classes=set()
    for i,T in enumerate(paths):
        if missing[i]:
            classes.update([T,*(U&T for U in classes if U&T)])
    probes=sorted(classes,key=withdraw.ordered)
    masks=[sum(1<<i for i,(t,x) in enumerate(obligations) if x in U and U<=paths[t])
           for U in probes]
    ids,search=panel.cover(masks,list(range(len(masks))),len(obligations))
    return [probes[i] for i in ids],search


def solve(data):
    if not isinstance(data,dict) or set(data)!={'old','tasks'}:
        raise ValueError('expected old conjunctions and a map of tasks')
    # Even a nonminimal old test is observable independently.
    if not isinstance(data['old'],list):
        raise ValueError('expected old support list')
    old=[group([r])[0] for r in data['old']]
    tasks=data['tasks']
    if not isinstance(tasks,dict) or not all(isinstance(i,str) and i for i in tasks):
        raise ValueError('expected named tasks')
    goals={i:group(L) for i,L in sorted(tasks.items())}
    paths=sorted(set().union(*goals.values()),key=withdraw.ordered)
    visible=frozenset().union(*old)
    need=[T-frozenset().union(*(Y for Y in old if Y<=T)) for T in paths]
    extra,work=supplement(paths,need)
    table=[]
    offsets={v:i for i,v in enumerate(paths)}
    by_task={}
    for i,T in enumerate(paths):
        sources=[j for j,V in enumerate(old) if V<=T]
        new=[j for j,V in enumerate(extra) if V<=T]
        if frozenset().union(*(old[j] for j in sources),*(extra[j] for j in new))!=T:
            raise ArithmeticError('uncovered conjunction')
        row=dict(term=sorted(T),old=sources,extra=new if need[i] else [],
                 hidden=sorted(need[i]),outside=sorted(T-visible))
        if need[i]:
            # Same old readings even after removing an arbitrary common set.
            row['rivals']=[sorted(T),sorted(T-need[i])]
            if T-visible:
                # This pair also survives all common positive extensions.
                row['stronger']=[sorted(T),sorted(T&visible)]
        table.append(row)
    for name,items in goals.items():
        ids=[offsets[u] for u in items]
        quality=('absent' if any(table[i]['outside'] for i in ids)
                 else 'extension' if any(need[i] for i in ids) else 'now')
        by_task[name]=dict(kind=quality,terms=ids)
    return dict(summary=dict(tasks=dict(Counter(v['kind'] for v in by_task.values())),
                old=len(old),distinct=len(paths),hidden=sum(map(bool,need)),
                outside=sum(bool(t-visible) for t in paths),minimum=len(extra),search=work),
                old=[sorted(t) for t in old],extra=[sorted(t) for t in extra],
                table=table,tasks=by_task)


def decode(plan,results):
    if not isinstance(results,list) or len(results)!=2:
        raise ValueError('expected [old values, additional values]')
    vals=[]
    for name,row in zip(('old','extra'),results):
        if (not isinstance(row,list) or len(row)!=len(plan[name])
                or not all(type(b)==bool for b in row)):
            raise ValueError('wrong Boolean reading list')
        vals.append(row)
    truth=[all(vals[q][j] for q,key in enumerate(('old','extra')) for j in r[key])
           for r in plan['table']]
    return {k:any(truth[i] for i in v['terms']) for k,v in plan['tasks'].items()}


def proposals(data):
    """Do not add hypotheses to the registered reverse tree or to active cuts.

    Proposed leaves are separate named obligations. A proposed internal
    node uses only its stated direct children. Old nodes retain the official
    semantics even where a new child has been suggested.
    """
    model,rev,cuts=data
    baseline=logic.Context(*data)
    active=observer.branches(data)
    S,_=withdraw.menu(active)
    children=defaultdict(list)
    for k,item in rev.items():
        for parent in item['parents']:
            children[parent].append(k)
    pending=set()
    @lru_cache(None)
    def paths(k):
        node=rev[k]
        if node['st']!='n':
            return baseline.missing('rev:'+k)
        if node['kind']=='L':
            return [frozenset({'n:'+k})]
        if k in pending:
            raise ValueError('cycle among proposed conditions at '+k)
        pending.add(k)
        q=[paths(c) for c in sorted(children[k])]
        pending.remove(k)
        if not q:
            return []
        out=logic.cross(q) if node['kind']=='A' else logic.minimal(v for a in q for v in a)
        return [u for u in out if baseline.feasible(u)]
    local={k:[sorted(t) for t in paths(k)] for k in sorted(rev)}
    return baseline,[sorted(s) for s in S],local


def scan(data):
    c,old,local=proposals(data)
    _,rev,cuts=data
    allrows={'rev:'+i:v for i,v in local.items() if v}
    root={k:v for k,v in allrows.items() if 'R0' in rev[k[4:]]['parents']}
    read=solve(dict(old=old,tasks=root))
    tree=solve(dict(old=old,tasks=allrows))
    inactive={'rev:'+k:rev[k]['st'] for k,v in local.items() if not v}
    roles=defaultdict(Counter)
    for k,row in tree['tasks'].items():
        roles[rev[k[4:]]['st']][row['kind']]+=1
    frontier=[k for k,v in read['tasks'].items() if v['kind']!='now']
    fresh=frozenset().union(*(set(v) for v in old))
    candidates=frozenset().union(*(set(r['term']) for r in tree['table']))
    # All lower witnesses must also be feasible under registered conflicts.
    if not all(c.feasible(frozenset(r['term'])) for r in tree['table']):
        raise ArithmeticError('infeasible witness for a current task')
    return dict(summary=dict(nodes=len(rev),cut=max(row[0] for row in cuts),root=read['summary'],
            tree=tree['summary'],proposed=sum(v['st']=='n' for v in rev.values()),
            by_status=dict(roles),inactive=dict(Counter(inactive.values())),
            root_unrestricted=c.feasible(fresh),full_unrestricted=c.feasible(candidates)),
            direct=read,tree=tree,frontier=frontier,inactive=inactive,
            scope='Assumption switches. Proposed n: obligations are separate from active cuts. '
                  'Minimum probe counts use the free Boolean domain.')


def detail(report,keys=()):
    if not keys:
        return dict(summary=report['summary'],frontier=report['frontier'],
                    extra=report['direct']['extra'],scope=report['scope'])
    out={}
    for k in keys:
        if k in report['inactive']:
            out[k]=dict(status=report['inactive'][k],expressions=[])
        elif k in report['tree']['tasks']:
            plan=report['direct'] if k in report['direct']['tasks'] else report['tree']
            task=plan['tasks'][k]
            out[k]=dict(task,expressions=[dict(plan['table'][i],
                ask=[plan['extra'][j] for j in plan['table'][i]['extra']]) for i in task['terms']])
        else:
            raise ValueError('unknown reverse ID '+k)
    return out
