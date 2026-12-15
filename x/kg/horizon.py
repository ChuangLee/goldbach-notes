"""Remove the suppliers of the current answers and expose a different move."""
from collections import Counter
import json
import re

import atlas

# Constructors, assertions and questions can lead to a program through their
# edges. Returning them as if they ran an experiment would count an echo.
DATA={'literal','json','take','bits','project','join','transpose','ask','assert','reject'}


def library(search):
    out={}
    for k,(kind,_) in search.info.items():
        if kind=='term' and search.term(k)[1] not in DATA:
            out[k]=search.term(k)
        if kind=='procedure' and search.term(k)[3][0]==['start','reading']:
            out[k]=search.term(k)
    return out


def execution(t):
    return t[2][0] if t[1]=='call' else t[0]


def owner(key,path):
    if key.startswith(('proc:','tool:')):
        return key.split(':',1)[1].split('-')[0]
    m=re.search(r'^(?:experiments/|x/rev/gen/|x/kg/terms/)([\w-]+)(?:/|\.jsonl)',path)
    if m:
        return m[1]
    if key.startswith('note:'):
        return key.split('-',1)[0]
    return None


def dependencies(entries, paths, *, external=True):
    """One shortest declared input chain per source. Evidence is not input.

    An unowned source such as rev:R0 can still be the same input. The
    additional dataset key also covers callers naming different reverse goals.
    The old projection is kept for replaying frozen recommendation tests.
    """
    memo={}
    active=set()
    def visit(k):
        if k in memo:
            return memo[k]
        if k in active:
            raise ValueError('cyclic term inputs')
        active.add(k)
        source=owner(k,paths.get(k,''))
        seen={source:[k]} if source else {}
        if external and k not in entries and not source:
            seen[k]=[k]
        if k in entries and k.startswith('term:'):
            t=entries[k]
            if external and t[1] in ('missing','branches','census'):
                seen['dataset:x/rev']=[k,'dataset:x/rev']
            if t[1]=='json':
                path=t[4]['file']
                key=owner('',path)
                if key:
                    seen[key]=[k,path]
                elif external:
                    seen['file:'+path]=[k,path]
            for j in t[2]:
                for key,chain in visit(j).items():
                    if key not in seen or len(chain)+1<len(seen[key]):
                        seen[key]=[k,*chain]
        memo[k]=seen
        active.remove(k)
        return seen
    for k in entries:
        visit(k)
    return memo


def alternative(library_by_id, paths, info, rank, steps, lineage):
    """Keep a shared-input move, and continue looking outside its sources."""
    def origins(k):
        base=execution(library_by_id[k]) if k in library_by_id else k
        return {t for t in (owner(k,paths[k]),owner(base,paths[base])) if t}
    banned=set().union(*(origins(k) for k,_,_ in steps))
    parents=set().union(*(lineage.get(k,{}) for k,_,_ in steps))
    blocked=banned|parents
    out={}
    for k in rank:
        if k not in paths:
            continue
        others=origins(k)
        if not others or banned&others:
            continue
        overlap = blocked & (others | set(lineage.get(k,{})))
        if overlap:
            if k in library_by_id and 'run' not in out and 'shared' not in out:
                source=min(overlap)
                out['shared']=[k,source,lineage.get(k,{}).get(source,[k])]
            continue
        if k in library_by_id:
            if 'run' not in out:
                out['run']=execution(library_by_id[k])
        elif (k.startswith('fn:') or k.startswith('file:') and paths[k].endswith(('.py','.sh','.cpp','.gp','.c'))
              or info[k][0] in ('experiment','note','instrument')):
            out.setdefault('read',k)
        if 'run' in out and 'read' in out:
            break
    if out:
        out['removed']=sorted(banned)
        if parents-banned:
            out['inputs']=sorted(parents-banned)
    return out


def outside(search,rank,steps):
    """Exclude direct origins and transitive inputs of proposed executions.

    The alternative is a handle, never an automatic run or a time split.
    """
    paths=dict(search.db.execute('select id,path from unit'))
    entries={k:search.term(k) for k,(kind,_) in search.info.items()
             if kind in ('term','procedure')}
    return alternative(library(search),paths,search.info,rank,steps,dependencies(entries,paths))


def history(bus):
    """Include first deliveries in append order. Never modifies M review windows."""
    at=max(i for i,r in enumerate(bus) if r[1:4]==['B','res','review/B'])
    def rounds(records):
        return dict.fromkeys(ref for _,host,kind,ref,_ in records
                             if host=='B' and kind=='res' and re.fullmatch('[MX][0-9]+',ref))
    past=rounds(bus[:at+1])
    return dict(review=bus[at][0],after=[k for k in rounds(bus[at+1:]) if k not in past])


def turns(db):
    for raw, in db.execute("select body from node where kind='term' order by rowid"):
        t=json.loads(raw)
        if t[1]=='ask' and isinstance(t[3],dict) and {'at','hold','vary'}<=t[3].keys():
            yield t


def board(db):
    """Live status next to the last recorded decisions. No rank or confidence."""
    from pulse import tasks_at
    view=history(atlas.records('x/bus.jsonl'))
    changes=list(turns(db))
    tasks=tasks_at(db)
    state=Counter(r['state'] for r in tasks.values())
    stopped=[[k,t['history'][-1]['evidence'],t['reopen']] for k,t in tasks.items()
             if t['state']=='parked']
    procs=[json.loads(s) for s, in db.execute("select body from node where kind='procedure' order by id")]
    partial=[r['id'] for r in procs if r['signature']!=['start','reading']]
    view.update(projects=state,parked=stopped,
                why={k:tasks[k]['history'][-1]['reason'] for k,_,_ in stopped},
                programs=dict(complete=len(procs)-len(partial),partial=partial),
                turns=changes,unlinked=[k for k in view['after'] if all(k not in t[6] for t in changes)])
    return view
