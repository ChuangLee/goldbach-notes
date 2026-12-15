"""Compare attributed, declared, and observed sharing on a fixed registry."""
from contextlib import closing
from itertools import combinations
from copy import deepcopy
from pathlib import Path
import json,sys
import intuition
import joint_effect
import atlas,blind,horizon,logic,observer,stimulus,terms,visibility
HERE=Path(__file__).resolve().parent


def snapshot():
    with closing(atlas.connect()) as g:
        paths,items,line,library=blind.inputs(g)
    leaves=set().union(*(set(t[2]) for k,t in items.items() if k.startswith('term:')))-set(items)
    paths={k:paths[k] for k in sorted(leaves|set(items))}
    rows={k:[k,t[1],t[2] if k.startswith('term:') else [],None,
               dict(file=t[4]['file']) if t[1]=='json' else None]
          for k,t in items.items()}
    return dict(paths=paths,rows=rows,library=sorted(library))


def shared(data):
    paths,rows,lib=(data[k] for k in ('paths','rows','library'))
    old,live=[horizon.dependencies(rows,paths,external=m) for m in (False,True)]
    delta=[]
    def pairs(lineage):
        return [[k,t] for k,t in combinations(lib,2)
                if horizon.owner(k,paths[k])!=horizon.owner(t,paths[t])
                and lineages_intersect(lineage,k,t)]
    def lineages_intersect(lineage,k,t):
        return not lineage[k].keys().isdisjoint(lineage[t])
    pairs0,pairs1=pairs(old),pairs(live)
    assert all(pair in pairs1 for pair in pairs0)
    for k,t in pairs1:
        if [k,t] not in pairs0:
            common=sorted(set(live[k])&set(live[t]))
            delta.append([k,t,common])
    k,t='term:root','term:census51'
    assert k in lib and t in lib
    menu={j:rows[j] for j in lib}
    case=[t,'term:physical']
    def attempt(origins):
        return horizon.alternative(menu,paths,{},case,[[k,None,[]]],origins)
    return dict(library=len(lib),cross=[len(pairs0),len(pairs1)],restored=delta,
                trace=[live[k],live[t]],replay=[attempt(old),attempt(live)])


def answers(data):
    # All four functions use exactly the corresponding native evaluator.
    m=logic.Context(*data)
    assert not m.conflicts
    scan=visibility.scan(data)
    return {'term:root':[sorted(t) for t in m.missing('rev:R0')],
            'term:branches':observer.branches(data),'term:census51':scan,
            'term:expose51':stimulus.solve(scan['tree'])}


def audit_cuts(data):
    original=observer.branches(data)
    whole={frozenset(t) for v in original.values() for t in v}
    atoms=sorted(frozenset().union(*whole))
    def check(chosen):
        # Projecting a previously approved route and then minimizing at the
        # root must give the new, still approved, contributions by source.
        updated=deepcopy(data)
        updated[0]['presets']['project'].extend(sorted(chosen))
        actual=observer.branches(updated)
        projected=logic.minimal(t-chosen for t in whole)
        control={k:[sorted(r) for r in projected if r in {frozenset(t)-chosen for t in ts}]
                 for k,ts in original.items()}
        assert actual==control
        ctx=logic.Context(*updated)
        earlier={k:[sorted(s) for s in ctx.missing(k) if s in projected] for k in original}
        lost=set(projected)-{frozenset(s) for t in earlier.values() for s in t}
        if actual!=earlier:
            return dict(chosen=sorted(chosen),missing=sorted(map(sorted,lost)),
                        changed=sorted(k for k in actual if actual[k]!=earlier[k]))
    singles=list(filter(None,(check({k}) for k in atoms)))
    completions=list(filter(None,(check(t) for t in sorted(whole,key=lambda t:(len(t),sorted(t))))))
    assert singles and singles[0]['chosen']==['o:Bq']
    return dict(atoms=len(atoms),supports=len(whole),missed_singles=singles,
                missed_whole=completions)


def run(snapshot):
    first=joint_effect.read('visible-input.json')
    latest=joint_effect.frame()
    basis=answers(first)
    change=answers(latest)
    # A registered premise in a nonsingleton term. Keep the admissible root.
    a=next(x for t in basis['term:root'] if len(t)>1 for x in t if x.startswith('o:'))
    modified=deepcopy(latest)
    modified[0]['presets']['project'].append(a)
    shock=answers(modified)
    def trial(u,v):
        return {k:dict(changes=u[k]!=v[k],before=terms.digest(u[k]),after=terms.digest(v[k])) for k in u}
    x54=trial(basis,change)
    intervention=trial(change,shock)
    assert not x54['term:root']['changes'] and x54['term:census51']['changes']
    assert intervention['term:root']['changes'] and intervention['term:census51']['changes']
    report=shared(snapshot)
    assert report['replay'][0]['run']=='term:census51' and report['replay'][1]['run']=='term:physical'
    q=joint_effect.read('intuition-input.json')
    original=joint_effect.read('intuition.json')
    updated=intuition.replay(q,external=True)
    changed=[y for x,y in zip(original['trace'],updated['trace']) if x!=y]
    result=dict(programs=report,cuts=audit_cuts(latest),
                old_questions=dict(counts=updated['counts'],changed=changed),
                x54=x54,assume=a,intervention=intervention)
    return result


if __name__=='__main__':
    raw=HERE/'joint-sources-input.json'
    dst=HERE/'joint-sources.json'
    if '--live' in sys.argv:
        print(terms.code(shared(snapshot())))
    else:
        if '--freeze' in sys.argv:
            raw.write_text(terms.code(snapshot())+'\n')
        out=run(json.loads(raw.read_bytes()))
        print(out['programs']['cross'],out['old_questions'],out['assume'])
        text=terms.code(out)+'\n'
        if '--check' in sys.argv:
            assert dst.read_text()==text
        else:
            dst.write_text(text)
