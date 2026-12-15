"""Reproduce the declared-input check on the previous recommendation engine.

The optional --freeze path must be an unmodified git archive of d2b148b.
A deterministic replay uses only the compact input graph and rankings.
"""
from contextlib import closing
from hashlib import sha256
from pathlib import Path
from collections import Counter
import sys,json

HERE=Path(__file__).resolve().parent


def freeze(path):
    sys.path.insert(0,str(path/'x/kg'))
    import atlas,attention,corpus,horizon,idea
    with closing(atlas.connect()) as graph, closing(corpus.connect(graph)) as db:
        s=attention.Search(db)
        library=horizon.library(s)
        entries={k:s.term(k) for k,(kind,_) in s.info.items() if kind in ('term','procedure')}
        raw=dict(db.execute('select id,path from unit'))
        obs=[]
        old_outside=horizon.outside
        def capture(search,rank,steps):
            r=old_outside(search,rank,steps)
            obs.append(dict(q=key,rank=[k for k in rank if k in library],
                            run=[k for k,_,_ in steps],prior=r.get('run')))
            return r
        horizon.outside=capture
        queries=[(k,json.loads(body)['question']) for k,body in graph.execute(
            "select id,body from node where kind='survey' order by id")]
        queries+=[(t[0],t[4]) for t in horizon.turns(graph)]
        for key,q in queries:
            idea.compose(graph,db,q)
            if len(obs)%20==0:
                print(len(obs),key,flush=True)
        assert len(obs)==len(queries)
        key='stress:X42'
        capture(s,['term:probe49','term:meet-seven'],[['term:meet-seven','repeat',[]]])
    # Paths and edges are sufficient. Don't store the interpreter or bodies.
    inputs=set(entries)
    for k,t in entries.items():
        if k.startswith('term:'):
            inputs.update(t[2])
    return dict(parent='d2b148b',owner_source=sha256(Path(horizon.__file__).read_bytes()).hexdigest(),
        units=[[k,raw.get(k,''),t[1],t[2] if k.startswith('term:') else [],
                t[4]['file'] if t[1]=='json' else None,k in library] for k,t in entries.items()],
        leaves={k:raw[k] for k in sorted(inputs-entries.keys()) if k in raw},
        episodes=obs)


def replay(data,*,external=False):
    import horizon
    paths=data['leaves'].copy()
    entries={}
    library={}
    for k,path,op,args,source,usable in data['units']:
        paths[k]=path
        entries[k]=[k,op,args,None,dict(file=source),None,[]]
        if usable:
            library[k]=entries[k]
    # Original experiment only tracked inputs attributed to an owner.
    # joint_sources.py evaluates the extended projection on the same input.
    lineage=horizon.dependencies(entries,paths,external=external)
    pairs=[]
    for k in sorted(library):
        for t in sorted(library):
            if horizon.owner(t,paths[t])==horizon.owner(k,paths[k]):
                continue
            if set(lineage[k])&set(lineage[t]):
                pairs.append((k,t))
    failures=[]
    record=[]
    counts=Counter()
    for episode in data['episodes']:
        rank,steps=episode['rank'],[[k,None,[]] for k in episode['run']]
        before=horizon.alternative(library,paths,{},rank,steps,{})
        after=horizon.alternative(library,paths,{},rank,steps,lineage)
        assert episode['prior']==before.get('run')
        if 'run' in after:
            from_steps=set().union(*(lineage[k] for k,_,_ in steps))
            assert not from_steps.intersection(lineage[after['run']])
        flag='shared' in after
        if flag:
            failures.append(dict(query=episode['q'],suggestion=episode['run'],before=before,after=after))
        if not episode['q'].startswith('stress:'):
            counts['episodes']+=1
            counts['with_alternative']+=int('run' in before)
            counts['shared']+=int(flag)
            counts['new_available']+=int('run' in after)
            counts['redirected']+=int(flag and 'run' in after)
        record.append([episode['q'],before.get('run'),after.get('run')])
    return dict(library=len(library),cross_source_ordered=len(pairs),counts=dict(counts),
                failures=failures,trace=record)


def encode(v):
    return json.dumps(v,ensure_ascii=False,separators=(',',':'),sort_keys=True)+'\n'


if __name__=='__main__':
    src=HERE/'intuition-input.json'
    if '--freeze' in sys.argv:
        src.write_text(encode(freeze(Path(sys.argv[sys.argv.index('--freeze')+1]).resolve())))
    else:
        sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
        out=replay(json.loads(src.read_text()))
        dst=HERE/'intuition.json'
        print(out['library'],out['cross_source_ordered'],out['counts'])
        if '--check' in sys.argv:
            assert dst.read_text()==encode(out)
        else:
            dst.write_text(encode(out))
