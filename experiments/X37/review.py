"""Frozen answer space versus present-day reading. No historical code is run."""
from collections import Counter
import json,sys
from pathlib import Path

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE.parents[1]/'x/kg'),str(HERE.parent/'X36')]
from snap import git,snap
import atlas,attention,corpus,horizon,idea,logic,opening,pulse,research,terms


def past(commit,path,lines=True):
    body=git('show',commit+':'+path).decode()
    return list(map(json.loads,filter(str.strip,body.splitlines()))) if lines else json.loads(body)


def coverage(tasks,rev,ctx):
    paths=ctx.missing('rev:R0')
    atoms=set().union(*paths)
    leaves={a[2:]:a for a in atoms}
    linked={}
    for k,row in tasks.items():
        if row['state'] not in ('active','open'):
            continue
        hit=set()
        via=set()
        for key in [row['target'],*row['uses']]:
            if not key.startswith('rev:') or key[4:] not in rev:
                continue
            if key[4:] in leaves:
                hit.add(leaves[key[4:]])
            via.update(atoms.intersection(set().union(*ctx.missing(key))))
        linked[k]=dict(direct=sorted(hit),through=sorted(via|hit))
    def touched(ids,field):
        pool={a for k in ids for a in linked[k][field]}
        return dict(active=len(ids),linked=sum(bool(linked[k][field]) for k in ids),atoms=len(pool),
                    any_route=sum(bool(p&pool) for p in paths),whole_route=sum(p<=pool for p in paths))
    start=list(tasks).index('target-motion')
    recent=[k for k in list(tasks)[start:] if k in linked]
    return dict(total=len(tasks),active=len(linked),routes=len(paths),atoms=len(atoms),
                nodes=len(rev),outside=sum(v['st']=='n' for v in rev.values()),
                direct=touched(linked,'direct'),through=touched(linked,'through'),
                after=touched(recent,'through'),suffix=recent,records=linked)


def frozen():
    entry=json.loads((HERE/'entry.json').read_text())
    rev=entry['base']
    def rows(k):
        return past(rev,k)
    tasks=research.portfolio(rows('x/kg/events.jsonl'),rows('x/kg/projects.jsonl'))
    tree={v['id']:v for v in rows('x/rev/tree.jsonl')}
    ctx=logic.Context(past(rev,'x/kg/model.json',False),tree,rows('x/rev/cuts.jsonl'))
    book=snap(rev)
    modes=Counter()
    complete=[]
    for k,v in book.actions.items():
        if k.startswith('term:') and v[1] not in horizon.DATA:
            modes[book.owner[k]]+=1
        if k.startswith('proc:') and v['signature']==['start','reading']:
            complete.append(k)
    old={}
    for field in ('entry','other'):
        ids=[r[0] for r in entry[field]['run']]
        old[field]=dict(ids=ids,owners=sorted({book.owner[k] for k in ids}))
    return dict(base=rev,coverage=coverage(tasks,tree,ctx),history=horizon.history(rows('x/bus.jsonl')),
                owners=dict(modes),then=old,complete=sorted(complete))


def live():
    g=atlas.connect()
    db=corpus.connect(g)
    search=attention.Search(db)
    entry=json.loads((HERE/'entry.json').read_text())
    routing={}
    for k in ('draft','switch'):
        p=idea.compose(g,db,entry[k])
        routing[k]=dict(run=p['run'],other=p.get('outside'))
    actions=horizon.library(search)
    probes=[k for k in actions if k.startswith('proc:')]
    reachable=[k for k in probes if idea.actions(search,[k],[],1)[0][0]==k]
    assert probes==reachable
    sizes={}
    for t in (0,1,2):
        data=opening.render(g,32000,t)
        ids={l.partition(' ')[0] for l in data.splitlines()}
        n=Counter(h for k,h in g.execute('select id,kind from node') if k in ids)
        sizes[t]=dict(size=len(data.encode()),counts=n,rows=sum(n.values()))
    print(terms.code(dict(frozen=frozen()['coverage']['through'],prices=sizes,now=routing,
                          complete=len(reachable),other=len(actions)-len(probes))))
    db.close()
    g.close()


if __name__=='__main__':
    if '--live' in sys.argv:
        live()
    else:
        r=frozen()
        raw=terms.code(r)+'\n'
        f=HERE/'review.json'
        if '--check' in sys.argv:
            assert f.read_text()==raw
        else:
            f.write_text(raw)
        del r['coverage']['records'],r['complete']
        print(terms.code(r))
