"""Freeze the active move edges. Compare shortest routes with a separate layer expansion."""
from collections import Counter,defaultdict
from contextlib import closing
from pathlib import Path
import json
import sys
import sqlite3

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import growth
import atlas


def fixture(edges):
    db=sqlite3.connect(':memory:')
    db.executescript('create table node(id primary key,kind,body);create table edge(a,rel,b);')
    prev=defaultdict(list)
    for a,b in edges:
        prev.setdefault(a,[])
        prev[b].append(a)
    for k,row in prev.items():
        data=dict(steps=[dict(kind='test',move='edge',guard='fixture',**{'from':p}) for p in row],
                  relation='local',statement=k,scope='fixture',sources=[],locator='history.json')
        db.execute("insert into node values(?, 'knowledge',?)",(k,json.dumps(data)))
    return db


def replay(edges):
    graph=defaultdict(set)
    for a,b in edges:graph[a].add(b)
    hist=Counter()
    with closing(fixture(edges)) as db:
        for seed in sorted(graph):
            layer={seed}
            visited={seed}
            distance=0
            reference={}
            while layer:
                layer=set().union(*(graph.get(k,()) for k in layer))-visited
                distance+=1
                visited.update(layer)
                reference.update(dict.fromkeys(layer,distance))
            hist.update(reference.values())
            got=growth.explore(db,seed,depth=len(edges)+1,limit=len(edges)+1)
            assert {p['end']:len(p['steps']) for p in got['paths']}==reference
            for key,d in reference.items():
                if d<=16:continue
                answer=growth.explore(db,seed,key)
                assert answer['distance']==d and len(answer['paths'][0]['steps'])==d
                assert growth.explore(db,seed,key,16)['status']=='depth_limit'
    return dict(pairs=sum(hist.values()),lost=sum(v for d,v in hist.items() if d>16),
                longest=max(hist),depths={str(d):hist[d] for d in sorted(hist)})


if __name__=='__main__':
    dest=HERE/'history.json'
    if '--snapshot' in sys.argv:
        with closing(atlas.connect()) as db:
            moves=growth.graph(db)[2]
            edges=sorted([k,fid] for k,hops in moves.items() for fid,_ in hops)
        out=dict(edges=edges,summary=replay(edges))
        dest.write_text(json.dumps(out,separators=(',',':'))+'\n')
    else:
        out=json.loads(dest.read_text())
        assert replay(out['edges'])==out['summary']
    print(out['summary'])
