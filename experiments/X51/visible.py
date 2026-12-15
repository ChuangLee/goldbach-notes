"""Replay the project update, comparing the *same* earlier intervention API."""
from pathlib import Path
import sys,json
from random import Random
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import atlas,observer,visibility


def freeze():
    model,rev,cuts=atlas.dataset()
    nodes={k:{t:v[t] for t in ('kind','parents','st')} for k,v in rev.items()}
    q=max(r[0] for r in cuts)
    return [model,nodes,[r for r in cuts if r[0]==q]]


def check(plan):
    old=list(map(set,plan['old']))
    extra=list(map(set,plan['extra']))
    def values(a):
        return [s<=a for s in old]
    count=0
    extensions=0
    for t in plan['table']:
        if 'rivals' in t:
            a,b=map(set,t['rivals'])
            assert values(a)==values(b) and a>b
            for s in old:
                # A withdrawal removes an old yes exactly if it intersects s.
                assert (s<=a)==(s<=b)
            count+=1
        if 'stronger' in t:
            a,b=map(set,t['stronger'])
            assert a>b and all(s.isdisjoint(a-b) for s in old)
            extensions+=1
    rng=Random(513)
    atoms=sorted(set().union(*old,*extra))
    for _ in range(72):
        a={x for x in atoms if rng.randrange(3)}
        val=visibility.decode(plan,[values(a),[s<=a for s in extra]])
        assert all(val[k]==any(set(plan['table'][j]['term'])<=a for j in r['terms'])
                   for k,r in plan['tasks'].items())
    return [count,extensions,72]


def compare(d):
    fresh=set()
    for x in ['X52','X53']:
        for row in (HERE.parents[1]/'x/rev/gen'/x/'nodes.jsonl').read_text().splitlines():
            fresh.add(json.loads(row)['id'])
    model,rev,cuts=d
    old=[model,{k:v for k,v in rev.items() if k not in fresh},cuts]
    before=visibility.scan(old)
    now=visibility.scan(d)
    p,q=before['direct'],now['direct']
    new=sorted(set(q['tasks'])-set(p['tasks']))
    assert p['old']==q['old']
    assert {k:v for k,v in observer.branches(old).items() if v}=={
        k:v for k,v in observer.branches(d).items() if v}
    assert now['summary']['full_unrestricted']
    result=dict(before=before['summary'],after=now['summary'],new=new,
                unchanged_active=True,added=len(q['extra'])-len(p['extra']),
                differences=visibility.detail(now,new+['rev:LIO']),
                audits=[check(now[key]) for key in ['direct','tree']],
                tasks=now['tree']['tasks'],root=q)
    return result


if __name__=='__main__':
    p=HERE/'visible-input.json'
    state=json.loads(p.read_bytes())
    if '--live' in sys.argv:
        current=freeze()
        print('same topology',state==current)
        print(visibility.scan(current)['summary'])
    else:
        r=compare(state)
        print(r['added'],r['audits'],r['after'])
        raw=json.dumps(r,sort_keys=True,separators=(',',':'))+'\n'
        path=HERE/'visible.json'
        if '--check' in sys.argv:
            assert path.read_text()==raw
        else:
            path.write_text(raw)
