"""All small hypergraphs vs optimal adaptive trees, then the real proof topology."""
from collections import Counter
from pathlib import Path
from random import Random
import sys,json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import stimulus,visibility
from test_stimulus import menu,check,observe


def small(n):
    seen=Counter()
    lone=[]
    for code in range(1<<(2**n-1)):
        edges=menu(n,code)
        if any(not any(e>>k&1 for e in edges) for k in range(n)):
            continue
        r=check(n,edges)['summary']
        seen[(r['old_minimum_rounds'],r['old_total_lower'])]+=1
        if not r['optimal_total'] and not lone:
            lone=[edges,r]
    return dict(n=n,checked=sum(seen.values()),counts=sorted([[*k,v] for k,v in seen.items()]),
                first_tradeoff=lone)


def verify(p):
    atoms=sorted(p['extract'])
    rng=Random(51020)
    tests=[set(),set(atoms),*[{x} for x in atoms],
           *[{v for v in atoms if rng.randrange(2)} for _ in range(102)]]
    for world in tests:
        q=stimulus.read(p,observe(p,world))
        assert {v for v,b in q['atoms'].items() if b}==world
        for k,ts in p['goals'].items():
            assert q['tasks'][k]==any(set(t)<=world for t in ts)
    return len(tests)


def project(d):
    base=visibility.scan(d)['tree']
    old=stimulus.solve(dict(old=base['old']))
    full=stimulus.solve(base)
    required={v[0][0] for v in full['goals'].values() if len(v)==1 and len(v[0])==1}
    missing=sorted(set(full['extract'])-required)
    return dict(old=old,full=full,unrequired=missing,checked=[verify(old),verify(full)])


if __name__=='__main__':
    data=json.loads((HERE/'visible-input.json').read_bytes())
    runs=project(data)
    for k in ('old','full'):
        print(k,runs[k]['summary'],flush=True)
    print('unrequired',runs['unrequired'],flush=True)
    runs['small']=[small(n) for n in range(1,5)]
    print([s['checked'] for s in runs['small']])
    path=HERE/'stimulate.json'
    raw=json.dumps(runs,sort_keys=True,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
