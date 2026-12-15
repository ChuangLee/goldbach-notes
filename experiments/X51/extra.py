"""Use previously unseen N. Price the failure of the full-cube grammar."""
from collections import Counter
from itertools import combinations
from math import prod
from pathlib import Path
import json,sys
import zero
from zero import quotient, transfer

HERE=Path(__file__).resolve().parent


def smallsub(t):
    return [s for j in range(len(t)+1) for s in combinations(t,j)]


def once(n,L,m):
    case=str(n)
    transfer.SPECS[case]=dict(N=n,L=L,m=m)
    raw,geo=zero.make(case)
    R=geo['R']
    expect=2 if len(geo['low'])>=2 else 1
    rows,_=transfer.source(case)
    nodes,base={},{}
    for i,r in rows.items():
        p=tuple(q for q in r if q<R)
        nodes.setdefault(p,i)
        base[i]=p
    # Prove coordinate-by-coordinate identity before removing copies.
    costs={}
    allrows=[]
    for entry in raw['rows']:
        key=base[entry[0]]
        assert costs.setdefault(key,entry[1:])==entry[1:]
        if nodes[key]==entry[0]:
            allrows.append(entry)
    data=dict(raw,rows=allrows)
    ids=geo['first'][2] if geo['first'] else []
    if not ids:
        for t in sorted(nodes):
            if len(t)==2 and prod(t)>=R and set(smallsub(t))<=nodes.keys():
                ids=[nodes[u] for u in smallsub(t)]
                break
    stat=quotient.observe(data,ids) if rows else dict(rank=0,complete=True)
    if not stat['rank']:
        ids=[]
        stat=dict(rank=0,complete=True,cost=0)
    rank=stat['rank']
    result=dict(N=n,L=L,rows=len(rows),profiles=len(nodes),low=geo['low'],
                expected=expect,rank=rank,layouts=geo['layouts'],
                predicted=expect==rank and stat['complete'])
    if stat['complete']:
        assert stat['cost']==[0,8,31][rank]
        result.update(query=ids,cost=stat['cost'])
    else:
        result.update(missing=True)
    return result,data


def collect():
    cases=[]
    for k in ('address','address-next'):
        r=transfer.SPECS[k]
        n=r['N']
        for v in sorted({n+2*j for j in range(1,9)}|{(n//210+1)*210}):
            cases.append(once(v,r['L'],r['m'])[0])
    small=[once(n,14,4)[0] for n in range(128,514,2)]
    return dict(cases=cases,small=small)


if __name__=='__main__':
    out=collect()
    for k,rows in out.items():
        print(k,len(rows),Counter((r['rank'],r['expected'],r.get('cost')) for r in rows))
        print('first failure',next((r for r in rows if not r['predicted']),None))
        print('first missing',next((r for r in rows if r.get('missing')),None))
    raw=json.dumps(out,ensure_ascii=False,separators=(',',':'))+'\n'
    path=HERE/'extra.json'
    if '--check' in sys.argv:
        assert path.read_text()==raw
    else:
        path.write_text(raw)
