"""Generate the fixed questions before reading a single hidden Y."""
import json, sys
from hashlib import sha256
from pathlib import Path
from collections import Counter

HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE/'reviews'),str(HERE.parents[1]/'x/kg')]
import transfer as problem
from quotient import Design, Span

plan=json.loads((HERE/'reviews/transfer-plan.json').read_text())


def design(case):
    rows,base=problem.source(case)
    raw=json.dumps([rows,base],sort_keys=True,separators=(',',':')).encode()
    assert sha256(raw).hexdigest()==plan['data'][case]['rows_sha256']
    public=[]
    for i,r in rows.items():
        cost,old=problem.inspect(case,r)
        public.append([i,cost,{str(k):v for k,v in old.items()},problem.marks(case,r)])
    return rows,Design(dict(rows=public,base=base,columns=problem.labels(case)))


def solve(case):
    rows,d=design(case)
    p=d.plan()
    assert not p['free'] and len(p['anchors'])==len(d.base)
    # Directly re-sum every bag in the original public columns.
    for v in p['certificates']:
        profiles=[]
        for bag in v['bags']:
            c=Counter()
            for i,n in bag.items():
                for k,w in d.old[i].items():
                    c[k]+=w*n
            profiles.append(c)
        assert profiles[0]==profiles[1]
    span=Span()
    assert all(span.insert(i,d.residual[i]) for i in p['query'])
    assert not any(span.reduce(row)[0] for row in d.residual.values())
    small=Span()
    layers=[]
    for n in sorted(set(map(len,rows.values()))):
        for i,row in rows.items():
            if len(row)==n:
                small.insert(i,d.residual[i])
        layers.append([n,len(small.pivots)])
    p.update(layers=layers,public_rows=len(rows),public_cells=sum(d.cost.values()),
             full_cost=sum(d.cost.values())-p['calibration'])
    return p


if __name__=='__main__':
    assert sha256((HERE/'reviews/transfer.py').read_bytes()).hexdigest()==plan['seal']['public_sha256']
    result={case:solve(case) for case in problem.SPECS}
    output=json.dumps(result,ensure_ascii=False,indent=2)+'\n'
    dst=HERE/'answer.json'
    if '--check' in sys.argv:
        assert dst.read_text()==output
    else:
        dst.write_text(output)
    for k,v in result.items():
        print(k,v['rank'],v['cost'],v['query'],v['layers'],v['old_only'])
