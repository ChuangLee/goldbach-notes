"""Compute minima in the original coordinates and save recursive prime certificates."""
from pathlib import Path
import json
import sys

BASE = Path(__file__).parent
sys.path.insert(0,str(BASE.parent/'M51'))
from windows import maybe, prove

HIST = [2795935116574469638,3325581707333960528]


def sample(n,source,tree):
    def first(center):
        c = center//3
        for p in sorted(range(max(2,c-30000),c+30001),key=lambda p:abs(3*p-center)):
            if p%2 and maybe(p) and maybe(n-p):
                prove(p,tree)
                prove(n-p,tree)
                return p
        raise ArithmeticError('increase radius')
    e,p = first(0),first(n)
    j = abs(3*p-n)
    return dict(source=source,N=str(n),E=e,J=j,T=min(3*e,j),
                edge=[str(e),str(n-e)],inner=[str(p),str(n-p)])


def run():
    data = json.loads((BASE.parent/'M51/lift.json').read_text())
    scans = json.loads((BASE/'search.json').read_text())
    tree = {}
    out = [sample(n,'OHP',tree) for n in HIST]
    out.extend(sample(int(row['N']),'M51',tree) for row in data['tries'][1:2]+data['chain'])
    out.extend(sample(int(n),'M55-block',tree) for k,n in scans['block'][-1]['found'])
    out.extend(sample(int(r['N']),'M55-scan',tree) for r in scans['scans'])
    old=json.loads((BASE/'history.json').read_text())
    for t,p,n in old['first_T_desc']:
        if int(n) not in HIST:
            row=sample(int(n),'OHP-S',tree)
            assert (row['E'],row['T'])==(p,t)
            out.append(row)
    for scan in json.loads((BASE/'extend.json').read_text()):
        out.extend(sample(int(n),'M55-extend',tree) for k,n in scan['found'])
    for row in out:
        print(row['source'],row['N'],row['E'],row['J'],row['T'])
    (BASE/'pairs.json').write_text(json.dumps(dict(samples=out,pratt=tree),indent=1)+'\n')


if __name__=='__main__':
    run()
