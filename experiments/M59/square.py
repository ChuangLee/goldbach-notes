"""Produce a two-bit arithmetic square, retaining all local readings through first return."""
import json
from pathlib import Path
import sys
import audit_rows  # loads the M51 factor and certificate routines
from windows import split,prove,maybe

HERE=Path(__file__).resolve().parent


def square(doc):
    H,x=int(doc['H']),int(doc['x'])
    def allowed(j):
        return all(j%int(r) not in B for r,B in doc['classes'].items())
    def level(j):
        u=x+j*H
        return ''.join('1' if maybe(v) else '0' for v in (u,u+6))
    # Search hits first. Every positive reading is later verified by Lucas certificates.
    first={}
    for j in range(1,1801):
        if not allowed(j):continue
        color=level(j)
        if color not in ('01','10'):continue
        first.setdefault(color,j)
        if len(first)==2:break
    b,a=first['01'],first['10']
    assert allowed(a+b)
    turns=[0,a,b,a+b]
    cases=[]
    tree={}
    for j,mask in zip(turns,('11','10','01','00')):
        u=x+j*H
        n=3*u+11
        divs=[]
        for i in range(0,10,2):
            for v in (u+i,n-u-i):
                if v in (u,u+6) and mask[(v-u)//6]=='1':
                    prove(v,tree)
                    divs.append('1')
                else:
                    q=min(split(v))
                    assert 1<q<v
                    divs.append(str(q))
        cases.append(dict(j=j,N=str(n),mask=mask,factors=divs))
    return dict(cases=cases,certificates={p:[g,list(map(str,F))] for p,(g,F) in sorted(tree.items())})


if __name__=='__main__':
    data=square(json.loads((HERE/'period.json').read_text()))
    print([(d['j'],d['mask']) for d in data['cases']])
    raw=json.dumps(data,separators=(',',':'))+'\n'
    path=HERE/'square.json'
    if '--write' in sys.argv:path.write_text(raw)
    else:assert raw==path.read_text()
