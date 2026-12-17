from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
from real import rows,root,weights,point,dec,read


def solve(b1,b2,out):
    ns=rows()
    ns['extra']=[2**25+2*(211*i+37) for i in range(4)]+[2**25//30030*30030+210*i for i in range(4)]
    prepared={v['N']:v for v in (json.loads(l) for l in (out/'real.jsonl').read_text().splitlines())}
    prepared.update({r['N']:r for r in read(b1,ns['extra'])})
    assert len(prepared)==39
    lines=[f"{n} {root(n,Q(1,4))} {root(n,Q(1,5))}" for n in prepared]
    ret=subprocess.run([b2],input='\n'.join(lines)+'\n',text=True,stdout=subprocess.PIPE,check=True)
    result=[]
    for l in ret.stdout.splitlines():
        n,m,k,p,c,d,capa,blocked,count,x,y=map(int,l.split())
        row=prepared[n]
        a=point(row,0)[0 if k==4 else 2]
        assert (p,c)==(a[0],a[2]) and d<=min(capa,p) and ((p==d)==(blocked==0))
        b=[p-d,a[1],c+d,a[3]]
        assert weights(b,Q(1))==weights(a,Q(1)) and sum(b)==sum(a)
        assert (weights(b)-weights(a))*sum(a)==Q(3*d,8)
        assert (x-y)%m==0
        result.append([n,m,k,p,c,d,capa,blocked,count,x,y,dec(weights(b)),dec(weights(a))])
    assert len(result)==len(prepared)*8
    stats={}
    for label,L in [('planned',list(prepared)[:-8]),('extra',ns['extra'])]:
        for m in [2,30,210,2310]:
            for k in (4,5):
                sub=[r for r in result if r[0] in L and r[1:3]==[m,k]]
                frac=[Q(r[5],r[3]) for r in sub]
                stats[f'{label}-{m}-{k}']=dict(n=len(sub),empty=sum(r[3]==r[5] for r in sub),
                       min_drop=dec(min(frac)),max_drop=dec(max(frac)),
                       above_1_percent=sum(r[-2]>.01 for r in sub),
                       miss_after_empty=[r[0] for r in sub if r[3]==r[5] and r[-2]<=.01])
    names='N W u P C3 swaps available blocked_groups groups first_P_address first_C3_address after before'.split()
    (out/'swaps.json').write_text(json.dumps(dict(fields=names,rows=result),separators=(',',':'))+'\n')
    (out/'swap-stats.json').write_text(json.dumps(stats,indent=2)+'\n')


if __name__=='__main__':
    solve(*sys.argv[1:3],Path(sys.argv[3]))
