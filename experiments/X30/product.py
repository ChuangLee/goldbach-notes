"""Post hoc control on the same 32 sums. Compare sufficiency to exact feasibility."""
from trial import HERE,vm,sys,json
import reflection
from join import inclusive,plan


def run():
    rows=[]
    for h in inclusive(*plan['offsets']):
        s=reflection.Source(plan['base']+h,plan['k'])
        tab=reflection.Cross(s)
        for g in (6,60,156,324,480):
            x=reflection.independent(s,2*g,3*g)
            y=tab.evaluate(g)
            if x['verdict']=='zero-attainable':
                assert y['joint']==0
            rows.append([s.n,g,x['overloaded'],y['joint']])
    summary={}
    for g in sorted({r[1] for r in rows}):
        tests=[r for r in rows if r[1]==g]
        summary[str(g)]=dict(sums=len(tests),certified=sum(z==0 for n,h,z,t in tests),
                             unknown_but_zero=sum(z>0 and t==0 for n,h,z,t in tests),
                             positive=sum(t>0 for n,h,z,t in tests))
    return dict(summary=summary,rows=rows)


if __name__=='__main__':
    result=run()
    path=HERE/'product.json'
    raw=vm.encode(result)+'\n'
    if '--write' in sys.argv:
        path.write_text(raw)
    if path.read_text()!=raw:
        raise ValueError('changed product test')
    print(result['summary'])
