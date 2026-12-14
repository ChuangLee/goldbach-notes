"""M65. Discovery needs SciPy, reproduction of all certificates uses only Python."""
from fractions import Fraction as Q
from itertools import product
from math import comb,gcd,isqrt,ceil
from pathlib import Path
import json
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import moments as m

INDEX=(1,*range(33,65))
FIXED=[1,3,4,6,7]
RAW=[1,2,3,4,5]


def alternative(g,k):
    import numpy as np
    from scipy.optimize import linprog
    c=1+max(max(i,j) for i,j in product(range(8),repeat=2) if g[i][j])
    cells=list(product(range(c),repeat=2))
    a=np.array([[comb(i,u)*comb(j,v) for i,j in cells] for u,v in cells
                if u*v==0 or u+v<=k])
    b=a@np.array([g[i][j] for i,j in cells])
    cost=np.zeros(len(cells))
    cost[0]=1
    res=linprog(cost,A_eq=a,b_eq=b,integrality=1,options={'time_limit':5})
    if not res.success:
        raise ValueError(res.message)
    alt=[[0]*8 for _ in range(8)]
    for x,(i,j) in zip(res.x,cells):
        alt[i][j]=round(float(x))
    m.challenge(m.report(g,'mixed',k),alt)
    return alt


def windows(n):
    import hitrows
    a,l,r=(v.tolist() for v in next(hitrows.chunks(n,7)))
    for w in range(3,33):
        buckets={}
        for i in range(min(len(a)-w+1,50000)):
            x,y=l[i:i+w],r[i:i+w]
            key=tuple(sorted(x)),tuple(sorted(y)),sum(u*v for u,v in zip(x,y))
            z=sum(u+v==0 for u,v in zip(x,y))
            if key in buckets:
                j,q=buckets[key]
                if (z==0)!=(q==0) and i>=j+w:
                    return [dict(a=a[t:t+w],left=l[t:t+w],right=r[t:t+w]) for t in (j,i)]
            else:
                buckets[key]=(i,z)
    raise ValueError('windows not found')


def check_windows(n,docs):
    primes=[t for t in range(11,isqrt(n)+1) if all(t%p for p in range(2,isqrt(t)+1))]
    def hits(x):
        return sum(x%p==0 for p in primes)
    grids=[]
    assert len(docs)==2 and docs[0]['a'][-1]<docs[1]['a'][0]
    for d in docs:
        a=d['a']
        assert (n+3)//4<=a[0]<=a[-1]<n//2 and 1<=len(a)<=32
        assert [x for x in range(a[0],a[-1]+1) if gcd(210,x*(n-x))==1]==a
        assert [hits(x) for x in a]==d['left'] and [hits(n-x) for x in a]==d['right']
        grid=[[0]*8 for _ in range(8)]
        for i,j in zip(d['left'],d['right']):
            grid[i][j]+=1
        grids.append(grid)
    x,y=grids
    m.challenge(m.report(x,'mixed',2),y)
    assert (x[0][0]==0)!=(y[0][0]==0)
    return [x[0][0],y[0][0]]


def read(g):
    r=m.report(g,'total',5)
    f=m.minor(r,FIXED)
    return dict(count=r['values'][0],pairs=g[0][0],moments=r['values'],
                raw=int(m.minor(r,RAW)['value']),fixed=f['value'],lower=f['integer_lower'])


def inspect(case):
    n,g,s,alt=(case[k] for k in ('N','actual','shift210','alternative'))
    m.challenge(m.report(g,'mixed',0),s)
    matches=m.challenge(m.report(g,'mixed',4),alt)
    m.challenge(m.report(g,'total',4),alt)
    if alt[0][0]:
        import price
        low=price.verify(m.problem(m.report(g,'mixed',4),'min'),case['dual4'])
        assert low['status']=='optimal' and 0<ceil(Q(low['value']))<=alt[0][0]
        low=low['value']
        assert m.challenge(m.report(g,'mixed',3),case['alt3'])['value']==0
    else:
        low='0'
    actual,shift=read(g),read(s)
    for d in (actual,shift):
        assert d['lower']<=d['pairs']
    cubic=m.best(m.report(g,'total',3))
    assert Q(cubic['value'])<=0
    fourth=m.best(m.report(g,'total',4))
    assert Q(fourth['value'])<=0
    if alt[0][0]:
        assert m.bound(m.report(g,'total',4),'min')['value']=='0'
    return dict(N=n,actual=actual,shift210=shift,matched=matches['matched'],
                cubic_nonzero=cubic['value'],pooled4=fourth['value'],mixed4=low,
                int4_upper=alt[0][0],
                fifth_alternative=m.report(alt,'total',5)['values'][5])


def generate():
    from hitrows import matrices
    cases=[]
    for j in INDEX:
        n=2**25+2*j
        g,s=matrices(n,7)
        case=dict(N=n,actual=g,shift210=s,alternative=alternative(g,4))
        if case['alternative'][0][0]:
            case['dual4']=m.bound(m.report(g,'mixed',4),'min')['solution']
            case['alt3']=alternative(g,3)
        d=inspect(case)
        print(j,d['actual']['lower'],d['actual']['raw'],d['mixed4'],d['int4_upper'],flush=True)
        cases.append(case)
    return dict(z=7,cases=cases,windows=windows(cases[0]['N']))


def write(name,data):
    (HERE/name).write_text(json.dumps(data,separators=(',',':'))+'\n')


def run():
    if '--generate' in sys.argv:
        write('panels.json',generate())
    panels=json.loads((HERE/'panels.json').read_text())
    cases=panels['cases']
    assert panels['z']==7 and [c['N'] for c in cases]==[2**25+2*j for j in INDEX]
    if '--live' in sys.argv:
        from hitrows import matrices
        for c in cases:
            assert matrices(c['N'],7)==[c['actual'],c['shift210']]
    rows=list(map(inspect,cases))
    w=check_windows(cases[0]['N'],panels['windows'])
    summary={}
    for name in ('actual','shift210'):
        hold=[r[name] for r in rows[1:]]
        summary[name]={key:[min(d[key] for d in hold),max(d[key] for d in hold),
                            sum(d[key]>0 for d in hold)]
                       for key in ('lower','pairs','raw','count')}
    result=dict(windows=w,holdout=summary,pilot=rows[0],tests=rows[1:])
    print(summary,w)
    if '--write' in sys.argv or '--generate' in sys.argv:
        write('results.json',result)
    else:
        assert result==json.loads((HERE/'results.json').read_text())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('run with assertions')
    run()
