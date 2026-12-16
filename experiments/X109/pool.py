"""Before splitting a task, invert the observation with and without that split.
Input caps describe one common affine form. Phases are separate across rows
and variables. The caller supplies upper bounds, not approximate equalities.
"""
from fractions import Fraction as F
import json
from pathlib import Path
from itertools import product


def recover(low, high, caps):
    r, R = F(low), F(high)
    a = list(map(F,caps))
    s = len(a)-1
    if not (0 < r < R and s >= 1 and min(a)>=0):
        raise ValueError('need 0 < low < high and at least two nonnegative caps')
    den = R-(2*s-1)*r
    if den <= 0:
        return {"status":"unbounded","ray":list(map(str,[s*r]+[1]*s))}
    y = (sum(a[1:])+s*a[0])/den
    x = a[0]+r*y
    v = [x]+[(t+a[0]+2*r*y)/(R+r) for t in a[1:]]
    assert sum(v[1:])==y
    assert x-r*y==a[0]
    assert all((R+r)*z-x-r*y==t for z,t in zip(v[1:],a[1:]))
    return {"status":"sharp","coeff":list(map(str,v))}


def stress(low, high, coeff, unit=1, favourable=False):
    d = list(map(F,coeff))
    def run(c):
        caps=[]
        for i in range(len(c)):
            terms=[abs(c[0])]+[abs(x)*(high if i==j else low) for j,x in enumerate(c[1:],1)]
            val=max(0,2*max(terms)-sum(terms)) if favourable else sum(terms)
            caps.append(-((-val)//unit)*unit)
        return {"caps":list(map(str,caps)),**recover(low,high,caps)}
    return {"split":run(d),"merge":run([d[0],sum(d[1:])])}


def verify():
    small=stress(1,5,[1,2,2],favourable=True)
    assert small['split']['coeff'][0]=='7' and small['merge']['coeff'][0]=='17/2'
    cross=stress(F(1,4),25,[F(99,100),F(1,2),F(-1,2)],unit=F(1,100),favourable=True)
    assert F(cross['split']['coeff'][0])<1<F(cross['merge']['coeff'][0])
    n=0
    for s in (2,3,4):
        zeros = recover(1,2*s-1,[0]*(s+1))
        assert zeros['status']=='unbounded'
        for v in product((-1,0,2),repeat=s+1):
            trial=stress(F(1,4),25,v,unit=F(1,32))
            u,w=[F(trial[k]['coeff'][0]) for k in ('merge','split')]
            assert abs(v[0])<=u<=w and (u<w)==any(v)
            n+=1
    base=Path(__file__).parent
    t=json.loads((base/'sparse.json').read_text())
    examples=[]
    for label,rows in t.items():
        for entry in rows:
            a,b=entry['any1'],entry['pool_then_probe']
            sol=recover(F(1,4),25,a['caps'])
            assert sol['coeff'][0]==a['upper']
            assert b['upper']==recover(F(1,4),25,[b['caps'][k][1] for k in (0,-1)])['coeff'][0]
            assert F(b['upper']) < F(a['upper'])
            examples.append([label,entry['N'],b['upper'],a['upper']])
    return dict(signed=n, favourable=small, reversal=cross, wide=examples)


if __name__=="__main__":
    data=verify()
    (Path(__file__).parent/'pool.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data["signed"], len(data["wide"]),data["reversal"])
