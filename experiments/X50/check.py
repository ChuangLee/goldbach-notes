"""X50: independent finite differences, prime windows, profiles and countermodels."""
from itertools import combinations_with_replacement
from fractions import Fraction as F
from math import exp, fsum, isqrt, log, pi, sqrt
from pathlib import Path
import json,sys

base=Path(__file__).resolve().parent
def read(fn):
    return json.loads((base/fn).read_text())

def labels(a,r):
    pol={0:1}
    for x in a:
        nex=pol.copy()
        for d,v in pol.items(): nex[d+x]=nex.get(d+x,0)-v
        pol=nex
    return sum(c*max(0,sum(a)-2*d)**r for d,c in pol.items())

def signs():
    ncases=0
    witnesses={}
    for k in range(1,11):
        for a in combinations_with_replacement(range(1,7),k):
            for r in (1,2,3):
                ncases+=1
                val=labels(a,r)
                if k>r and not (k-r)%2: assert not val
                if k==r+3: assert val<=0
                if k<=r+1: assert val>=0
                if k==r+5 and val:
                    witnesses.setdefault(str(r)+('+' if val>0 else '-'),(a,val))
                if r==2 and k==3:
                    x,y,z=a
                    assert val==8*x*y-2*max(0,x+y-z)**2
                if r==3 and k==3: assert val==24*a[0]*a[1]*a[2]
    assert len(witnesses)==6
    # prime powers without squarefree projection, k=Omega=r+2
    repeated={r:str(1-F(r,r+2)**r) for r in (1,2,3)}
    return dict(tested=ncases,r_plus_five=witnesses,prime_power_without_sf=repeated)

def factors(n):
    f=[]
    for j in range(2,isqrt(n)+1):
        while n%j==0:
            f.append(j)
            n//=j
        if n==1:break
    if n>1:f.append(n)
    return f

def compare(x,y):
    if type(x)==dict:
        assert x.keys()==y.keys()
        for k in x:compare(x[k],y[k])
    elif type(x)==list:
        assert len(x)==len(y)
        for a,b in zip(x,y):compare(a,b)
    elif isinstance(x,float) or isinstance(y,float):assert abs(x-y)<1e-7,(x,y)
    else:assert x==y

def raw(n,r):
    # Evaluate small divisors by trial division, independently of the C++ fold.
    f=factors(n)
    if len(f)!=len(set(f)):return 0
    return fsum((-1)**len(factors(d))*(1-2*log(d)/log(n))**r
                for d in range(1,isqrt(n)+1) if n%d==0)

def data():
    rows=read("rows.json")+read("high.json")
    if len(sys.argv)>1:
        compare(rows,json.load(open(sys.argv[1])))
    for row in rows:
        n=row['N']
        a,b=row['swap']
        assert (b-a)%210==0 and n//4<min(a,b)<=max(a,b)<=n//3
        assert len(factors(a))==len(factors(n-a))==1 and len(factors(b))>1
        assert len(factors(n-b))!=len(set(factors(n-b)))
        for key in ('real','roll'):
            v=row[key]
            for r in (1,2,3):
                t=v['r'+str(r)]
                g=v['count'][1]*v['unit']
                assert abs(t['low']+g+t['tail']-t['total'])<1.e-8
                assert t['tail']<=t['charge']+1.e-10
    for row in rows[:2]:
        n=row['N']
        p=[j for j in range(n//4+1,n//3+1) if len(factors(j))==1]
        for r in (1,2,3):
            s=sum(raw(n-j,r) for j in p)
            assert abs(s*row['real']['unit']-row['real']['r'+str(r)]['total'])<1.e-8
    assert rows[10]['real']['count'][8]==1
    assert abs(raw(111546435,3)*rows[10]['real']['unit']-rows[10]['real']['r3']['charge'])<1e-10
    ans={}
    for key in ('real','roll'):
        sub=[v[key] for v in rows if v['N'] in read("plan.json")["transfer"]]
        assert len(sub)==6
        ans[key]=dict()
        for r in (1,2,3):
            col=[v['r'+str(r)] for v in sub]
            ans[key][r]={k:[min(t[k] for t in col),max(t[k] for t in col)]
                         for k in ('low','charge','total','residual')}
        assert ans[key][2]['low'][1]<3.48 and ans[key][3]['low'][1]<5.96
    return ans

def shape():
    # c_{2,3} and c_{3,4}: closed forms. Zeta(3) rounded here, never used for the budget.
    u=4*log(2)-pi*pi/6
    v=u-pi*pi*log(2)/3+1.5*1.202056903159594
    return [dict(t=t,G=1-t,H2=2*(1+t)+u*(1-t),
                 H3=(1+2*log(2)+v)*(1+t)+2*(1-t))
            for t in [0,.5,.8,.9,1]]

def contact():
    # One profile, simultaneous primes. Disjoint copies indexed by 2^a 3^b.
    # Take the base interval sufficiently narrow to avoid all unintended overlaps.
    out=[]
    for m in (2,5,12,24):
        v={2**i*3**j:isqrt(10**12 * 2**i*3**j) for i in range(m) for j in range(m)}
        norm=sum((F(a*a,d) for d,a in v.items()),F())
        for p in (2,3):
            val=F()
            for d,a in v.items():
                h=d*p
                while h in v:
                    val+=F(a*v[h],h)
                    h*=p
            frac=float(val/norm)*(sqrt(p)-1)
            assert 0<frac<1
            out.append([m,p,round(frac,10)])
    return out

if __name__=='__main__':
    print(json.dumps(dict(formal=signs(),stress=shape(),contact_sharpness=contact(),transfer=data()),
                     indent=2))
