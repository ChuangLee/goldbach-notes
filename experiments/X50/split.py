"""Independent q test. Normalized shapes in the analytic model and out-of-sample bins."""
import json,sys
from math import log,log1p,sqrt,pi
from pathlib import Path
from check import read,compare,labels
from itertools import combinations_with_replacement

def f(x):
    if x<=0:return 8*log(2)
    if x<=.25:return 4+8*log(2)+2*log1p(-2*x)/(x*(1-x))
    if x>=1/3:return 0.
    # subtract integral of 2(2y+2x-1)^2/(xy(1-x-y)) from x to (1-x)/2
    h=1-x
    c=1-2*x
    return 8*log(2*c/h)-(2/x)*(-2*(1-3*x)+(c*c*log(h/(2*x))+log(2*c/h))/h)

def quad(fn,a,b,n=4096):
    step=(b-a)/(2*n)
    return step/3*(fn(a)+fn(b)+sum((2+2*(i%2))*fn(a+i*step) for i in range(1,2*n)))

def direct(x):
    h=1-x
    val=lambda y:(8-2*max(0.,2*(x+y)-1)**2/(x*y))/(h-y)
    r=max(x,.5-x)
    return quad(val,x,r,128)+quad(val,r,h/2,128)

def checks():
    for i in range(1,100):
        x=i/300
        assert abs(direct(x)-f(x))<1e-8
    count=0
    for k in range(1,9):
        for a in combinations_with_replacement(range(1,6),k):
            t=sum(a)
            # 2 sum over all possible first primes. All lengths are integers here.
            for r in (1,2):
                v=0
                for j,x in enumerate(a):
                    co=a[:j]+a[j+1:]
                    pol={0:1}
                    for y in co:
                        q=pol.copy()
                        for m,c in pol.items():q[m+y]=q.get(m+y,0)-c
                        pol=q
                    v+=2*x*sum(c*max(0,t-2*x-2*m)**r for m,c in pol.items())
                assert v==labels(a,r+1)-t*labels(a,r)
                count+=1
    return count

def summarize():
    cuts=[0,1/8,(1-1/sqrt(2))/2,1/4,1/3,1/2]
    assert abs(f(cuts[2])-4)<1e-12
    mf=[]
    for a,b in zip(cuts,cuts[1:]):
        v=quad(f,a,b)
        mf.append(dict(two=4*(b-a),three=v,excess=4*(b-a)-v))
    assert abs(sum(t['three'] for t in mf)-4*log(2)+pi*pi/6)<1e-10
    base=read('rows.json')+read('high.json')
    data=read('bands.json')
    if len(sys.argv)>1:compare(data,json.load(open(sys.argv[1])))
    assert len(base)==len(data)
    out={}
    for key in ('real','roll'):
        transfer=[]
        for row,old in zip(data,base):
            assert row['N']==old['N'] and row['swap']==old['swap']
            part=[a+b-c for a,b,c in row[key]]
            assert abs(sum(part)-old[key]['r2']['low'])<1e-8
            if row['N'] in read('plan.json')['transfer']:
                transfer.append([sum(part[:2]),sum(part[2:]),part[-1],sum(c for a,b,c in row[key])])
        out[key]={k:[min(v),max(v)] for k,v in zip(('left','right','semiprimes_above_third','deduction'),zip(*transfer))}
    return dict(cuts=cuts,model=mf,linear_collapse_cases=checks(),transfer=out)

if __name__=='__main__':
    print(json.dumps(summarize(),indent=2))
