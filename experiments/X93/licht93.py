#!/usr/bin/env python3
from kuz_lp import *

def licht(b,theta=7):
    n0,size,E,ineq=kuz(b)
    C=[t for t in parts(b,3) if 2*t[-1]<b]
    Q=[t for t in parts(b,4) if 2*t[-1]<b]
    n=len(C)
    @lru_cache(None)
    def hit(p,t):
        x=sum(p)
        for k in range(1,len(p)):
            for v in combinations(p,k):
                d=sum(v)
                if d<t and 32*(4*x-3*d)<(32-theta)*b+32*t and 4*x-d-t<2*b:
                    return True
        return False
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) for j,c in enumerate(C)
              if hit(c[:2],q[-1])])
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) for j,c in enumerate(C)
              if hit(q[:3],c[-1])])
    D={}
    for i,t in enumerate(C+Q):
        for s in combinations(t,2):
            if 2*sum(s)>b:D.setdefault(s,Counter())[i]+=1
    def pair(v,w):
        a=Counter()
        for i,k in v.items():
           for j,l in w.items():
              u=max(i,j);t=min(i,j)
              if t>=n:continue
              idx=n0+(u-n)*n+t if u>=n else t*n-t*(t+1)//2+u
              a[idx]+=k*l
        return a
    E.append([pair(r,z) for i,(p,r) in enumerate(D.items()) for s,z in list(D.items())[:i+1]
              if hit(p,b-sum(s)) or hit(s,b-sum(p))])
    return n0,size,E,ineq
def scan(b):
    n0,size,E,ineq=licht(b)
    def value(k):
        return 1+lp(n0,size,E[:k],ineq,signed=False,cap=False).fun
    print(json.dumps(dict(grid=b,groups=[len(g) for g in E[-3:]],
        forward=value(13),two=value(14),two_DD=value(15))),flush=True)

def model(b,kind):
    assert kind=='two'
    n0,size,E,ineq=licht(b)
    return n0,size,E[:14],ineq
def omit(b):
    n0,size,E,ineq=licht(b)
    def value(g):
        return 1+lp(n0,size,[E[i] for i in g],ineq,signed=False,cap=False).fun
    print(json.dumps(dict(grid=b,reverse=value(list(range(12))+[13]),
       no_K=value([i for i in range(14) if i not in (6,7)]),
       only_D_H_F=value(list(range(6))+[12,13]),
       only_reverse_K=value([0,6,7,13]),
       only_D_K=value([0,6,7,12,13]),
       no_G7=value([i for i in range(14) if i!=6]),
       no_G8=value([i for i in range(14) if i!=7]))),flush=True)
if __name__=='__main__':
    from disp93 import make,check
    loc=Path(__file__).with_suffix('.dual.json')
    if '--probe' in sys.argv:
        for arg in sys.argv[2:]:scan(int(arg))
    elif '--omit' in sys.argv:
        for arg in sys.argv[2:]:omit(int(arg))
    else:
        if '--make' in sys.argv:
            data=[make(int(arg),'two',model) for arg in sys.argv[2:]]
            res=[check(x,model) for x in data]
            Path(loc.name).write_text(json.dumps(data,separators=(',',':'))+'\n')
        else:res=[check(x,model) for x in json.loads(loc.read_text())]
        print(json.dumps(res,indent=2))
