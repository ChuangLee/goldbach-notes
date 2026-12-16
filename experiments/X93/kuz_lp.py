#!/usr/bin/env python3
"""Additional cuts for the projected model. Use --probe for sensitivities."""
from four93 import *
def kuz(b):
    C=[t for t in parts(b,3) if 2*t[-1]<b]
    Q=[t for t in parts(b,4) if 2*t[-1]<b]
    n=len(C)
    n0,size,E,ineq=build(b)
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) for j,c in enumerate(C) if 2*(c[0]+q[0]+q[1])<b])
    # H_(t,a) taking retained a, ordered free slots.
    H={}
    for t in C:
      for a in set(t):
        u=list(t);u.remove(a);v,w=u
        z={C.index(t):t.count(a)*(1+(v==w))}
        for i,q in enumerate(Q):
          if a not in q:continue
          p=list(q);p.remove(a)
          k=q.count(a)*(p.count(v)+p.count(w))
          if k:z[n+i]=int(k)
        H[t,a]=z
    def pair(v,w):
      a=Counter()
      for i,k in v.items():
       for j,l in w.items():
        u=max(i,j);t=min(i,j)
        if t>=n:continue
        idx=n0+(u-n)*n+t if u>=n else t*n-t*(t+1)//2+u
        a[idx]+=k*l
      return a
    E.append([pair(h,k) for i,((q,a),h) in enumerate(H.items()) for (t,c),k in list(H.items())[:i+1] if 2*(a+c)<b])
    def fac(s,m=0):
        y=sum(s)
        return any(4*y-2*b+m<sum(v)<2*b-2*m-3*y for j in range(len(s)+1) for v in combinations(s,j))
    F={t:Counter({i:1}) for i,t in enumerate(C)}
    D={}
    for i,q in enumerate(Q):
        for a,c in combinations(q,2):
            if 2*(a+c)>b:
                s=tuple(sorted((a,c,b-a-c)))
                F[s][i+n]+=1
                D.setdefault((a,c),Counter())[i+n]+=1
    for i,t in enumerate(C):
        for s in combinations(t,2):D.setdefault(s,Counter())[i]+=1
    E.append([pair(r,z) for p,r in D.items() if fac(p) for z in F.values()])
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) if fac(q[:3]) for j,c in enumerate(C)])
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) for j,c in enumerate(C) if any(fac(s,q[0]) for s in combinations(c,2))])

    def high(q,c):
        y=sum(c[:2])
        for i,u in enumerate(q):
            f=b-u
            for r in q[:i]+q[i+1:]:
                if y<r or 15*y<8*f or (3*y+r<2*f and 5*y-2*r<2*f and 7*y<4*f) or (9*y-2*r<4*f and 13*y+2*r<8*f and 3*y<4*r and 5*y-2*r<2*f):return True
        return False
    E.append([{n0+i*n+j:1} for i,q in enumerate(Q) for j,c in enumerate(C) if high(q,c)])
    return n0,size,E,ineq


def solve(b):
    n0,size,E,ineq=kuz(b)
    def capped():
        for s,t,a,m in ineq():
            yield s,t,a,m
            if len(s)+len(t)>2:yield s,t,{v:-k for v,k in a.items()},m*Fraction(11,10)
    sol=lp(n0,size,E,capped,signed=False,cap=False).x
    keep={i for i,z in enumerate(sol) if abs(z)>1e-10}
    for piv in echelon(E,keep):pass
    z=[Fraction(round(float(v)*10**15)) if i in keep else Fraction(0) for i,v in enumerate(sol)]
    for i,r in sorted(piv.items()):
        z[i]=Fraction(0)
        z[i]=-dot(r,z)/r[i]
    scale=lcm(*(v.denominator for v in z))
    x=[int(v*scale) for v in z]
    return {'grid':b,'vector':[[i,v] for i,v in enumerate(x) if v]}

def check(data):
    b=data['grid']
    n0,size,E,ineq=kuz(b)
    x=[0]*size
    for i,v in data['vector']:
        assert isinstance(v,int)
        x[i]=v
    for group in E: assert all(dot(r,x)==0 for r in group)
    den=None;lo=hi=Fraction(1);num=0
    for s,t,a,m in ineq():
        num+=1
        if len(s)==len(t)==1:
            den=-dot(a,x)
            assert den>0 and m==1
        else:
            z=1+dot(a,x)/(den*m)
            lo=min(lo,z);hi=max(hi,z)
    assert 0<lo<=hi<Fraction(21,10)
    return {'grid':b,'denominator':den,'nonzero':sum(v!=0 for v in x),'variables':size,
         'groups':[len(g) for g in E],'positive_checks':num,
         'non_target_density_lower_e9':lo*10**9//1,
         'non_target_density_upper_e9':-(-hi*10**9//1),'g':0,
         'ranks':[len(piv) for piv in echelon(E)]}

def probe(b):
    n0,size,E,ineq=kuz(b)
    C=[t for t in parts(b,3) if 2*t[-1]<b]
    Q=[t for t in parts(b,4) if 2*t[-1]<b]
    def value(A,cap=False):
        return 1+lp(n0,size,A,ineq,signed=False,cap=cap).fun
    def add(cond):
        return value(E+[[{n0+i*len(C)+j:1} for i,q in enumerate(Q)
                    for j,c in enumerate(C) if cond(q,c)]])
    print(json.dumps(dict(grid=b,groups=[value(E[:k]) for k in range(6,len(E)+1)],
         density_two=value(E,True),u={i:add(lambda q,c:q[0]<=i) for i in range(b//10,b//10+3)},
         x={i:add(lambda q,c:b-c[-1]<=i) for i in range(b//2+1,b//2+3)},
         all43=add(lambda q,c:True))),flush=True)
if __name__=='__main__':
    loc=Path(__file__).with_suffix('.weights.json')
    if '--probe' in sys.argv:
        for arg in sys.argv[2:]:probe(int(arg))
    else:
        if '--make' in sys.argv:
            data=[solve(int(arg)) for arg in sys.argv[2:]]
            res=[check(k) for k in data]
            Path(loc.name).write_text(json.dumps(data,separators=(',',':'))+'\n')
        else:res=[check(x) for x in json.loads(loc.read_text())]
        print(json.dumps(res,indent=2))
