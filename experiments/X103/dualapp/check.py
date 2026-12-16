"""Exact checks of the transfer tests, with Python's standard library."""
from fractions import Fraction as F
from itertools import product, combinations
from math import prod
from pathlib import Path
import json
import sys

ROOT=Path(__file__).resolve().parent


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mul(x,y):
    return tuple(a*b for a,b in zip(x,y))


def independent(rows):
    basis={}
    for row in rows:
        w=list(map(F,row))
        for j,pivot in basis.items():
            if w[j]:
                w=[a-w[j]*b for a,b in zip(w,pivot)]
        if any(w):
            j=next(i for i,x in enumerate(w) if x)
            basis[j]=[a/w[j] for a in w]
    return list(basis.values())


def layers(points,steps):
    one=[1]*len(points)
    features=[one,*zip(*points)]
    flag=[[one]]
    for _ in range(steps):
        flag.append(independent(mul(v,u) for v in flag[-1] for u in features))
    return flag


def annihilator(z,space):
    assert all(dot(z,v)==0 for v in space)


def unit(v):
    return sum(map(abs,v))


def certify(values,space,approx,dual,error):
    annihilator(dual,space)
    assert len(independent(space+[approx]))==len(independent(space))
    assert max(abs(x-y) for x,y in zip(values,approx))==error
    assert abs(dot(values,dual))==error*unit(dual)


def four_bits():
    Y=[p for p in product((0,1),repeat=4) if sum(p)!=1]
    lam=[(-1)**sum(p)*(1-sum(p)) for p in Y]
    def flag_value(p):
        a=tuple(i+1 for i,t in enumerate(p) if t)
        return int(a in [(1,2),(3,4)])-int(a in [(1,3),(2,4)])
    g=[flag_value(p) for p in Y]
    A=layers(Y,3)
    assert list(map(len,A))==[1,5,11,12]
    annihilator(lam,A[2])
    certify(g,A[1],[0]*len(Y),g,F(1))
    out={'base_dimensions':list(map(len,A)),'base_error':1}
    for bit in [False,True]:
        X,z,dual,W,h,f=[],[],[],[],[],[]
        for p,w,r in zip(Y,lam,g):
            values=[-2,2] if not sum(p) else [r]
            for v in values:
                codes=([a for a in product((0,1),repeat=4) if sum(a)==v+2] if bit else [(v,)])
                a=F(r,4) if sum(p) else -F(v,8)
                for code in codes:
                    X.append((*p,*code))
                    z.append(F(w,len(values)*len(codes)))
                    dual.append(a/len(codes))
                    W.append(1 if w>0 else -1)
                    h.append(r)
                    f.append(v)
        B=layers(X,2)
        certify(W,B[2],[0]*len(X),z,F(1))
        certify(h,B[1],[F(v,3) for v in f],dual,F(2,3))
        out['Boolean' if bit else 'real']={'support':len(X),'top_error':1,
                  'low_error':'2/3','ranks':list(map(len,B))}
    return out


def one_extra_bit():
    omega=[(0,0,0),(0,1,1),(1,0,1),(1,1,0),(1,1,1)]
    Fxy=[(-1)**(x+y) for x,y,c in omega]
    p=[F(1+2*x+2*y-4*c,3) for x,y,c in omega]
    z=[1,-1,-1,-1,2]
    certify(Fxy,layers(omega,1)[1],p,z,F(2,3))
    return {'rows':omega,'signed_witness':z,'parity_error':'2/3'}


def cycle(n):
    points=[edge for j in range(n) for edge in [(j,j),((j+1)%n,j)]]
    bits=[tuple(int(i==q) for q in range(n))+tuple(int(j==q) for q in range(n))
          for i,j in points]
    flag=layers(bits,2)
    z=[(-1)**k for k in range(2*n)]
    assert list(map(len,flag))==[1,2*n-1,2*n]
    annihilator(z,flag[1])
    masses={}
    for (i,j),v in zip(points,z):
        key=(i%2,j%2)
        masses[key]=masses.get(key,0)+v
    assert {v*(-1)**sum(k) for k,v in masses.items()}=={n//2}
    return {'edges':2*n,'packet_volume':n,
            'parity_error':str(F(4*(n//2),unit(z))),
            'samples_per_fiber':(n//2 if n%2==0 else None)}


def grid():
    axes=[(-3,1,4),(0,2),(1,5,9)]
    costs=[2,1,3]
    Y=list(product(*axes))
    lam=[F(1,prod(prod(x-t for t in a if t!=x) for a,x in zip(axes,p))) for p in Y]
    rows=[]
    for exp in product(*(range(len(a)) for a in axes)):
        d=dot(exp,costs)
        v=tuple(prod(x**r for x,r in zip(y,exp)) for y in Y)
        rows.append((d,v))
    s=max(d for d,v in rows)
    spaces=[[v for d,v in rows if d<=a] for a in range(s+1)]
    assert len(independent(spaces[s]))==len(Y)
    for a in range(s):
        left=spaces[a]
        right=spaces[s-1-a]
        assert len(left)+len(right)==len(Y)
        for w in right:
            annihilator(mul(lam,w),left)
    return {'axes':axes,'costs':costs,'dimensions':list(map(len,spaces))}


def scalar():
    x=[0,1,3,4]
    g=[1,-2,2,-1]
    A=layers([(t,) for t in x],3)
    annihilator(g,A[2])
    assert any(dot(g,v) for v in A[3])
    pos=[0,3,3]
    neg=[1,1,4]
    for m in (1,2):
        assert not {sum(t) for t in combinations(pos,m)} & {sum(t) for t in combinations(neg,m)}
    return {'positive':pos,'negative':neg,'breaks_at':3}


def main():
    doc={'nonsymmetric':four_bits(),'one_gate':one_extra_bit(),
         'cycles':[cycle(n) for n in (3,4,6)],'grid':grid(),'scalar':scalar()}
    rendered=json.dumps(doc,indent=2)+'\n'
    path=ROOT/'check.json'
    if '--write' in sys.argv:
        path.write_text(rendered)
    assert path.read_text()==rendered
    print('Matched exact primal and dual witnesses for both counterexamples.')
    print(doc['nonsymmetric'])
    print(doc['cycles'])


if __name__=='__main__':
    main()
