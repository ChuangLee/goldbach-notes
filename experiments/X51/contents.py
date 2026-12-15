"""Exhaustive cross-check of projected ambiguity, not just one decision."""
from fractions import Fraction
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
import json,sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'x/kg'))
import histogram,tilings as T
from quotient import Span


def generate(m,h,j,z):
    # Exact equations in labelled lock counts, in the integer-shape quotient.
    shapes=T.parts(m,m)
    cols=T.columns(shapes,[(h,Fraction(1),0,0),(j,Fraction(z),0,0)])
    s=Span()
    for i,(name,col) in enumerate(cols.items()):
        s.insert(i,col)
    for w in shapes:
        if w in s.pivots:
            continue
        a={w:Fraction(1)}
        for piv,(row,_) in reversed(list(s.pivots.items())):
            a[piv]=-sum(x*a.get(t,0) for t,x in row.items() if t!=piv)
        a={k:x for k,x in a.items() if x}
        assert not any(sum(a.get(k,0)*x for k,x in col.items()) for col in cols.values())
        hist={}
        for t,x in a.items():
            hist[len(t)]=hist.get(len(t),0)+x
        yield a,{k:x for k,x in hist.items() if x}


def divisible(f,g):
    if not g:
        return not f
    v=dict(f)
    while v:
        t=max(v)-len(g)+1
        if t<0:
            return False
        c=Fraction(v[max(v)],g[-1])
        for k,x in enumerate(g):
            v[t+k]=v.get(t+k,0)-c*x
            if not v[t+k]:
                del v[t+k]
    return True


def check(m,h,j,z):
    form=histogram.solve(dict(m=m,h=h,j=j,z=z))
    basis=Span()
    count=0
    for i,(_,v) in enumerate(generate(m,h,j,z)):
        assert divisible(v,form['generator']),(m,h,j,z,v,form)
        basis.insert(i,v)
        count+=1
    assert form['dimension']==len(basis.pivots)
    assert form['old']['possible']==form['possible']
    return [count,len(basis.pivots),form['generator']]


def contrast():
    # Give all global residue counts modulo 2 and modulo 3 simultaneously.
    m,h=7,2
    old=list(generate(m,h,h,-1))
    span=Span()
    for i,(_,v) in enumerate(old):
        span.insert(i,v)
    unused,recipe=span.reduce({1:1,7:-1})
    assert not unused
    y={}
    for i,v in recipe.items():
        for w,x in old[i][0].items():
            y[w]=y.get(w,0)+Fraction(v*x,T.multiplicity(w))
    d=lcm(*(a.denominator for a in y.values()))
    n=gcd(*(int(d*a) for a in y.values()))
    w={k:int(d*x)//n for k,x in y.items() if x}
    T.check_rival(m,[(h,1,0,0),(h,-1,0,0)],w)
    hist=[sum(T.multiplicity(t)*x for t,x in w.items() if len(t)==k) for k in range(1,m+1)]
    assert hist[0]==-hist[-1] and hist[0] and not any(hist[1:-1])
    for b in (2,3,6):
        for j in range(b):
            assert not sum(v for k,v in enumerate(hist,1) if k%b==j)
    return dict(m=m,through=h,weights={T.key(k):v for k,v in sorted(w.items())},histogram=hist)


def run():
    records={}
    total=0
    for z in ['-1','-2','-1/2','-3/2','-2/3','-4/3']:
        rows=[]
        for m in range(2,11):
            rows.extend(check(m,h,j,z) for h in range(m) for j in range(m))
        total+=len(rows)
        records[z]=dict(cases=len(rows),nullity=sum(x[0] for x in rows),
                        projected=sum(x[1] for x in rows),
                        sha256=sha256(json.dumps(rows).encode()).hexdigest())
        print(z,records[z],flush=True)
    high=histogram.solve(dict(m=1000003,h=375001,j=375001,z=-1))
    assert high['generator']==[0,-1,0,1]
    return dict(total=total,records=records,large=high,residues=contrast())


if __name__=='__main__':
    out=run()
    raw=json.dumps(out,sort_keys=True,indent=2)+'\n'
    f=HERE/'contents.json'
    if '--check' in sys.argv:
        assert f.read_text()==raw
    else:
        f.write_text(raw)
    print(out['large'],out['residues'])
