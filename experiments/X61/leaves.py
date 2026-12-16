"""真实反射矩阵的精确分解，有限小素数带与远带变体。"""
from collections import Counter,defaultdict
from fractions import Fraction
import math,json,sys,pathlib,hashlib

def primes(a,b):
    return [n for n in range(max(2,a),b+1) if all(n%p for p in range(2,math.isqrt(n)+1))]
def rank(c):
    # 稀疏矩阵，逐个主元做有理消去。
    rows=defaultdict(dict)
    for (x,y),n in c.items():
        rows[x][y]=Fraction(n)
    pivots={}
    for x,r in rows.items():
        while r:
            y=next(iter(r))
            if y not in pivots:
                pivots[y]=r
                break
            p=pivots[y]
            t=r[y]/p[y]
            for j,z in p.items():
                q=r.get(j,0)-t*z
                if q:r[j]=q
                else:r.pop(j,None)
    return len(pivots)

def evaluate(N,a,b,far):
    P=[p for p in primes(a,b) if N%p]
    Q=[p for p in primes(*far) if N%p] if far else []
    assert P and not set(P)&set(Q)
    def R(n):
        for p in P:
            while n%p==0:n//=p
        return n
    def E(n):
        return all(n%p for p in Q)
    mat=Counter()
    matching=[]
    one=0
    rows=[]
    for n in range((N+3)//4,3*N//4+1):
        y=N-n
        if not E(n) or not E(y):continue
        u,v=R(n),R(y)
        one+=u==n
        if u==n and v==y:matching.append((u,v))
        else:mat[u,v]+=1
        rows.append((n,y,u,v))
    small=N//a
    assert all(u<=small or v<=small for u,v in mat)
    assert not {u for u,v in mat}&{u for u,v in matching}
    assert not {v for u,v in mat}&{v for u,v in matching}
    assert len(matching)==len({u for u,v in matching})==len({v for u,v in matching})
    rr=rank(mat)
    assert rr<=2*small
    m=len(matching)
    trial=m//2+2*small+1
    q=max(m-trial+2*small+1,0)
    e=(q//2)*(q-q//2)
    assert 4*e<=q*q
    # 对向错误：把有一端未删的行全当孤立边，会有多个 n 共享同一右端。
    hist=Counter(v for n,y,u,v in rows if u==n)
    witness=next((v for v,ct in sorted(hist.items()) if ct>=2),None)
    clash=[n for n,y,u,v in rows if u==n and v==witness][:2]
    if witness is not None:
        assert len(clash)==2 and R(N-clash[0])==R(N-clash[1])
    # 先验保留同一带和余类，重排两侧匹配的一端，破坏反射等式。
    wrong=sum(x+matching[(i+1)%m][1]==N for i,(x,y) in enumerate(matching))
    assert m>1 and wrong==0
    return dict(N=N,strip=[a,b],far=far,rows=len(rows),single=one,m=m,
                rank_H=m+rr,rank_rest=rr,rank_bound=2*small,probe_rank=trial,
                signed_bounds=[max(m-trial,0),max(m-trial+2*small,0)],
                cut_upper=str(Fraction(e,q)) if q else "0",collision=clash,
                wrong_matches=wrong,
                sha256=hashlib.sha256(json.dumps(rows).encode()).hexdigest())

def main():
    path=pathlib.Path(__file__).with_name('leaves.json')
    ans=[]
    for a in [(210,31,83,[]),(840,31,83,[]),(2310,31,83,[]),
              (4096,17,61,[67,149]),(30030,31,83,[89,181])]:
        z=evaluate(*a)
        print(z['N'],z['rows'],z['single'],z['m'],z['rank_rest'],z['rank_H'],z['collision'])
        ans.append(z)
    if '--verify' in sys.argv:
        assert ans==json.loads(path.read_text())
    else:path.write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':main()
