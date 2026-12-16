"""Real short-divisor collisions and independent rank tests of SPAN. Python 3.10+."""
import itertools as it
import math
import json
import random
from collections import Counter
from pathlib import Path
from scale_check import prime


def cycles(q):
    seen = set()
    for i in range(len(q)):
        if i not in seen:
            a = []
            while i not in seen:
                seen.add(i)
                a.append(i)
                i = q[i]
            yield tuple(a)


def all_div(factors):
    ds = [1]
    for f in factors:
        ds += [f*d for d in ds]
    return ds


def labels(base, D, sigma, taken):
    r = len(base)
    lab = {}
    for k in range(1, r+1):
        for B in it.combinations(range(r), k):
            v = math.prod(base[i] for i in B)
            for order in it.permutations(B[1:]):
                C = B[:1]+order
                p = v if k == 1 else v+sigma*D
                while k >= 3 and (p in taken or not prime(p)):
                    p += sigma*D
                assert p not in taken and prime(p) and math.gcd(p, D) == 1
                lab[C] = p
                taken.add(p)
    return lab


def table(base, D, sigma, taken):
    lab = labels(base, D, sigma, taken)
    r = len(base)
    rows = {}
    for perm in it.permutations(range(r)):
        pp = tuple(lab[v] for v in cycles(perm))
        n = math.prod(pp)
        assert n not in rows and len(set(pp)) == len(pp)
        assert (n-math.prod(base)) % D == 0
        rows[n] = ((-1)**(len(pp)+1), pp)
    assert len(rows) == math.factorial(r)
    assert sum(s for s, pp in rows.values() if len(pp) == 1) == math.factorial(r-1)
    return rows, {''.join(map(str, C)):p for C,p in lab.items()}


def real(M,sigma,ps,qs):
    r = len(ps)
    assert len(qs) == r
    s = r//2
    D = math.lcm(2,M)
    used = set()
    A,labs_a = table(ps,D,sigma,used)
    B,labs_b = table(qs,D,sigma,used)
    X = sum(min(n for n, (sgn,pp) in T.items() if len(pp)==1) for T in [A,B])
    L = min(min(A),min(B))
    assert L > X//4 and max(max(A),max(B)) <= X
    a,b = (1,3) if r == 2 else (r-2,r-1)
    def short(d):
        return d**b <= X**a
    def ds(t):
        return {n: [d for d in all_div(pp) if short(d)] for n,(sign,pp) in t.items()}
    da,db = ds(A),ds(B)
    pos,neg = Counter(),Counter()
    count,pp = Counter(),Counter()
    for n,(u,xx) in A.items():
        for m,(v,yy) in B.items():
            assert (n+m-X) % M == 0
            sign = u*v
            count[sign] += 1
            pp[sign] += int(len(xx)==len(yy)==1)
            t = pos if sign == 1 else neg
            t.update((0,m,d) for d in da[n])
            t.update((1,n,d) for d in db[m])
    assert pos == neg
    assert pp[1] == math.factorial(r-1)**2 and pp[-1] == 0
    assert count[1] == count[-1] == math.factorial(r)**2//2
    def branch(T,base,lab):
        lo,hi = min(T),max(T)
        assert (hi-lo) % D == 0
        if r == 2:
            assert hi-lo == D
        elif r % 2 == 0:
            # (U^(1/s) - L^(1/s)) > D, here r=4
            assert r == 4 and hi-lo > D**2 and (hi-lo-D**2)**2 > 4*D**2*lo
        elif r == 3:
            assert (hi-lo)**3 > D**3*lo
        else:
            # Here r=5. A directed ceiling on L^(1/r) suffices.
            assert r == 5
            y = math.floor(lo**(1/r))
            while y**r < lo: y += 1
            assert (y-1)**r < lo and hi-lo > 2*D*y**3+D*D*y
        return dict(base=base,labels=lab,L=lo,U=hi,width=hi-lo,
                    ratio=round((hi-lo)/(D*s*lo**(1-2/r)),9))
    H = max(A)+max(B)-min(A)-min(B)
    return dict(r=r,theta=f'{a}/{b}',M=M,D=D,sigma=sigma,X=X,
                interval=[min(A)+min(B),max(A)+max(B)],H=H,cX=L,
                PP=[pp[1],pp[-1]],rows_each=count[1],equal_addresses=len(pos),
                ratio=round(H/(2*D*s*L**(1-2/r)),9),
                A=branch(A,ps,labs_a),B=branch(B,qs,labs_b))


# The rank test uses the original line constraints before tensor factorization.
def rref(t,p):
    a = [[v%p for v in row] for row in t]
    piv = []
    if not a: return [],[]
    for j in range(len(a[0])):
        i = len(piv)
        u = next((k for k in range(i,len(a)) if a[k][j]),None)
        if u is None: continue
        a[u],a[i] = a[i],a[u]
        m = pow(a[i][j],-1,p)
        a[i] = [x*m%p for x in a[i]]
        for k,row in enumerate(a):
            if k!=i and row[j]:
                a[k]=[(x-row[j]*y)%p for x,y in zip(row,a[i])]
        piv.append(j)
    return a[:len(piv)],piv


def min_basis(mat,p):
    rows,piv = rref(mat,p)
    free = [j for j in range(len(mat[0])) if j not in piv]
    b = []
    for j in free:
        v = [0]*len(mat[0])
        v[j] = 1
        for u,i in zip(rows,piv):
            v[i] = -u[j]%p
        b.append(v)
    b,_ = rref(b,p)
    tails = {}
    for v in reversed(b):
        while True:
            j=max(i for i,x in enumerate(v) if x)
            if j not in tails:
                tails[j]=v
                break
            w=tails[j]
            t=v[j]*pow(w[j],-1,p)%p
            v[:]=[(x-t*y)%p for x,y in zip(v,w)]
    assert len(tails)==len(b)
    return b


def rank_check():
    rng=random.Random(1337)
    total=Counter()
    for rep in range(80):
        P=(2,3,101,7)[rep%4]
        dims=[rng.randrange(2,5) for _ in range(2+(rep%3==1))]
        ds=[range(n) for n in dims]
        mats=[[[rng.randrange(P) for _ in range(n)] for _ in range(rng.randrange(1,n))] for n in dims]
        bas=[min_basis(mat,P) for mat in mats]
        cells=list(it.product(*ds))
        k=len(cells)
        allrows=[]
        for i,mat in enumerate(mats):
            for coord in it.product(*(ds[:i]+ds[i+1:])):
                for v in mat:
                    allrows.append([v[x[i]] if x[:i]+x[i+1:]==coord else 0 for x in cells])
        tb=[[math.prod(v[j] for v,j in zip(b,x))%P for x in cells] for b in it.product(*bas)]
        objective=[rng.randrange(P) for _ in range(k)]
        def ev(a,x):
            return sum(i*j for i,j in zip(a,x))%P
        for f in (lambda x:sum(x),lambda x:math.prod(i+1 for i in x)):
            val=list(map(f,cells))
            limits=sorted(set(val))
            left=[];right=[]
            for row in tb:
                live=[s for s,v in zip(val,row) if v]
                left.append(min(live));right.append(max(live))
            for a,b in it.combinations_with_replacement(limits,2):
                ix=[i for i,v in enumerate(val) if a<=v<=b]
                cand=[row for l,h,row in zip(left,right,tb) if l>=a and h<=b]
                eq=[[v[i] for i in ix] for v in allrows]
                basis,_=rref(eq,P)
                assert len(basis)+len(cand)==len(ix)
                obj=[objective[i] for i in ix]
                visible=any(ev(objective,row) for row in cand)
                assert (len(rref(basis+[obj],P)[0])>len(basis))==visible
                total['rank_tests']+=1
                total['nonzero_target']+=int(visible)
                total['nontrivial_kernel']+=int(bool(cand))
                total['three_axes']+=int(len(dims)==3)
    return dict(total)


def main():
    data=dict(ranks=rank_check(),real=[
        real(1,-1,[1033,1051],[1163,1181]),
        real(2,-1,[10459,10501,10531],[10487,10529,10589]),
        real(1,-1,[25799,25919,26141,26339],[25841,26111,26669,26699]),
        real(30,1,[14431,14447,14449,14489],[14537,14549,14551,14593]),
        real(210,1,[3257,3371,3391,3449,3559],[3329,3361,3433,3517,3583])])
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
    print(data['ranks'])
    for row in data['real']:
        print(*(row[k] for k in ('r','M','X','H','ratio','PP','equal_addresses')))


if __name__=='__main__':
    main()
