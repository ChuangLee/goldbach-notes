#!/usr/bin/env python3
"""X98. A rank-two perturbation with no terms of total order twelve.
Uses moments93.py in the same directory. Standard library only.
"""
from moments93 import chart,split,determinant,values,evalat,basis_set,F,factorial,prod
import json

TABLES={
    'H': [
        [9999988813059, -4891422798234, -10000011186941, 4213252842983, 5093856136730, -590375248833, 7598792497953, -1284047995542, -10000011186941, 6449341217234, -1602425724488],
        [2179737556016, -4797148991645, 10000011186941, -6047781775765, -1410024020671, 252504502529, -4809788269824, -2074295534715, 9999988813059, -6465913823117, 1652928789193],
        [-5087772108738, 8353007288002, -9999988813059, 5830530286623, 612955883351, 301451094656, 745194591981, 2352057226585, -6295446823592, 3831003233645, -906152640927],
    ],
    'G': [
        [-10000011186941, 6080077382395, 7067350545254, -9999988813059, 4361144130704, 1620979057052, -9999988813059, -9999988813059, 42855726207, 2095622290081, -573243324092],
        [-7752668649663, 9999988813059, -6250343538959, 3769319078797, -1578305809195, 147612562166, -2897475066130, 3653360986887, 83319439771, -785469155266, 405382079327],
    ],
}
def certify(eta=F(1,10**13),gain=F(2,10**4)):
    D=F(1,3)
    N=6
    R=6
    G=5
    if not __debug__:raise RuntimeError('Use Python with assertions enabled.')
    assert D==F(1,3) and G<N
    start=int(1/D)+1
    bs=basis_set(R)
    def weights(S,K):
        assert len(TABLES[S])==K-start+1
        assert all(len(c)==len(bs) for c in TABLES[S])
        W={(n,r):z for n,row in enumerate(TABLES[S],start) for r,z in zip(bs,row) if z}
        p=evalat([F(1)],D,2,N,R,W)
        e=eta*sum(n*(2*n-1)*abs(c)*n**len(s) for (n,s),c in W.items())
        assert p>e
        return W,p,e
    H,h,x=weights('H',N)
    A,g,y=weights('G',G)
    normerr=4*x/(h-x)+3*y/(g-y)
    assert normerr<gain
    T=dict(D=str(D),N=N,G=G,R=R,eta=str(eta),gain=str(gain),P_H=str(h),P_G=str(g),
           error_H=str(x),error_G=str(y),normerr=str(normerr),panels=[])
    first=h.denominator*g.numerator;other=g.denominator*h.numerator
    den=h.numerator*g.numerator
    target=(1-gain)**2
    # Keep independent witnesses for the two uncancelled products.
    g2=evalat((F(7,10),F(3,10)),D,2,N,R,A)/g
    h6=evalat((F(1,6),)*6,D,0,N,R,H)/h
    assert abs(g2)-3*y/(g-y)>F(105,100)
    assert abs(h6)-2*x/(h-x)>F(19,100)
    T['G2_abs_at_7_3']=str(abs(g2))
    T['H6_abs_at_equal']=str(abs(h6))
    T['weights']=TABLES
    T['indices']=bs
    T['total_ceiling']=N+G
    T['nonP_norm_ceil_e12']=ceiling= -(-(1-gain+normerr)*10**12//1)
    assert ceiling<10**12
    def ce(q):return -(-q*10**12//1)
    def check(V,m):
        k=len(V)
        H0,B,f=values(V,D,m,N,R,H)
        G0,C,t=values(V,D,m,N,R,A)
        assert B==C and f==t
        S=B*den
        def square(s):
            a=H0.get(s,0)*first
            b=G0.get(s,0)*other-a
            return a*a+b*b
        indices=H0.keys()|G0.keys()
        top=max((square(s)*prod(f[(s>>(4*j))&15] for j in range(k))**2
                 for s in indices),default=0)
        cap=F(top,(f[-1]*S)**2)
        if cap>target:
            for i,v in enumerate(V):
                z=F(square((N+R)<<(4*i)),S*S)
                if z<=target:continue
                a=evalat(v,D,m,N,R,H)/h
                b=evalat(v,D,m,N,R,A)/g
                assert a*a+(b-a)**2==z
                print('OVER',k,m,[float(q) for q in v],float(a),float(b-a),float(z),flush=True)
                return None,0
        return cap,len(indices)
    for k in range(2,N+1):
        calls=0;depth=0;top=F(0);terms=0;vol=F(0)
        def walk(V,m,d):
            nonlocal calls,depth,top,terms
            calls+=1
            cap,count=check(V,m)
            if cap is None:return False
            if cap<=target:
                top=max(cap,top);terms+=count;depth=max(d,depth)
                return True
            assert d<64
            return all(walk(U,m,d+1) for U in split(V))
        for m in range(4):
            for V in chart(k,D,m):
                vol+=abs(determinant(V))
                assert walk(V,m,0)
        assert vol==F(1,factorial(k))
        row=dict(k=k,calls=calls,depth=depth,terms=terms,volume=str(vol),square_ceil_e12=ce(top))
        T['panels'].append(row)
    return T

if __name__=='__main__':
    print(json.dumps(certify(),indent=2))
