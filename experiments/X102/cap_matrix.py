"""Exact-integer audit of the four-block extension; scipy is only used to find a regular graph."""
import json,math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from fractions import Fraction as F

def prime(n):
    return all(n%i for i in range(2,math.isqrt(n)+1))
def sf(n):
    return all(n%(i*i) for i in range(2,math.isqrt(n)+1))
def create():
    base=[n for n in range(2001,4001) if sf(n)]
    P=[n for n in base if prime(n)]
    U=[n for n in base if math.gcd(n,6)==1 and not prime(n)]
    L=len(U); deg=175
    a=np.asarray(U,dtype=np.int64)
    ok=np.gcd(a[:,None],a[None,:])==1
    network=np.zeros((2*L+2,2*L+2),dtype=np.int64)
    network[0,1:L+1]=deg
    network[L+1:-1,-1]=deg
    network[1:L+1,L+1:-1]=ok
    m=maximum_flow(csr_matrix(network),0,2*L+1)
    assert m.flow_value==L*deg
    flow=m.flow.toarray()[1:L+1,L+1:-1].astype(np.int64)
    assert np.all(flow.sum(1)==deg) and np.all(flow.sum(0)==deg)
    assert np.all((flow==0)|(ok&(flow==1)))
    dy=[n for n in base if n%2==0 and n%3]
    dz=[n for n in base if n%3==0 and n%2]
    for v in dy[1:]:
        a=[w for w in dz if math.gcd(w,dy[0]*v)==1]
        if len(a)>=2:break
    uv=[dy[0],v];wv=a[:2]
    return P,U,uv,wv,flow,deg

def test():
    p,u,y,z,B,k=create()
    L=len(u);den=2*L*k
    rng=np.random.default_rng(73421)
    ans=[]
    for case in ('deleted-diagonal','include-diagonal','disjoint-prime-sets'):
        if case.startswith('disjoint'):
            pp,qq=p[:113],p[113:]
        else:pp=qq=p
        a,b=len(pp),len(qq)
        e=int(not case.startswith('disjoint'))
        C=a*(b-e)
        x=np.array(pp+u+y,dtype=np.int64); v=np.array(qq+u+z,dtype=np.int64)
        # denominator for extensions from an old off-diagonal deletion
        # arm row = -s_i/L; body row = S/(L*k) on a k-regular graph.
        # A nonzero signed auxiliary 2x2 rectangle also exercises d>1.
        for mode in ('all','matching','alternating','random'):
            D=np.zeros((a,b),dtype=np.int64)
            if mode=='all':D[:]=1
            if mode=='matching':
                target=pp[0]+qq[0 if case=='include-diagonal' else 1]
                D=(x[:a,None]+v[None,:b]==target).astype(np.int64)
            if mode=='alternating':
                D[0,-1]=D[1,-2]=1
                D[0,-2]=D[1,-1]=-1
            if mode=='random':D=rng.integers(-1,2,size=(a,b),dtype=np.int64)
            if case=='deleted-diagonal':np.fill_diagonal(D,0)
            s,t,tot=D.sum(1),D.sum(0),int(D.sum())
            w=np.zeros((len(x),len(v)),dtype=np.int64)
            w[:a,:b]=den*D
            w[:a,b:b+L]=-2*k*s[:,None]
            w[a:a+L,:b]=-2*k*t[None,:]
            w[a:a+L,b:b+L]=2*tot*B
            w[-2:,-2:]=tot*np.array([[1,-1],[-1,1]])
            # Auxiliary 2x2 are composites with equal short divisor profile on each side.
            assert abs(w).max()<=den
            assert not np.any(w[(np.gcd(x[:,None],v[None,:])>1)&(x[:,None]!=v[None,:])])
            if case=='deleted-diagonal':assert not np.any(w[x[:,None]==v[None,:]])
            for d in range(1,5):
                assert not np.any(w[x%d==0,:].sum(0))
                assert not np.any(w[:,v%d==0].sum(1))
            # Test the pairing operator on an independently generated observable.
            g=rng.integers(-2,3,size=w.shape,dtype=np.int64)
            h=den*g[:a,:b]-2*k*(g[:a,b:b+L].sum(1)[:,None]+g[a:a+L,:b].sum(0)[None,:])
            h+=2*(g[a:a+L,b:b+L]*B).sum()+g[-2,-2]+g[-1,-1]-g[-1,-2]-g[-2,-1]
            assert (h*D).sum()==(g*w).sum()
            peak=max(abs(w[a:,:]).max(),abs(w[:a,b:]).max())
            if mode=='alternating':assert not peak
            ans.append(dict(case=case,mode=mode,dims=[a,b],sum_D=tot,peak=str(F(int(peak),den))))
    return dict(degree=k,rough_composites=L,primes=len(p),extra_block=[y,z],threshold=4,rows=ans)
if __name__=='__main__':
    print(json.dumps(test(),indent=2,ensure_ascii=False))
