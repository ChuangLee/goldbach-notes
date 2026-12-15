"""Hermitian partial traces, temperature variations and particle sampling.
Only NumPy. The finite grids below test identities, not optimality over all products.
"""
from itertools import combinations, product
from math import sqrt, log
import json
import numpy as np

def basis(d):
    h=[]
    for i in range(d):
        for j in range(i+1):
            z=np.zeros((d,d),complex)
            z[i,j]=1
            if i==j:
                h.append(z)
            else:
                h.extend([(z+z.T)/sqrt(2),1j*(z-z.T)/sqrt(2)])
    v=np.array(h)
    assert np.allclose(np.einsum('aij,bji->ab',v,v),np.eye(d*d))
    return v
def random_h(n,rng):
    z=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    z+=z.conj().T
    return z/abs(np.linalg.eigvalsh(z)).max()
def stress(d,k,seed):
    B=basis(d)
    m=d**(k-1)
    g=np.random.default_rng(seed)
    for _ in range(8):
        H=random_h(d*m,g)
        D=np.einsum('aij,jsit->ast',B,H.reshape(d,m,d,m))
        assert np.allclose(D,D.conj().transpose(0,2,1))
        assert np.allclose(H,sum(np.kron(x,w) for x,w in zip(B,D)))
        R=(H@H).reshape(d,m,d,m).trace(axis1=0,axis2=2)
        assert np.allclose((D@D).sum(axis=0),R)
        assert np.linalg.eigvalsh(R).max() <= d+1e-10
    return [d,k,8]
def psi(x,t):
    top=x.max()
    if t==0.:
        return top
    return top+t*np.log(np.exp((x-top)/t).mean())
def entropy(p):
    p=p[p>0]
    return -p@np.log(p)
def response(d,seed):
    ts=[0.,.0001,.005,.03,.1,.3,1.,3.,11.,100.,1.e4]
    r=np.random.default_rng(seed)
    g=lambda t: t*log(d) if t<=1/sqrt(2*log(d)) else sqrt(2*log(d))-1/(2*t)
    cases=0
    largest=0
    for _ in range(13):
        a,b=random_h(d,r),random_h(d,r)
        x,y=map(np.linalg.eigvalsh,[a,b])
        norm=abs(np.linalg.eigvalsh(a-b)).max()
        for t in ts[1:]:
            p=np.exp((x-x.max())/t)
            p/=p.sum()
            assert abs(x@p+t*(entropy(p)-log(d))-psi(x,t))<1e-9
            assert log(d)-entropy(p)<=min(log(d),.5/t**2)+1e-10
        for t,u in product(ts,repeat=2):
            assert abs(psi(x,t)-psi(y,u))<=norm+abs(g(t)-g(u))+1e-9
            if t!=u:
                diff=abs(psi(x,t)-psi(x,u))
                assert diff<=abs(g(t)-g(u))+1e-9
                largest=max(largest,diff/abs(g(t)-g(u)))
            cases+=1
    return [d,cases,round(float(largest),6)]
def place(h,i,j,n):
    p=[i,j]+[s for s in range(n) if s not in [i,j]]
    z=np.kron(h,np.eye(2**(n-2)))
    order=[p.index(a) for a in range(n)]
    return z.reshape([2]*(2*n)).transpose(order+[n+a for a in order]).reshape(z.shape)
def true_values(table,A):
    n=len(A)
    W=sum(place(table[A[i],A[j]],i,j,n) for i,j in combinations(range(n),2))/n**2
    eig=np.linalg.eigvalsh(W)
    # Exactly center the entropy by T log(d) for both sample and population.
    vals=[]
    for t in [0.,.005,.05,.5,5.,50.]:
        z=psi(eig,t/n)
        if t:
            p=np.exp((eig-eig.max())*n/t)
            p/=p.sum()
            assert abs(p@eig+t*(entropy(p)/n-log(2))-z)<1e-10
        vals.append(z)
    return np.array(vals)
def sample(seed):
    r=np.random.default_rng(seed)
    pop=tuple(range(6))
    t={e:random_h(4,r) for e in combinations(pop,2)}
    A=true_values(t,pop)
    rows=np.array([true_values(t,s) for s in combinations(pop,4)])
    err=abs(rows-A)
    assert abs(np.trace(t[0,1]@t[1,2]-t[1,2]@t[0,1]))<1e-12
    assert np.linalg.norm(place(t[0,1],0,1,3)@place(t[1,2],1,2,3)-
                          place(t[1,2],1,2,3)@place(t[0,1],0,1,3))>.01
    return dict(n=len(pop),q=4,samples=len(rows),centered=list(np.round(A,8)),
                mean_grid_sup=round(float(err.max(axis=1).mean()),8),
                sup_grid_mean=round(float(err.mean(axis=0).max()),8))
def control():
    # The traceless Pauli Y direction is missed by a symmetric real basis.
    B=np.array([[0,-1j],[1j,0]])
    h=np.kron(B,np.diag([1.,-1.]))
    dropped=0
    for x in basis(2):
        z=np.einsum('ij,jsit->st',x,h.reshape(2,2,2,2))
        if np.any(x.imag):
            dropped+=np.trace(z@z).real
        else:
            assert np.allclose(z,0.)
    assert abs(dropped-4)<1e-10
    return dict(real_only=0,full_partial_square_trace=4,zero_hamiltonian_wrong_entropy_normalization_gap_per_temperature=round(2*log(2),8))
if __name__=='__main__':
    print(json.dumps(dict(square=[stress(d,k,23*d+k) for d,k in [(2,2),(2,3),(3,2),(3,3),(5,2)]],
                          thermal=[response(d,41+d) for d in [2,3,9]],
                          sampling=[sample(s) for s in [44,580]],control=control()),indent=2,sort_keys=True))
