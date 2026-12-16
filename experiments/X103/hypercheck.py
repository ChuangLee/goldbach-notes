"""Check the smooth extension on fixed examples. Run python3 -B verify.py with NumPy."""
import json
from math import ceil, sqrt
import numpy as np


def star(A):
    return A.T.conj()


def outer(x):
    return x[:, None] @ x[None, :].conj()


def random_complex(rng, shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def rotation(x, x0):
    K = np.outer(x0, x)-np.outer(x, x0)
    return np.eye(len(x))+K+K@K/(1+x0@x)


def split(y, r):
    n = len(y)
    if n<=r:
        sizes = [r-n+1]+[1]*(n-1)
        return np.sqrt(np.repeat(y/np.array(sizes), sizes)), None
    groups = np.arange(n)%r
    m = np.bincount(groups, weights=y)
    return np.sqrt(m), np.sqrt(y/m[groups])


def make_side(y0, r, rng):
    """Fix the initial orthobasis and perturbations once for the entire neighborhood."""
    n = len(y0)
    v = np.eye(r)[0]
    x0,_ = split(y0,r)
    U0 = np.eye(r,dtype=complex)
    if r>1:
        U0[1:,1:] = np.linalg.qr(random_complex(rng,(r-1,r-1)))[0]
    U0 = U0 @ rotation(x0,v)
    Z0 = random_complex(rng,(r,n))/sqrt(r)
    Z0[0,:] = 0
    def side(y,t):
        x,c=split(y,r)
        U=U0 @ rotation(x,x0)
        assert np.max(abs(U@x-v))<1e-12
        if n<=r:
            result=[U[:,:r-n+1]@star(U[:,:r-n+1])]
            return result+[outer(U[:,i]) for i in range(r-n+1,r)]
        Z=Z0.copy()
        for i in range(r):
            Z[:,i]=-(Z[:,i+r::r]@c[i+r::r])/c[i]
        eig,B=np.linalg.eigh(np.eye(r)+t*t*Z@star(Z))
        F=((B/np.sqrt(eig))@star(B))@(U[:,np.arange(n)%r]*c+t*Z)
        return [outer(f) for f in F.T]
    return side


def evaluate(p,q,z,seed):
    rng=np.random.default_rng(seed)
    r=ceil(sqrt(p+q-1))
    d=ceil(sqrt(p+q+z-1))
    def distribution(n):
        mass=rng.uniform(0.6,1.6,size=n)
        return mass/mass.sum()
    a,b=distribution(p),distribution(q)
    if p==q==2:
        a=b=np.array([0.5,0.5])
    y0=np.r_[a,b]
    A,B=make_side(a,r,rng),make_side(b,r,rng)
    def povm(y):
        pair=A(y[:p],0.065)+B(y[p:],0.065)
        assert np.max(abs(sum(pair[:p])-np.eye(r)))<1e-12
        assert np.max(abs(sum(pair[p:])-np.eye(r)))<1e-12
        assert np.max(abs(np.array([X[0,0] for X in pair])-y))<1e-12
        return pair
    families=[]
    for h in sorted(set((1,min(2,d),r,d))):
        P=np.diag(np.arange(d)<h).astype(float)
        s=min(r,h)
        rho=np.zeros(r)
        rho[0]=0.997
        rho[:s]+=0.003/s
        y=y0.copy()
        for step in range(30):
            pair=povm(y)
            reads=np.array([np.diag(X).real@rho for X in pair])
            err=max(abs(y0-reads))
            if err<1e-13:
                break
            y+=y0-reads
            y[:p]/=sum(y[:p])
            y[p:]/=sum(y[p:])
        assert err<1e-13
        J=np.eye(d,r)
        J[:s,:s]=np.diag(np.sqrt(rho[:s]))
        cells=[J@X@star(J)/mass for X,mass in zip(pair,y0)]
        for _ in range(z):
            g=random_complex(rng,d)
            cells.append(outer(g)/(g.conj()@P@g).real)
        mats=np.asarray(cells)
        rel=np.tensordot(np.r_[a,-b,np.zeros(z)],mats,axes=1)
        assert np.max(abs(rel))<1e-11
        assert max(abs(np.trace(P@X)-1) for X in cells)<1e-11
        assert min(np.linalg.eigvalsh(mats).ravel())>-1e-11
        extra=sum(np.linalg.matrix_rank(X,tol=1e-10)-1 for X in cells)
        assert extra==max(0,r-p)
        rows=np.column_stack((mats.real.reshape(len(cells),-1),mats.imag.reshape(len(cells),-1)))
        sig=np.linalg.svd(rows,compute_uv=False)
        assert (sig>1e-10).sum()==len(cells)-1
        families.append(dict(h=h,extra=int(extra),steps=step,
                         least_positive_sigma=float('%.6g'%sig[len(cells)-2])))
    return dict(p=p,q=q,z=z,r=r,d=d,probes=families)


def combinatorial():
    checks=0
    for r in range(2,32):
        for p in range(1,(r*r+1)//2+1):
            for q in range(max(p,(r-1)**2+2-p),r*r+2-p):
                u=max(p-r,0)
                w=q-r
                assert w>=0
                assert (u+r-1)//r+(w+r-1)//r<=r-1
                assert u+w<=r*r-(min(p,r)+r-1)
                checks+=1
        for k in range(1,r):
            assert k*(2*r-k-1)-(r-1)>=k*(r-1)
    return checks


if __name__=='__main__':
    cases=[(1,1,0),(1,1,6),(2,2,2),(1,4,4),(2,8,7),
           (3,7,0),(4,6,3),(5,5,5),(7,10,9),(13,13,0)]
    print(json.dumps(dict(scalar_cases=combinatorial(),
                      matrices=[evaluate(*c,773+i) for i,c in enumerate(cases)]),
                     indent=2))
