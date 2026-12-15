"""X51 supplementary test. NumPy. Inputs are X50's pilot and six original transfer N."""
import json,sys
import numpy as np
from math import isqrt, factorial, sqrt
from pathlib import Path
from fractions import Fraction as Q

X50=Path(__file__).resolve().parents[2]/'X50'
TAU=(1-1/sqrt(2))/2

def rows(N,spf,reference,rolled):
    lo,hi=N//4+1,N//3
    p=np.arange(lo+(1-lo%2),hi+1,2,dtype=np.int64)
    p=p[spf[p//2]==0]
    if rolled:
        p=p+210
        p=np.where(p>hi,p-210*((p-lo)//210),p)
    n=N-p
    z=n.copy()
    count=np.zeros_like(z)
    sq=np.ones(len(z),dtype=bool)
    factors=[]
    while (z>1).any():
        d=spf[z//2]
        q=np.where(d==0,z,d)
        if factors:
            sq&=(q==1)|(q!=factors[-1])
        count+=(q>1)
        factors.append(q)
        z//=q
    count[~sq]=0
    hist=np.bincount(count,minlength=11)
    assert list(hist)==reference['count']
    unit=reference['unit']
    valid=count>=2
    t=[np.where(q[valid]>1,np.log(q[valid])/np.log(n[valid]),1.) for q in factors]
    x,y,z=t[:3]
    k=count[valid]
    h=4*x*(1-x)
    b=np.where(k==2,h,np.where(k==3,8*x*y-2*np.maximum(0,1-2*z)**2,0.))
    assert abs(b.sum()*unit-reference['r2']['low'])<3e-8
    keep=x>TAU
    left=b[~keep].sum()*unit
    p=p[valid][keep];n=n[valid][keep];b=b[keep];h=h[keep];k=k[keep]
    a=1-2*x[keep]
    assert min(a)>0 and max(k)<=6
    rest=[q[keep] for q in t[1:6]]
    f=np.ones_like(a)
    g=f.copy()
    for j,y in enumerate(rest):
        s=np.maximum(0,1-2*y/a)
        f-=s
        g-=s**3
        for u in rest[:j]:
            s=np.maximum(0,1-2*(y+u)/a)
            f+=s
            g+=s**3
    assert (g*h+1e-11>=b).all() and (h+1e-11>=b).all()
    assert (f*h+np.where(k==5,2-sqrt(2),np.where(k==6,1.5,0))*h+1e-11>=b).all()
    bad=f< -1e-10
    out=dict(L2=left,R2=b.sum()*unit,minimum=h.sum()*unit,J1=(f*h).sum()*unit,
             J3=(g*h).sum()*unit,negative_mass=(-f[bad]*h[bad]).sum()*unit,
             right_rows=len(k),negative_rows=int(bad.sum()))
    if bad.any():
        i=(h*f).argmin()
        out['lowest']=dict(p=int(p[i]),n=int(n[i]),q=[int(u[valid][keep][i]) for u in factors[:k[i]]],J1=float(f[i]*h[i]))
    return out

def windows():
    plan=json.loads((X50/'plan.json').read_text())
    reference=json.loads((X50/'rows.json').read_text())
    targets=plan['pilot']+plan['transfer']
    Nmax=max(targets)
    R=isqrt(Nmax)
    # Prime powers ascending in the little sieve. Descending factors in the large table.
    primes=[q for q in range(3,R+1,2) if all(q%d for d in range(3,isqrt(q)+1,2))]
    spf=np.zeros(Nmax//2+1,dtype=np.uint16)
    for q in reversed(primes):
        spf[(q*q)//2::q]=q
    ans=[]
    for old in reference:
        N=old['N']
        if N in targets:
            ans.append(dict(N=N,real=rows(N,spf,old['real'],False),roll=rows(N,spf,old['roll'],True)))
    assert len(ans)==len(targets)
    assert all(r['real']['negative_rows']>0 for r in ans if r['N'] in plan['transfer'])
    return ans

def simplex(k,n):
    # Tensor Gauss-Legendre rule on x<=t2<=...<=tk. Final coordinate from sum one.
    t,w=np.polynomial.legendre.leggauss(n)
    t=(t+1)/2;w=w/2
    def sample(l,r):
        return l+t*(r-l),w*(r-l)
    out=np.zeros(4)
    for x,w0 in zip(*sample(TAU,1/k)):
        pts=[]
        remain=np.asarray(1-x)
        weight=np.asarray(w0/x)
        low=np.asarray(x)
        for m in range(k-1,1,-1):
            a,b=sample(low[...,None],remain[...,None]/m)
            weight=weight[...,None]*b/a
            remain=remain[...,None]-a
            low=a
            pts.append(a.reshape(a.shape+(1,)*(m-2)))
        pts.append(remain)
        weight=weight/remain
        a=1-2*x
        f=np.ones_like(weight)
        g=np.ones_like(weight)
        for j,y in enumerate(pts):
            r=np.maximum(1-2*y/a,0)
            f-=r;g-=r**3
            for y1 in pts[:j]:
                s=np.maximum(1-2*(y+y1)/a,0)
                f+=s;g+=s**3
        h=4*x*(1-x)
        b=h if k==2 else 8*x*pts[0]-2*np.maximum(1-2*remain,0)**2 if k==3 else 0.
        out+=np.array([np.sum(weight*z) for z in [b,h,h*f,h*g]])
    return out

def models():
    out=[]
    for nodes in [[12,32,22,15,11],[24,80,40,25,16]]:
        mat=np.array([simplex(k,n)for k,n in enumerate(nodes,2)])
        parity=np.array([1,-1,1,-1,1])
        tilt=parity@mat
        ordinary=mat.sum(axis=0)
        out.append(dict(nodes=nodes,by_layer=mat.tolist(),ordinary=ordinary.tolist(),MF1=(ordinary+tilt).tolist(),
                        MF08=(ordinary+.8*tilt).tolist(),critical_t=((np.array([2.1,2.1,2.088,2.1])-ordinary)/tilt).tolist()))
    return out

def ceilings():
    # Rational outward rounding for the two deficit bounds.
    root=Q(1414213562373095,10**15)
    assert root*root<2<(root+Q(1,10**15))**2
    t=Q(146446609406726,10**15)
    assert 2*(1-2*t)**2>1
    parts=[]
    for k,rho in [(5,2-root),(6,Q(3,2))]:
        m=min(t**(k-2)*(1-(k-1)*t),Q(1,k**(k-1)))
        value=16*rho*(1-t)*(1-k*t)**(k-1)/(factorial(k)*factorial(k-1)*m)
        parts.append(-(-value*10**12//1))
    assert sum(parts)<11028000000
    return parts

def main():
    data=dict(scope='X50 §8. 校正原先保留的十窗，含原六个 transfer。形状积分为数值，四倍容量的加价为有理上舍，单位 10^(-12)。',
        by_layer_columns=['H2-right','minimum','J1','J3'],price_upper_trillionths=ceilings(),
        model=models(),windows=windows())
    def norm(v):
        if isinstance(v,(float,np.floating)):
            return round(float(v),10)
        if isinstance(v,list):
            return [norm(q) for q in v]
        if isinstance(v,dict):
            return {k:norm(q) for k,q in v.items()}
        return v
    d=norm(data)
    path=Path(__file__).with_suffix('.json')
    if '--emit' in sys.argv:
        path.write_text(json.dumps(d,ensure_ascii=False,indent=2,sort_keys=True)+'\n')
    if '--check' in sys.argv:
        def verify(x,y):
            if isinstance(x,list):
                assert len(x)==len(y)
                for a,b in zip(x,y):
                    verify(a,b)
            elif isinstance(x,dict):
                assert set(x)==set(y)
                for k in x:verify(x[k],y[k])
            elif isinstance(x,float):
                assert abs(x-y)<2e-8
            else:
                assert x==y
        verify(d,json.loads(path.read_text()))
    print('ceilings',d['price_upper_trillionths'])
    for line in d['model']:
        print('ordinary',line['ordinary'],'MF1',line['MF1'],'critical t',line['critical_t'])
    for row in d['windows']:
        a=row['real']
        print(row['N'],[a[z]for z in ['L2','R2','minimum','J1','J3','negative_mass','negative_rows']])

if __name__=='__main__':main()

