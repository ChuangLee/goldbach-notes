"""[B] X51. Independent Gaussian weighted Chebyshev soft-edge probe.

Requires NumPy. All outputs are floating-point diagnostics. The exact finite
Poisson certificates are in limit-review.py. Reproduction:
python3 -B experiments/X51/reviews/limit-review-gauss.py --check

Let P(x)=product(x-r_j) be monic. On each interval between successive roots
the log of exp(-x^2/2)|P(x)| is strictly concave. Its critical point x_i
satisfies sum_j 1/(x_i-r_j)=x_i. Write its value as ell_i. To equalize
the ell_i, Newton uses -1/(x_i-r_j), since the x_i derivatives vanish.
If Q=xP-P', then Q'(x_i)/P(x_i)=1+sum_j 1/(x_i-r_j)^2=:c_i.
Interpolating the numerator of sum_j delta r_j/(x-r_j)+constant on x_i
and evaluating at the r_j gives delta r_j=sum_i (ell_i-mean ell)/
((x_i-r_j)c_i). Symmetry permits use of positive x_i and a half-weight
at zero. The initial semicircle quantiles and the fitted n^{-2/3}
correction are numerical choices, independent of the proof.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import math

def roots(n):
    # Semicircle quantiles.
    l=np.zeros(n)
    r=np.full(n,np.pi)
    q=np.pi*(np.arange(n)+.5)/n
    for j in range(56):
        w=(l+r)*.5
        v=w-.5*np.sin(2*w)
        l=np.where(v<=q,w,l);r=np.where(v>=q,w,r)
    z= -np.cos(w)*math.sqrt(2*n)
    return (z-z[::-1])*.5

def critical(r,lo,hi,guess=None):
    # Return positive-half critical points. n is even.
    x=(lo+hi)*.5 if guess is None else guess.copy()
    # Monotone critical equation. Use safeguarded Newton.
    for it in range(50):
        y = 1/(x[:,None]-r[None,:])
        residual=y.sum(axis=1)-x
        cur=1+np.square(y).sum(axis=1)
        d=residual/cur
        if np.max(abs(d))<3.e-14:
            break
        new=x+d
        lo=np.where(residual>0,x,lo)
        hi=np.where(residual<0,x,hi)
        out=(new<=lo)|(new>=hi)
        x=np.where(np.abs(d)<1.e-14,x,np.where(out,(lo+hi)*.5,new))
    assert np.max(abs(d))<1.e-10
    z=-np.log(abs(y)).sum(axis=1)-x*x*.5
    return x,y,cur,z

def remez(n):
    assert n%2==0
    r=roots(n)
    x=None
    for i in range(10):
        lo=r[n//2-1:]
        hi=np.r_[r[n//2:],math.sqrt(2*n)]
        if x is None:x=(lo+hi)*.5
        cur=np.empty_like(x)
        z=np.empty_like(x)
        block=max(8,2**18//n)
        for j in range(0,len(lo),block):
            sl=slice(j,j+block)
            x[sl],_,cur[sl],z[sl]=critical(r,lo[sl],hi[sl],x[sl])
        assert x[0]==0
        delta=z-z.mean()
        if np.max(np.abs(delta)) < max(5.e-12,1.e-14*n):break
        a=(delta/cur)
        a[0]*=.5
        step=np.zeros_like(r)
        for j in range(0,len(x),block):
            sl=slice(j,j+block)
            step+=np.sum(a[sl,None]/(x[sl,None]-r[None,:]),axis=0)
        step=step-step[::-1]
        r+=step
        assert np.all(np.diff(r)>0)
        if not np.all((x[1:]>r[n//2:])&(x[:-1]<r[n//2:])):x=None
    assert np.max(np.abs(delta)) < 1.e-9
    a=math.sqrt(2*n)
    b=(2*a)**(1/3)
    def value(t):
        d=a+t/b-r
        return np.prod(np.sign(d))*np.exp(np.log(abs(d)).sum()-.5*(a+t/b)**2-z.mean())
    return dict(n=n,beta=(x[-1]-a)*b,zero=(r[-1]-a)*b,
                second=(x[-2]-a)*b,h0=value(0),h1=value(1),h2=value(2),
                max_log_residual=np.max(np.abs(delta)),steps=i+1)


def run():
    rows=[remez(2**i) for i in range(5,15)]
    fits=[]
    for m in (2,3,4,5):
        x=np.array([r['n']**(-2/3) for r in rows[-m:]])
        # Rescale the explanatory variable to avoid conditioning loss.
        mat=np.vander(x/x[0],increasing=True)
        fit=dict(points=m)
        for key in ('beta','zero','second','h0','h1','h2'):
            z=np.array([r[key] for r in rows[-m:]])
            fit[key]=np.linalg.solve(mat,z)[0]
        fits.append(fit)
    return dict(work='X51',grade='数值',
        scope='整条实轴的 exp(−x²/2) 加权 Chebyshev，度数为 n。坐标 z=(x−√(2n))√2 n^{1/6}。beta、zero、second 为最右交错点、零点、次右交错点的 z。h0、h1、h2 为 z=0、1、2 的归一化函数值。拟合用末尾 2 至 5 个 n，在 n^{−2/3} 下用插值多项式估计极限。拟合不提供严格误差界。',
        rows=rows,fit= fits)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    parser=argparse.ArgumentParser()
    parser.add_argument('--check',action='store_true')
    args=parser.parse_args()
    data=run()
    if args.check:
        saved=json.loads(Path(__file__).with_suffix('.json').read_text())
        for section in ('rows','fit'):
            assert len(saved[section])==len(data[section])
            for old,new in zip(saved[section],data[section]):
                for key,v in new.items():
                    if key=='steps':continue
                    if key=='max_log_residual':
                        assert old[key]<1.e-9 and v<1.e-9
                    else:
                        assert abs(v-old[key])<1.e-7
        print('OK Gaussian weighted Chebyshev',len(data['rows']))
    else:
        print(json.dumps(data,indent=2,ensure_ascii=False))

