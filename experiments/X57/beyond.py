"""Rational certificate for a two-prime divisor test above square root."""
from fractions import Fraction as Q
import json,sys
from pathlib import Path
from math import isqrt
from verify import verify
def cert(n=1600,*,a=Q(19,25)):
    p=1-a; u=Q(9,125); K=Q(57,32); b=Q(1,2)
    lam=Q(7,50); phi=(100,15,100,0,0,10)
    r=verify(a,A=phi,B=(0,))
    # Convert verify's rational upper bound on sqrt(s0 * D) to D with the identical upper multiplier on s.
    S=1-sum(b**i/i for i in range(1,51))
    D0=Q(r['root_upper'])**2/S
    T=10**15
    def floor(x):return Q(x.numerator*T//x.denominator,T)
    def ceil(x):return -floor(-x)
    def log_bounds(z):
        assert 1<=z<=2
        y=(z-1)/(z+1)
        # each term rounded down by <1/T, tail <1/T
        v=sum(floor(2*y**(2*k+1)/(2*k+1)) for k in range(17))
        return v,v+Q(18,T)
    def moment(t):
        return p*sum(Q(c,100*(k+1))*(1-(1-t/p)**(k+1)) for k,c in enumerate(phi))
    mu_up=J_lo=U_up=V_up=Q(0)
    dr=(p-u)/n
    for i in range(n):
        x=u+i*dr;y=x+dr
        # W(r)=log min((1-r)/(1-2r),(K-5r)/(1-2r)) increasing, decreasing
        lo=log_bounds(min((1-x)/(1-2*x),(K-5*y)/(1-2*y)))[0]
        hi=log_bounds(min((1-y)/(1-2*y),(K-5*x)/(1-2*x)))[1]
        mu_up+=ceil(hi*dr/x)
        J_lo+=floor(lo*moment(x)*dr/y)
        U_up+=ceil(hi*(1+hi)*dr/x)
    ds=(p-u/2)/n
    for i in range(n):
        x=b-p+i*ds;y=x+ds
        # min(p,1-2s,(K-2s)/5) / max(u,b-s) <=2
        top=min(p,1-2*x,(K-2*x)/5)
        bottom=max(u,b-y)
        hi=log_bounds(min(Q(2),top/bottom))[1]
        V_up+=ceil(hi**2*ds/x)
    B=Q(r['before_root_lower'])+(4*p-1)*lam*mu_up
    D=D0-2*lam*J_lo+lam**2*(U_up+V_up)
    rad=D*S
    root=Q(isqrt(rad.numerator*T**2//rad.denominator)+1,T)
    assert root**2>rad>0 and Q(1,3)**35*Q(2,35)/(1-Q(1,9))<Q(1,T)
    gap=floor(B-root); ans=floor(gap/(4*Q(sum(phi),100)))
    return dict(alpha=str(a),rmin=str(u),weight=str(lam),phi=phi,bins=n,
                no_pair=float(r['gap']),mass_upper=float(mu_up),negative_cross_lower=float(J_lo),
                square_upper=float(U_up+V_up),D0_upper=float(D0),D_upper=float(D),
                before_root_lower=str(floor(B)),root_upper=str(root),gap_lower=str(gap),
                probability_lower=str(ans),gap=float(gap),probability=float(ans))
if __name__=='__main__':
    out=cert()
    assert Q(out['gap_lower'])>Q(1,1000)
    assert Q(out['probability_lower'])>Q(1,10000)
    text=json.dumps(out,indent=2)+'\n'
    path=Path(__file__).with_name('beyond.json')
    if '--verify' in sys.argv:assert text==path.read_text()
    else:path.write_text(text)
    print(text)
