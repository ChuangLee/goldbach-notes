"""Bounds for the fixed field and the individual least-factor prices."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from bounds import Audit,K,x22,above,below,cdiv
from color import neutral
from cover import Screens


def shell(a,k,beta,s,alpha,marked,improve):
    g=a.g
    k,beta,s,alpha=map(Q,(k,beta,s,alpha))
    assert 4<=k<=12 and Q(1,3)<beta<Q(1,2) and max(2,k/2-1)<s and alpha>1
    lower=g.low[0][g.idx(2*s)]//2 if improve else g.low[0][g.idx(s)]
    upper=g.high[1][g.idx(s)]
    p,q=alpha.numerator,alpha.denominator
    z=0
    # Write v=(1-t)/t. Enclose the numerator and the monotone denominator
    # together: the quotient is increasing in omega(v) and decreasing in v.
    for i in range(int((1/beta-1)*g.h),g.idx(k-1)):
        m=g.high[0][i+1]+g.high[1][i+1]
        z+=cdiv(2*p*upper*m,4*q*lower*i+(p-q)*(i-g.h)*m)
    fee=Q(z,g.unit)
    base,scale=(a.mass(k)[0],K) if marked else (g.sieve(k)[0],Q(4))
    ell=x22.log_interval((1-beta)/beta)[1]
    src=base-scale*ell
    return dict(k=str(k),beta=str(beta),s=str(s),alpha=str(alpha),marked=marked,
                ordinary_level='2s' if improve else 's',source_lower=below(src),
                fee_upper=above(fee),gap_lower=below(src-fee))


def average(a):
    p=257
    u=Q(22,5)
    t=Q(4,15)
    m=a.mass(u)[0]
    l,h=a.g.sieve(10)
    z,Z=a.g.mass(u)
    layers=a.shape(u)
    A,B,C=[r[1] for r in layers]
    b,d=[neutral([0,*[r[i] for r in layers]]) for i in (0,1)]
    tau=Q(p-1,p-2)
    D=K*(B/4+C/8)
    corr=h*(A*(Q(1,p-1)+Q(1,2*p))+B*(Q(9,4*p)+Q(3,p-1))+3*C/8)/(p-2)
    loss=4*tau*(A*(Q(1,2*(p-1))+Q(1,4*p))+9*B/(8*p)+3*C/8)
    base=b-(2*A+3*C)/(p-1)**2
    v=Q(39,40)*base/Z
    def gain(x):return 2*((Q(1,2)-x)*m-D+x*l*z-h*d-corr-loss)
    assert gain(t)>0 and gain(v)>0
    return dict(p=p,corr_upper=above(corr),loss_upper=above(loss),ordinary_lower=below(base),
                theta_lower=below(v),G_fixed_lower=below(gain(t)),G_relative_lower=below(gain(v)))


def shifted(p):
    # Nica's quartic identity plus the four places whose sign was replaced.
    chi=[0]+[1 if pow(i,(p-1)//2,p)==1 else -1 for i in range(1,p)]
    J=[sum(chi[x*(x-1)*(x-lam)%p] for x in range(p)) for lam in range(p)]
    def pair(a,b):
        if (a-b)%p==0:return p
        return -1+chi[(a-b)%p]+chi[(b-a)%p]
    def quartic(z):
        rem=[i for i in sorted(set(z)) if z.count(i)%2]
        if len(rem)==0:return p
        if len(rem)==2:return pair(*rem)
        a,b,c,d=rem
        A,B,C=a*b+c*d,a*c+b*d,a*d+b*c
        v=chi[(C-B)%p]*J[(C-A)*pow((C-B)%p,-1,p)%p]-1
        for i in rem:
            u=1
            for j in rem:
                if i!=j:u*=j-i
            v+=chi[u%p]
        return v
    n=0
    for k in (2,3,4):
        for arr in combinations_with_replacement(range(min(p,11)),k):
            # Translating and multiplying by a random nonsquare would change
            # the zero corrections. Check multiple scalings explicitly.
            for scale in (1,3,7):
                z=tuple((i*scale+17)%p for i in arr)
                pairs=sum(pair(*ij) for ij in combinations(z,2))
                times8=(4*(p-pairs) if k==2 else
                        2*(p+pairs) if k==3 else 3*p-pairs+3*quartic(z))
                direct=sum(sum(chi[(i+u)%p] or 1 for i in z)%3==0 for u in range(p))
                assert times8==8*direct,(p,z,times8,direct)
                n+=1
    return dict(p=p,J_range=[min(J),max(J)],checked=n)


def main():
    a=Audit()
    tests=[shell(a,k,'.499',s,t,m,b) for k,s,t,m,b in [
        ('13/2',6,'7/5',True,False),('13/2',6,'7/5',True,True),
        ('13/2','9/2','10/7',True,True),('35/4','9/2','7/5',False,True),
        ('36/5','9/2','10/7',True,True)]]
    orig=Screens(a).shell('13/2','.499',6,'7/5')
    assert Q(orig['gap_lower'])<0 and all(Q(x['gap_lower'])>0 for x in tests)
    return dict(pool=orig,least=tests,average=average(a),shift=[shifted(p) for p in (3,17,19,257)])


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
