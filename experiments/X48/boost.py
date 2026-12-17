"""Directed third-mark subsidy for a rough prime-or-semiprime alternative.
Only the discrete integer table is used for the lower bound, including the logs.
"""
from fractions import Fraction as Q
from bounds import Audit, K, x22, above, below, cdiv
import json

M=2496  # common multiple of 2,39,64 in the level function v


def cap(z,H):
    # M H v(z/H) at the two ends z/H and (z+2)/H of the sum interval.
    return min((H+z)*(M//2),(32*H-34*(z+2))*(M//39),
               (57*H-96*(z+2))*(M//64))


def boxes(a,H,mark='23',low=9,high=19):
    assert H%100==0 and mark in ('23','13','best')
    g,h=a.g,a.h
    # F_se(s) = exp(-gamma) F(s) decreases and is convex on [1,infty).
    U,V=g.low[1],g.high[1]
    flo=[v*h//max(1,i) for i,v in enumerate(U)]
    fhi=[cdiv(v*h,max(1,i)) for i,v in enumerate(V)]
    lower=0
    captable=[cap(z,H) for z in range(H)]
    inspected=0;used=0
    gain=[0]*100
    route=[0,0]
    for i in range(low*H//100,high*H//100):
        # On the full box: t+3s<T, t+2s<T, t+s+2r<T.
        Tmax=M//2*(H+i+1)
        for j in range(H//25,min(i,(H-i-2)//6)):
            assert i+1+6*(j+1)<H
            for k in range(H//25,j):
                inspected+=1
                w=0
                if mark!='13':
                    v=captable[j+k]
                    if v>M*(j+k+2+2*(i+1)):w=v
                which=0
                if mark!='23':
                    v=captable[i+k]
                    if v>w and v>M*(i+k+2+2*(j+1)):w=v;which=1
                if w<=Tmax:continue
                # g0=(T-t-s-r)/r has its maximum at the lower corner.
                # delta=(W-T)/r >= (w-Tmax)/(M*(k+1)).
                num=h*(H-i-2*j-2*k)
                left=cdiv(num,2*k)
                right=num//(2*k)+h*(w-Tmax)//(M*(k+1))
                assert h<left<len(flo) and h<=right<len(fhi)
                d=flo[left]-fhi[right]
                if d<=0:continue
                # Multiply by box volume H^-3 and the minimum 1/(t*s*r^2).
                b=d*H//((i+1)*(j+1)*(k+1)**2)
                if b>0:
                    used+=1
                    gain[100*i//H]+=b
                    lower+=b
                    route[which]+=1
    assert lower==sum(gain)
    return dict(H=H,mark=mark,t_range=[low,high],inspected=inspected,used=used,
                slots_23_13=route,per_hundredth=gain[low:high],
                units=lower,scale=g.unit,gain_lower=below(Q(lower,g.unit)))


def consequence(a,beta,lift=0):
    # At exponent 1/4 there are no layers above C3.
    l,h=a.mass(4)
    k,x=a.shape(4)[1]
    if beta=='eq':
        # log((1-beta)/beta)=1 exactly, beta=1/(1+e).
        ordinary=(Q(1),Q(1))
        loss=tuple(t-1 for t in x22.log_interval(3))
    else:
        beta=Q(beta)
        assert Q(1,4)<=beta<Q(1,2)
        ordinary=x22.log_interval((1-beta)/beta)
        loss=x22.log_interval(3*beta/(1-beta))
    debit=K*(x+loss[1])
    total=l+lift-debit
    return dict(beta=str(beta),ordinary_E2=[below(ordinary[0]),above(ordinary[1])],
                cutoff4_lower=below(l+lift),missed_E2=above(loss[1]),
                debit_upper=above(debit),G_or_E2_lower=below(total))


def proof():
    a=Audit()
    sweeps=[boxes(a,H,group) for H,group in [
        (1000,'13'),(1000,'23'),(2000,'23'),(3000,'23'),(3000,'best')]]
    rows=[]
    for b in ('eq','.269','.270','.271','.27125','.2715','.272'):
        rows.append([consequence(a,b)]+[consequence(a,b,Q(z['units'],z['scale'])) for z in sweeps])
    return dict(slots=['one_mark']+[str(x['H'])+'-'+x['mark'] for x in sweeps],
                sweeps=sweeps,rows=rows)


if __name__=='__main__':
    print(json.dumps(proof(),indent=2))
