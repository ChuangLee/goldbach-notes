"""A common extremizer on the full 4..5 interval. Integer/rational endpoints."""
from fractions import Fraction as Q
import json
from bounds import Audit, K, above, below


def nested(a):
    # m is the analytic lower-sieve expression of bounds.py. At 4..5,
    # m'=128/(57u-160).  dA2=du/(u-1).
    def velocity(u):
        b,c=(p for p in a.shape(u-1)[:2])
        rate=128*(u-1)/(57*u-160)
        v=rate-K*b[1],rate-K*b[0]
        return v,(v[0]-K*c[1],v[1]-K*c[0])
    def data(u):
        m=a.mass(u)
        b,c=a.shape(u)[1:]
        x=K*b[0],K*b[1]
        y=K*c[0],K*c[1]
        h=m[0]-x[1]-y[1],m[1]-x[0]-y[0]
        return m,x,y,h
    def enc(p):
        return [below(p[0]),above(p[1])]
    def objective(r, m, b, c):
        return r**4+((r*r-r**4)*b-(r**3+r**4)*c)/m

    Vmax=velocity(Q(4))[0][1]
    Vmin=velocity(Q(5))[0][0]
    assert 0<Vmin<Vmax<K
    m0,x0,y0,h0=data(Q(4))
    assert 0<h0[0] and h0[1]<K*a.shape(4)[0][0] and y0==(0,0)
    # Both velocities are strictly decreasing, so there is only one turn.
    step=Q(1,1000)
    grid=[4+i*step for i in range(1001)]
    left=max(u for u in grid if velocity(u)[1][0]>0)
    right=min(u for u in grid if velocity(u)[1][1]<0)
    assert 4<left<right<5 and right-left<=2*step
    mL,xL,yL,hL=data(left)
    mR,xR,yR,hR=data(right)
    # During the uncertain part of the turn use independent endpoints.
    peak=hL[0],min(mR[1]-xL[0]-yL[0],hL[1]+
                   velocity(left)[1][1]*(right-left)/(left-1))
    assert peak[0]<peak[1]
    critical=peak[0]/(peak[0]+xR[1]),peak[1]/(peak[1]+xL[0])
    assert Q(369,1000)<critical[0]<critical[1]<Q(37,100)
    arows=[data(u) for u in grid]
    # For the extremal counts C3=K A3, C2=max_{v<=u} h(v),
    # C4=m-C3-C2. Certify C2 < C3 uniformly, without any floating grid leap.
    gap=min(2*row[1][0]-nxt[0][1] for row,nxt in zip(arows,arows[1:]))
    ratio=max((nxt[0][1]-row[1][0])/row[1][0] for row,nxt in zip(arows,arows[1:]))
    assert gap>0 and ratio<Q(9,11)
    assert arows[-1][0][1]<4
    vals=[]
    for u in [Q(4),Q(2131,500),Q(22,5),left,right,Q(5)]:
        m,x,y,h=data(u)
        b=h if u<=left else peak
        c=y if u<=left else (m[0]-x[1]-b[1],m[1]-x[0]-b[0])
        assert c[0]>=0
        floors={}
        for r in [Q(1,3),Q(37,100),Q(2,5),Q(9,20),Q(1,2),Q(3,4),Q(1)]:
            def value(m,b,x,y):
                return min(objective(r,m,b,x),objective(r,b+x+y,b,x))
            # The second table has value (r^2 b-r^3 x+r^4 y)/(b+x+y).
            # It increases in b, decreases in x, and takes its extrema at
            # the endpoints in y. For the first table use both m endpoints.
            costs=(min(value(t,b[0],x[1],d) for t in m for d in y),
                   max(value(t,b[1],x[0],d) for t in m for d in y))
            floors[str(r)]=enc(costs)
        vals.append(dict(u=str(u),P=0,M=enc(m),C2=enc(b),C3=enc(x),C4=enc(c),
                         simultaneous_min_S_over_M=floors))
    gain=peak[0]-arows[-1][3][1]
    assert gain>0

    # Rectangular sufficient conditions. The (U,R) grid encloses each entire
    # small rectangle by monotonicity, no assumed rates of convergence in N.
    def uniform(start,end,lr,hr,delta):
        start,end,lr,hr,delta=map(Q,(start,end,lr,hr,delta))
        rgrid=[lr+i*Q(1,200) for i in range(1+int((hr-lr)*200))]
        assert rgrid[-1]==hr
        intervals=list(zip(rgrid,rgrid[1:])) or [(lr,hr)]
        floor,where,certificate=Q(1),None,Q(1)
        for u,row,nxt in zip(grid,arows,arows[1:]):
            if not start<=u<end: continue
            m,x,y=row[0][0],nxt[1][1],nxt[2][1]
            for r,s in intervals:
                d=r*r*(1-((1+s)*x+(1-r*r)*y)/m)
                if d<floor: floor,where=d,[str(u),str(r)]
                certificate=min(certificate,(d-delta)*m/(s+s*s))
        assert certificate>0
        return dict(u=list(map(str,(start,end))),r=list(map(str,(lr,hr))),
                    threshold=str(delta),sparse_floor_lower=below(floor),box_origin=where,
                    G_lower=below(certificate))
    boxes=[uniform(4,5,'1/2','1/2','1/100'),
           uniform('41/10','23/5','1/2','1/2','3/100'),
           uniform('21/5','22/5','1/2','1/2','39/1000'),
           uniform(4,5,'2/5','1/2','1/100'),
           uniform('21/5','22/5','1/2','3/4','1/100')]
    return dict(relaxation='M>=m, P>=0 constant, 0<=dCk<=K*dAk on factor shapes',
                switch_u=[str(left),str(right)],over_A2_velocity_limits=enc((Vmin,Vmax)),
                switch_rates=[enc(velocity(u)[1]) for u in (left,right)],
                C2_peak=enc(peak),C2_lift_at_5_lower=below(gain),
                uniform_2C3_minus_M_lower=below(gap),uniform_C2_over_C3_upper=above(ratio),
                objective='(S_r+(r+r^2)G)/M, equal to S_r/M for G=0',
                sharp_for_r=['37/100','1'],exact_transition=enc(critical),common_witness=vals,
                mesh={'u':'1/1000','r':'1/200'},adaptive=boxes)


if __name__=='__main__':
    print(json.dumps(nested(Audit()),indent=2))
