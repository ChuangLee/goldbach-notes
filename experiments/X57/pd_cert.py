#!/usr/bin/env python3
"""PD 大点分拆。所有盒上界用整数向上取整。见 PD.md。"""
import json
from fractions import Fraction as F


def bound(H=10000,cut=4,pair_cap=999,mix=(30,40,52,65,79,97,119,147,185,186)):
    assert H%1000==0 and 1<=cut<=8
    assert sum(mix)==1000 and all(v>=0 for v in mix)
    B=10**9
    W=1000
    delta=cut*(H//1000)
    T=34*H//100
    U=[(25+a)*H//100 for a in range(len(mix))]
    assert U[-1]<=T
    best={}
    def keep(which,top,bottom,where):
        assert bottom>0 and top>=0
        if which not in best or top*best[which][1]>bottom*best[which][0]:
            best[which]=top,bottom,where
    boxes=0
    for X in range(H-delta,H):
        Y=X+1
        L=2*X-3*H//2-3*delta
        assert L>0
        J=Y-H//2-delta
        assert J>T
        keep('three_short',2*Y*Y,9*L*L,[X])
        # 横坐标为 t 盒的右端 j/H。gamma 的盒上界，先约掉公因子 H。
        num=[0]*(J+2)
        den=[0]*(J+2)
        total=[0]*(J+2)
        for j in range(T+1,J+1):
            d=Y-j+1
            num[j]=max(0,3000*(j+Y-H-2*delta)*j*d-pair_cap*L*L*(j+d))
            den[j]=1000*L*L*j*d
        agg=[0]*(T+1)
        for u,w in zip(U,mix):
            if w==0:continue
            S=[0]*(J+2)
            P=[0]*(J+2)
            for j in range(J,T,-1):
                aa=(2*(j-1)+X-3*H//2)**2-3*max(j+Y-H-u,0)**2
                assert aa>0
                # gamma <= H*num/den。面积至少 aa/(2H²)。G 向上取整。
                base=den[j]*aa
                G=w*((2*B*H**3*num[j]+base-1)//base)
                S[j]=S[j+1]+G
                P[j]=P[j+1]+G*j
                total[j]+=G
                boxes+=1
            for k in range(delta+1,u+1):
                # z∈((k-1)/H,k/H]。剩余另一片长度区间上界 (j+c)_+/H。
                c=min(Y-H-k+1,2*u-X+k)
                j0=max(T+1,H//2-k,-c)
                if j0<=J:
                    agg[k]+=P[j0]+c*S[j0]
        for k in range(delta+1,T+1):
            # z(x−z)/x 在此域对 z,x 都递增
            top=3*k*(Y-k)*(max(0,k+Y-H-2*delta)*H**3*B*W+agg[k]*L**2)
            bottom=Y*H**3*B*W*L**2
            keep('two_below_T',top,bottom,[X,k])
        for j in range(T+1,J+1):
            d=Y-j+1
            keep('four',2*j*d**3*total[j],9*H**3*X*B*W,[X,j])
        keep('three_with_long',3*sum(total),16*B*W*H,[X])
    result={}
    for name,(top,bottom,at) in sorted(best.items()):
        exact=F(top,bottom)
        result[name]=dict(upper=str(exact),ceiling_1e8=-((-top*10**8)//bottom),at=at)
    return dict(H=H,pair_cap_milli=pair_cap,delta_milli=cut,T_percent=34,U_percent=list(range(25,25+len(mix))),
                mix_milli=list(mix),rounding_scale=B,density_boxes=boxes,
                strict=all(a<b for a,b,_ in best.values()),results=result)


if __name__=='__main__':
    out=bound()
    assert out['strict']
    print(json.dumps(dict(status='证过',measure='PD(1), cap for |h| on open cells',certificate=out),
                    indent=2,ensure_ascii=False))
