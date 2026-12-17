"""One common cutoff. Real pairing, within-class rotation, common-label defeat."""
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import json
import subprocess
import sys
from cover import Audit,Screens,above,below
from real import dec,root
from race import cases

U=('6','13/2','8','9')


def certify(tab,u,theta,marked=True,eta=Q(47,50)):
    u,theta=Q(u),Q(theta)
    (a,_),(_,b),(r,R)=tab.screen(u)
    if not marked:a,b=tab.a.g.sieve(u)
    # W2: total=(r+1)^2-rho^2, composite pair=r^2-(1-rho)^2.
    rho=Q(1,factorial(int(u)-1))
    w2=(R*R-(1-rho)**2)/((r+1)**2-rho**2)
    ordinary=r*r/(1+r)**2
    price=(b*R-a)/(b*R+a)
    low=(a*r-b)/(a*r+b)
    gain=lambda t:(1+t)*a-(1-t)*b*R
    assert low<=w2<price<ordinary
    # Single prime screen: PR=H-G and RR=E-H+G.
    # The weaker RR >= PR+RP gives 3G >= 3H-E.
    return dict(u=str(u),theta=str(theta),marked=marked,
           a_lower=below(a),b_upper=above(b),r_lower=below(r),r_upper=above(R),
           T_over_W_lower=below(low),G0_upper=above(price),
           independent_lower=below(ordinary),W2_upper=above(w2),
           G_lower=below(gain(theta)),relative=str(eta),
           sparse_relative_upper=above(price/ordinary),G_relative_lower=below(gain(eta*ordinary)),
           T_over_E_lower=below(1-b/(a*r)),G_at_T_ge_2PR=below(a-b*R/3),
           interval_PP0_witness=[['0',str(a)],[str(a),str(b*R-a)]])


def analytic():
    tab=Screens(Audit())
    rows=[certify(tab,*z) for z in [(6,'1/2'),('13/2','1/2'),('27/4','1/2'),
              (7,'1/2'),('17/2','3/5',False),(9,'5/8',False),(10,'2/3',False)]]
    for i in [0,1,2,4,5,6]:
        assert Q(rows[i]['G_lower'])>0
    assert Q(rows[1]['G_relative_lower'])>0 and Q(rows[3]['G_lower'])<0
    rows.append(certify(tab,8,'4/7',False,Q(19,20)))
    assert Q(rows[-1]['G_lower'])>0 and Q(rows[-1]['G_relative_lower'])>0
    return rows


def batches():
    return dict(**cases(),transfer=[2**25+2*(317*i+97) for i in range(8)]+[
                  2**k//30030*30030 for k in (30,32)],
                after_review=[2**24+2*(521*i+137) for i in range(6)])


def read(path,ns):
    lines=[' '.join(map(str,[n,*[root(n,1/Q(u)) for u in U]])) for n in ns]
    ans=subprocess.run([str(path)],text=True,input='\n'.join(lines)+'\n',
                       check=True,capture_output=True)
    rows=[list(map(int,line.split())) for line in ans.stdout.splitlines()]
    assert [r[0] for r in rows]==ns
    return rows


def process(rows):
    result=[]
    for n,*data in rows:
        assert len(data)==52
        case={}
        for i,u in enumerate(U):
            p,b,*x=data[13*i:13*i+13]
            m,off,old=x[8:]
            g,k,l,t=x[:4]
            assert k==l and 0<=g-2*off<=1 and 0<=old<=m<=off and t>=2*m and t>=4*old
            fake=[g-2*m,k+2*m,l+2*m,t-2*m]
            assert fake[0]+fake[1]==g+k and sum(fake)==sum(x[:4])
            # W differs after rotation; re-read both off-diagonal cells.
            def rate(v):
                w=sum(v)
                if not w or not b:return {}
                val=Q(v[-1],w)
                z=val*((p+b)/Q(b))**2
                test=[v[-1]>=v[1]+v[2],2*v[-1]>=w,7*v[-1]>=4*w,8*v[-1]>=5*w][i]
                return dict(share=dec(val),relative=dec(z),fixed=test,
                            relative_ok=20*z>=19 if u=='8' else 50*z>=47)
            case[u]=dict(pop=[p,b],real=x[:4],rotated=x[4:8],off_diagonal=off,moved=m,
                   two_edge_budget=old,synthetic=fake,
                   tests=dict(real=rate(x[:4]),rot210=rate(x[4:8]),swap=rate(fake)))
        result.append(dict(N=n,obs=case))
    return result


def report(z):
    d={}
    for u in U:
        rows=[(e['N'],e['obs'][u]) for e in z]
        stats=dict(off_diagonal_cleared=sum(y['off_diagonal']==y['moved'] for n,y in rows))
        for key in ['real','rot210','swap']:
            q=[(n,y['tests'][key]) for n,y in rows if y['tests'][key]]
            a=dict(eligible=len(q))
            for target,col in [('fixed','share'),('relative_ok','relative')]:
                bad=[n for n,v in q if not v[target]]
                a[col]=dict(passes=len(q)-len(bad),first=bad[:2],
                    low=min((v[col],n) for n,v in q),high=max((v[col],n) for n,v in q))
            stats[key]=a
        d[u]=stats
    return d


def main(rows,out):
    data=process(rows)
    res=dict(analytical=analytic(),batches={},records=[],
      tests={'6':'T >= PR+RP','13/2':'2T >= W','8':'7T >= 4W','9':'8T >= 5W',
             'relative':'19/20 at 8, 47/50 elsewhere; diagnostic at 6 and 9'})
    res['large_combined']=report([r for r in data if r['N']>8192])
    for k,ns in batches().items():
        z,data=data[:len(ns)],data[len(ns):]
        assert [e['N'] for e in z]==ns
        res['batches'][k]=s=report(z)
        if k=='small':
            first={n for m in s.values() for t in ('real','rot210','swap')
                  for field in ('share','relative') for n in m[t][field]['first']}
            z=[r for r in z if r['N'] in first]
        res['records'].extend(z)
    assert not data
    (out/'majority.json').write_text(json.dumps(res,separators=(',',':'))+'\n')


if __name__=='__main__':
    main(read(sys.argv[1],[n for ns in batches().values() for n in ns]),Path(sys.argv[2]))
