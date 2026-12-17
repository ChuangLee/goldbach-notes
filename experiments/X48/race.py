"""Signed comparison after throwing out triples and higher, and a thin band."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import islice
import sys
import json
from subprocess import run
from bounds import Audit, K, x22, below, above
from cover import Screens
from real import rows, root, dec

SPECS = [('thin',4,'29/61',12,'1','999/1000'),
         ('wide',4,'39/82',12,'1','999/1000'),
         ('two',5,'1/2',8,'5/4','9/10')]


def bound(table,u,cut,j,t,eta,marked=True):
    g=table.a
    cut=Q(cut)
    theta,eta=Q(t),Q(eta)
    lo,hi=x22.log_interval((u-1)*cut/(1-cut))
    miss=x22.log_interval((1-cut)/cut)[1]
    _,B,C=g.shape(u)
    m=g.mass(u)[0]-K*(B[1]+C[1]+miss)
    if marked:
        (a,_),(_,b),_=table.screen(j)
    else:
        a,b=g.g.sieve(j)
    # m <= G+PB. h_j=G+RP, E=PB+RB. Therefore
    # (1+t)G >= m+t*a-b*d+(RB-t*RP). d = ordinary mass of B.
    def need(t):return (m+t*a-b*hi)/(1+t)
    relative=eta*lo
    price=(b*hi-m)/a
    assert 0<m<1 and lo>theta and need(theta)>0 and need(relative)>0
    # For W2 at t=1, PB=2*d, RB=(rj-1+rho)*d, RP=rj+1-rho.
    # Bound rho(j-1) by 1/(j-1)!.
    from math import factorial
    r=g.g.mass(j)[1]-1
    v=1-Q(1,factorial(j-1))
    return dict(u=u,cut=str(cut),j=j,uses_mark_for_j=marked and j!=12,
                mass=[below(lo),above(hi)],discarded=above(K*(B[1]+C[1]+miss)),
                P_or_B_lower=below(m),a_j=below(a),b_j=above(b),
                fixed=str(theta),relative=str(eta),sparse_ratio_upper=above(price),
                sparse_relative_upper=above(price/lo),W2_relative_upper=above((r-v)/(r+v)),
                gap_fixed=below(m+theta*a-b*hi),G_fixed=below(need(theta)),
                G_relative=below(need(relative)))


def analytic():
    tab=Screens(Audit())
    res={tag:bound(tab,*args) for tag,*args in SPECS}
    for item in [(4,'29/61',11,'1','1'),(4,'29/61',10,'1','1'),
                 (4,'1/2',10,'21/20','19/20'),(5,'1/2',9,'5/4','91/100'),
                 (5,'1/2',6,'11/8','99/100')]:
        res[str(item)]=bound(tab,*item,marked=item[2] in (10,6) and
                             (item[1]=='29/61' or item[2]==6))
    return res


def cases():
    return dict(small=list(range(64,8193,2)),
                repeat=[2**22+2*(247*i+29) for i in range(10)]+
                       [a[0] for a in rows().values()]+rows()['multiple'][1:],
                large=[2**k+2*(k+3) for k in range(27,33)],
                new=[2**23+2*(313*i+113) for i in range(10)]+
                    [2**k//30030*30030 for k in (22,25)])


def run_cases(path,ns):
    ts=list(map(Q,['1/12','1/8','1/5','1/4','29/61','39/82']))
    inp=''.join(' '.join(map(str,[n,*[root(n,t) for t in ts]]))+'\n' for n in ns)
    ans=run([path],input=inp,text=True,capture_output=True,check=True)
    return ans.stdout.splitlines()


def tests(cell,p,b,theta,eta):
    pp,pb,rp,rb=cell
    assert pp+rp<=p and pb+rb<=b
    if not (p and b and rp):return {}
    return dict(ratio=dec(Q(rb,rp)),relative=dec(Q(rb*p,rp*b)),
                fixed=bool(rb>=theta*rp),corrected=bool(rb*p>=eta*rp*b))


def analyse(line):
    it=iter(map(int,line.split()))
    n=next(it)
    res={}
    detail=[]
    for tag,_,_,_,theta,eta in SPECS:
        p,b=next(it),next(it)
        cells=[list(islice(it,8)) for _ in range(210)]
        assert len(cells[-1])==8
        move=sum(min(c[0],c[3]) for c in cells)
        raw=list(map(sum,zip(*cells)))
        real=raw[:4]
        rotate=raw[4:]
        fake=[v+k*move for v,k in zip(real,(-1,1,1,-1))]
        assert min(fake)>=0
        def kept(t):
            pp,pb,rp,rb=t
            return pp+pb,pp+rp,pb+rb
        assert kept(real)==kept(fake)
        z=dict(ordinary=[p,b],pairs=real,rotated=rotate,moved=move,remaining=fake[0])
        for key,v in zip(['real','rot210','swap'],[real,rotate,fake]):
            z[key]=tests(v,p,b,Q(theta),Q(eta))
        res[tag]=z
        detail.append([[i,*c] for i,c in enumerate(cells) if any(c)])
    assert next(it,None) is None
    return dict(N=n,by_band=res),detail


def report(rows):
    out={}
    for tag,*_ in SPECS:
        z=[(r['N'],r['by_band'][tag]) for r in rows]
        d=dict(cleared=sum(not item['remaining'] for n,item in z))
        for mode in ('real','rot210','swap'):
            vs=[(n,t[mode]) for n,t in z if t[mode]]
            f={'eligible':len(vs)}
            for field,name in [('ratio','fixed'),('relative','corrected')]:
                misses=[n for n,t in vs if not t[name]]
                f[field]=dict(passes=len(vs)-len(misses),first=misses[:2],
                    min=min((t[field],n) for n,t in vs),max=max((t[field],n) for n,t in vs))
            d[mode]=f
        out[tag]=d
    return out


def main(bin_path,out):
    out=Path(out)
    result=dict(constants=analytic(),batches={},rows=[])
    for label,ns in cases().items():
        batch=[]
        for i in range(0,len(ns),100):
            for line in run_cases(bin_path,ns[i:i+100]):
                item,detail=analyse(line)
                batch.append(item)
                if item['N']==2**32+70:
                    result['largest_residues']=detail
        assert [t['N'] for t in batch]==ns
        result['batches'][label]=summary=report(batch)
        if label=='small':
            first={n for v in summary.values() for mode in ('real','rot210','swap')
                   for col in ('ratio','relative') for n in v[mode][col]['first']}
            batch=[row for row in batch if row['N'] in first]
        result['rows'].extend(batch)
    (out/'race.json').write_text(json.dumps(result,ensure_ascii=False,separators=(',',':'))+'\n')


if __name__=='__main__':
    main(*sys.argv[1:])
