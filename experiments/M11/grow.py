"""Job 52. Reuse each column partition across all levels, optionally pin Omega=3."""
import sys,json,time
import numpy as np
from scipy import sparse as sp
from grid import Grid,data
from interior import group,price

THS=((.26,.28,.30,.32,.33,.34,.36,.38),(.14,.16,.18,.20,.22,.24))


def run(e,pin,levels):
    n=2**e
    g=Grid(n)
    I=g.base
    if pin:
        I=sp.vstack([I,g.family('CNT3')],format='csr')
    om=g.c['Om'][g.comp]
    a,b,r=data(g,sp.vstack([I,g.twist(max(levels))],format='csr'))
    a,count,inv=group(a)
    for th in levels:
        start=time.monotonic()
        k=I.shape[0]+(int(n**th)+1)//2
        try:
            val,w,it=price(a[:k],b[:k],r[:k],count)
            rec=dict(N=n,tau=1.,th2=th,rows=k,cols=len(inv),P=int(g.c['isp'].sum()),
                     Bstar=round(val,4) if val is not None else None)
            if pin:
                rec['fam']='CNT3'
            if w is not None:
                v=np.bincount(om,weights=(w/count)[inv]-1,minlength=7)
                rec['mass_by_Omega']={j:round(float(v[j]),1) for j in range(2,7)}
            print(json.dumps(rec),flush=True)
            print(e,pin,th,val,it,time.monotonic()-start,file=sys.stderr,flush=True)
        except (RuntimeError, np.linalg.LinAlgError) as ex:
            print('retry',e,pin,th,ex,file=sys.stderr,flush=True)


if __name__=='__main__':
    pin=int(sys.argv[2])
    for e in map(int,sys.argv[1].split(',')):
        run(e,pin,list(map(float,sys.argv[3:])) or THS[pin])
