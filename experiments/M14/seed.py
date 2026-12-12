"""Assemble high-then-low / low-then-high alternatives inside dyadic bins."""
import sys
import json
from pathlib import Path
import numpy as np
from fold import Band,Fold,Tape


def phase(g,bit,cap):
    b=g.b
    H=2*int(np.sqrt(b.N))
    x=np.minimum(b.P,b.N-b.P)
    left=b.P<b.N//2
    a=np.zeros(b.n)
    # One transition per bin. Only low -> high needs a forbidden strip.
    for i in range(b.N//(2*H)):
        U=np.flatnonzero(x//H==i)
        l=U[left[U]&~g.loop[U]]
        r=U[~left[U]]
        c=np.array([left[U].sum(),(~left[U]).sum()])
        y=np.arange(i*H,(i+1)*H+1)[:,None]
        if (i+bit)%2==0:
            L=y<=x[l]
            R=y>x[r]
        else:
            L=y>x[l]+g.k-1
            R=y<=x[r]-g.k+1
        counts=np.stack([L.sum(1),R.sum(1)],axis=1)
        balance=(counts*cap-c)/np.sqrt(c)
        j=np.argmax(np.minimum(balance,2).min(1)+.035*balance.sum(1))
        for ii,m,mass in zip([l,r],[L,R],c):
            J=ii[m[j]]
            if len(J):
                a[J]=min(cap,mass/len(J))
    # Conflicts at cross-bin seams are settled by the first projection.
    return a


def trial(root,N,ks,steps,w,alpha,cap):
    b=Band(N)
    t=Tape(b,w)
    for k in ks:
        g=Fold(b,k)
        for bit in (0,1):
            a=phase(g,bit,cap)
            x,val,i=t.evolve(g,cap,2.,14,steps,alpha,init=a,quiet=True,
                             word=(50,[(alpha,1.95),(alpha,1.9),(alpha,1.995)]))
            tau=float(np.max(abs(b.M@x-b.cnt)/np.sqrt(b.cnt)))
            row=dict(N0=N,k=k,cap=cap,w=w,alpha=alpha,bit=bit,steps=steps,
                     tau=tau,score=val,iteration=i)
            print(json.dumps(row),flush=True)
            np.save(root/f'seam-{N}-{k}-{cap}-{bit}-{w}.npy',x)
            if tau<=2+1e-8:
                break


if __name__=='__main__':
    trial(Path(sys.argv[1]),int(sys.argv[2]),list(map(int,sys.argv[3].split(','))),
          int(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]),int(sys.argv[7]))
