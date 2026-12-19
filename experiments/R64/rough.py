# RUN: tools/run-limited.sh -m 3 python3 experiments/R64/rough.py
# Dispersion of pair counts G(N)=#{a: a and N-a both z-rough}, z=N^(1/s), as a function of s and of the window.
# Smooth mean removed by a running mean of G/F, F(N)=prod_{2<p<=z, p|N}(p-1)/(p-2). D = Var(G)/(2 mean G).
import numpy as np, json, os
JS=[int(x) for x in os.environ.get("JS","18,20,22,23").split(",")]
SS=[2.0,2.25,2.5,3.0,4.0,6.0,10.0]
out={}
for j in JS:
    K=1<<(j+1); Kx=K+1024; M=2*Kx; L=1<<int(np.ceil(np.log2(2*M)))   # even N=2k ; window k in [K/2,K)
    sv=np.ones(M+1,dtype=bool); sv[:2]=False
    lp=np.zeros(M+1,dtype=np.int32)         # least prime factor
    for i in range(2,M+1):
        if i*i>M: break
        if sv[i]:
            sv[i*i::i]=False
            blk=lp[i*i::i]; blk[blk==0]=i
    lp[lp==0]=np.arange(M+1)[lp==0]; lp[:2]=0
    primes=np.nonzero(sv)[0]
    Nmid=1.5*K
    for s in SS:
        z=Nmid**(1.0/s)
        x=(lp>z).astype(float); x[:2]=0
        f=np.fft.rfft(x,L); f*=f; G=np.rint(np.fft.irfft(f,L)[0:M:2]); del f   # k<Kx
        F=np.ones(Kx)
        for p in primes[1:]:
            if p>z: break
            F[p::p]*=(p-1.0)/(p-2.0)
        lo,hi=K//2,K
        g=(G[:Kx]/F)[lo-1024:hi+1024]
        sm=np.convolve(g,np.ones(2049)/2049,mode="valid"); e=g[1024:-1024]-sm; Fw=F[lo:hi]
        D=float(np.mean(e*e*Fw/(2*sm)))
        d=e*np.sqrt(Fw/(2*sm)); k=np.arange(lo,hi)
        row=dict(z=round(z,1),D=round(D,4),D_div3=round(float(np.mean(d[k%3==0]**2)),4),D_not3=round(float(np.mean(d[k%3!=0]**2)),4),
                 meanG=round(float(G[lo:hi].mean()),1),acf=[round(float((d[:-t]*d[t:]).mean()/d.var()),4) for t in (1,2,3,15)])
        out.setdefault(str(j+1),{})[str(s)]=row
        print(j+1,s,row,flush=True)
json.dump(out,open(os.path.join(os.path.dirname(__file__),"rough.json"),"w"),indent=1)
