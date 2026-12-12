"""Exhaustive real check for the signed rough certificates. 98,305 evens,
odd-index NTT length 262144 (<24 MiB scratch), cached int32 divisor counts
<101 MiB at 2^18. Serial, under tools/run-limited.sh.
"""
from collections import defaultdict
from fractions import Fraction
import math
import numpy as np
from pred import LO, HI, lib, pruned, density_unit


MOD = 998244353


class Convolution:
    """Linear convolution modulo MOD. All convolution coefficients have
    absolute value <= pi(HI) < MOD/2, so the signed lift is unique."""
    def __init__(self,left):
        self.n=1 << (2*len(left)-2).bit_length()
        n=self.n
        indices=np.arange(n,dtype=np.int32)
        self.reverse=np.zeros(n,dtype=np.int32)
        for _ in range(n.bit_length()-1):
            self.reverse=(self.reverse << 1) | (indices & 1)
            indices >>= 1
        root=pow(3,(MOD-1)//n,MOD)
        self.roots=[]
        for step in (root,pow(root,-1,MOD)):
            powers=np.ones(n//2,dtype=np.int64)
            half=1
            while half<n//2:
                powers[half:2*half]=powers[:half]*step % MOD
                step=step*step % MOD
                half*=2
            self.roots.append(powers)
        self.inverse_length=pow(n,-1,MOD)
        self.left=self.transform(left,False)

    def transform(self,v,inverse):
        arr=np.zeros(self.n,dtype=np.int64)
        arr[:len(v)]=v
        arr=arr[self.reverse] % MOD
        width=2
        while width<=self.n:
            half=width//2
            chunk=arr.reshape(-1,width)
            even=chunk[:,:half].copy()
            odd=chunk[:,half:]*self.roots[inverse][::self.n//width] % MOD
            chunk[:,:half]=(even+odd) % MOD
            chunk[:,half:]=(even-odd) % MOD
            width*=2
        return arr*self.inverse_length % MOD if inverse else arr

    def counts(self,right,indices):
        product=self.left*self.transform(right,False) % MOD
        vals=self.transform(product,True)[indices]
        return np.where(vals>MOD//2,vals-MOD,vals)


def all_even(groups=None):
    s=lib.sieve(HI); ns=np.arange(LO,HI+1,2); ix=ns//2-1
    p=s['isp'][1:HI:2]; k=s['Om'][1:HI:2]; mf=s['mf'][1:HI:2]
    h=len(p); conv=Convolution(p); pi=s['primes'].searchsorted(ns,'right')
    sigma=np.ones(h+1)*1.320323631693739
    for q in s['primes'][1:np.searchsorted(s['primes'],h,'right')]: sigma[q::q]*=(q-1)/(q-2)
    H=sigma[ns//2]*ns/np.log(ns)**2; columns={}; local=np.gcd(ns,30030)
    def col(d):
        if d not in columns:
            j=1 if d==1 else (d-1)//2
            pad=np.pad(p.astype(np.int32),(0,(-h)%d)).reshape(-1,d)
            count=np.cumsum(pad,dtype=np.int32,axis=0).ravel(); columns[d]=count[ix-j]
        return columns[d]
    out={}
    configs=[(u,a) for u in (3,4,5) for a in (4,5)] if groups is None else [(g['levels'][2],g['levels'][0]) for g in groups.values()]
    for u,a in configs:
        zs=np.searchsorted(np.array([j**u for j in range(1,100)],dtype=np.int64),ns,'right')
        # R and the pruned divisor packet change only when z crosses a prime.
        zs=s['primes'][np.searchsorted(s['primes'],zs,'right')-1]
        # Work with exact integer transition points for both exponent cuts.
        D=np.array([math.isqrt(int(n)) for n in ns]) if a==5 else np.searchsorted(np.arange(1,200,dtype=np.int64)**5,ns.astype(np.int64)**2,'right')
        L=np.zeros(len(ns),int); C3=L.copy(); M=L.copy()
        for z in np.unique(zs):
            which=zs==z; isrough=(mf>z) & (k>0)
            for weights,target in ((isrough*(1-2*(k%2)),L),(isrough*(k==3),C3),(isrough,M)):
                target[which]=conv.counts(weights,ix[which])
        codes=(D*128+zs)*30031+local; order=np.argsort(codes); stops=np.where(np.diff(codes[order]))[0]+1
        packet_ids=defaultdict(list)
        for parts in np.split(order,stops):
            i=parts[0]; packet=pruned(int(zs[i]),int(D[i]),False,int(local[i])); packet_ids[packet].append(parts)
        B=np.zeros(len(ns),dtype=np.int32)
        for packet,items in packet_ids.items():
            use=np.concatenate(items)
            for d,mu in packet: B[use]+=mu*col(d)[use]
        gain=B-L-2*C3; cost=abs(L)+2*C3
        ratio=np.divide(gain,cost,out=np.where(gain>0,np.inf,0.),where=cost>0)
        j=int(np.argmin(ratio)); v=int(np.argmin(gain/pi)); exact=Fraction(int(gain[j]),int(cost[j]))
        assert np.all(gain*exact.denominator>=cost*exact.numerator)
        margin=Fraction(int(gain[v]),2*int(pi[v]))
        assert np.all(gain*margin.denominator>=2*pi*margin.numerator)
        for i in {0,len(ns)-1,j,v}:
            c=lib.ctx(int(ns[i]),'real'); rough=c['mf']>zs[i]
            direct=sum(mu*int(np.count_nonzero(c['m']%d==0)) for d,mu in pruned(int(zs[i]),int(D[i]),False,int(local[i])))
            assert (direct,int(c['lam'][rough].sum()),int(np.count_nonzero(rough & (c['Om']==3))))==(B[i],L[i],C3[i])
        absolute=gain/((1 if u==3 else 3)*M)
        row=dict(N=int(ns[j]),delta=str(exact),margin=float(margin),margin_exact=str(margin),N_margin=int(ns[v]),violations=int(sum(gain<=0)),
                 additive_per_rough_mass=float(absolute.min()),N_additive=int(ns[absolute.argmin()]),
                 bottleneck=[int(B[j]),int(L[j]),int(C3[j])])
        if groups is not None:
            g=next(g for g in groups.values() if g['levels'][::2]==[a,u]); r=H/density_unit(g['reference_N']); delta=float(Fraction(g['radius']))
            # The selected banks all use I=B/2, g_D=-L/2, g_3=-C3.
            assert g['program'][0]==[['BL',a],'1/2']
            drift=B/2-float(Fraction(g['reference_I']))*r-float(Fraction(g['quantum']))
            checks=[]
            for jj,op in enumerate(g['open']):
                g0=float(Fraction(op['gain0'])); raw=C3 if op['key'][0]=='C' else L
                val=float(Fraction(op['a']))*raw-(g0-delta*abs(g0))*r
                if jj==g['pivot']: val=val+drift
                iw=np.argmin(val/H); checks.append([len(ns),int(sum(val < -1e-10)),float(val[iw]/H[iw]),int(ns[iw])])
            row['open_checks']=checks
        out[f'{u}/{a}']=row
    return {'rows':len(ns),'modulus':MOD,'transform_length':conv.n,
            'coefficient_bound':int(sum(p.astype(np.int32))),'certificates':out}
