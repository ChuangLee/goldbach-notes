# RUN: tools/run-limited.sh -m 3 python3 experiments/R64/disp.py
# Dispersion index of Goldbach counts: R(N)=#{(p,q) odd primes, p+q=N}, HL(N)=S(N)*sum_a 1/(log a log(N-a)).
# delta(N)=(R-HL)/sqrt(2 HL). Poisson pairs give var(delta)=1. Control: Cramer set on 210-rough numbers.
import numpy as np, json, os, math
J=int(os.environ.get("J","24")); M=1<<J; L=2*M
sv=np.ones(M+1,dtype=bool); sv[:2]=False
for i in range(2,int(M**.5)+1):
    if sv[i]: sv[i*i::i]=False
primes=np.nonzero(sv)[0]
def conv(x):
    f=np.fft.rfft(x,L); f*=f; r=np.fft.irfft(f,L); del f
    return r[0:M+1:2].copy()          # even N=2k, index k
x=np.zeros(M+1); x[primes[1:]]=1.0
R=np.rint(conv(x)); del x
ell=np.zeros(M+1); a=np.arange(2,M+1); ell[2:]=1.0/np.log(a)
I=conv(ell)
K=M//2+1
S=np.full(K,1.3203236316937391)       # 2*C2
for p in primes[1:]:
    if p>=K: break
    S[p::p]*=(p-1.0)/(p-2.0)
HL=S*I
def stats(d,idx):
    v=d[idx]; m=v.mean(); s=v.var()
    return dict(n=int(v.size),mean=round(float(m),4),var=round(float(s),4),
                skew=round(float(((v-m)**3).mean()/s**1.5),4),kurt=round(float(((v-m)**4).mean()/s**2),4))
def analyse(R,HL,tag):
    k=np.arange(K); out={}
    d=np.zeros(K); ok=HL>50; d[ok]=(R[ok]-HL[ok])/np.sqrt(2*HL[ok])
    for j in range(13,J-1):
        w=(k>=1<<j)&(k<1<<(j+1))&ok
        row=dict(all=stats(d,w),div3=stats(d,w&(k%3==0)),not3=stats(d,w&(k%3!=0)),
                 div15=stats(d,w&(k%15==0)),pow_free=stats(d,w&(k%3!=0)&(k%5!=0)&(k%7!=0)))
        lo,hi=1<<j,1<<(j+1); seg=d[lo:hi]; seg=seg-seg.mean()
        row["acf"]=[round(float((seg[:-g]*seg[g:]).mean()/seg.var()),4) for g in (1,2,3,4,5,6,7,15,105)]
        sm=np.convolve(seg,np.ones(1024)/1024,mode="same"); row["var_detrended"]=round(float((seg-sm).var()),4)
        row["var_of_running_mean_x1024"]=round(float(sm.var()*1024),3)
        if j+1<J-1:
            dd=d[2*lo:2*hi:2]; row["corr_N_2N"]=round(float(np.corrcoef(d[lo:hi],dd)[0,1]),4)
        row["mean_R"]=round(float(R[lo:hi].mean()),1)
        out[str(j+1)]=row
    return out
res=dict(J=J,primes=analyse(R,HL,"primes"))
# control: Cramer model on integers coprime to 210
rng=np.random.default_rng(7); W=210; cop=np.array([math.gcd(i,W)==1 for i in range(W)])
m=np.zeros(M+1); n=np.arange(M+1); msk=cop[n%W]&(n>=11); m[msk]=np.minimum(1.0,(W/48.0)/np.log(n[msk]))
xs=(rng.random(M+1)<m).astype(float)
Rs=np.rint(conv(xs)); Ms=conv(m)
res["cramer210"]=analyse(Rs,Ms,"cramer")
json.dump(res,open(os.path.join(os.path.dirname(__file__),"disp.json"),"w"),indent=1)
for tag in ("primes","cramer210"):
    print(tag)
    for j,row in res[tag].items():
        print(j,row["all"]["mean"],row["all"]["var"],"d3",row["div3"]["var"],"n3",row["not3"]["var"],"detr",row["var_detrended"],"slow",row["var_of_running_mean_x1024"],"acf",row["acf"][:3],"2N",row.get("corr_N_2N"))
