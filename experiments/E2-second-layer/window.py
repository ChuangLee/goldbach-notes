"""Distribution, linear Pearson correlations and one-sided power spectrum."""
import json
from fractions import Fraction
from math import gcd
import numpy as np
from scipy import fft
from scipy.stats import norm
from analyze import HERE, STOP, START_HIGH, write_csv

M = STOP-START_HIGH
MAX_LAG = 10500  # 100 multiples of 210 on the N-axis
BLOCK = 262144


def thirds_by_block(x):
    rows = []
    step = (M-1)//8
    for a in range(0,M-1,step):
        b = M if a+step==M-1 else a+step
        first = 2*(START_HIGH+a)
        v = x[a:b]
        rows.append(dict(first=first,last=first+2*(len(v)-1),
                         **{f'mean_{r}':v[(2*(r-first))%3::3].mean() for r in range(3)}))
    write_csv('thirds_by_block.csv',rows)


def distribution(x):
    mu, sd = float(x.mean()), float(x.std())
    m3 = m4 = 0.
    for a in range(0,M,BLOCK):
        z = (x[a:a+BLOCK]-mu)/sd
        m3 += np.sum(z**3)
        m4 += np.sum(z**4)
    tails = []
    for t in (3,4,5):
        count = np.count_nonzero(np.abs(x)>t)
        standardized = np.count_nonzero(np.abs(x-mu)>t*sd)
        tails.append(dict(t=t,count=count,empirical=count/M,normal_01=2*norm.sf(t),
                          normal_fitted=norm.cdf((-t-mu)/sd)+norm.sf((t-mu)/sd),
                          standardized_count=standardized,standardized=standardized/M))
    write_csv('tails.csv',tails)
    levels = np.array([.0001,.001,.01,.1,.25,.5,.75,.9,.99,.999,.9999])
    values = np.quantile(x,levels)
    write_csv('quantiles.csv',[dict(prob=p,empirical=v,normal_fitted=norm.ppf(p,mu,sd))
                               for p,v in zip(levels,values)])
    lo, hi = np.floor(float(x.min())*10), np.ceil(float(x.max())*10)
    bounds = np.arange(lo,hi+1)/10
    counts = np.histogram(x,bins=bounds)[0]
    assert counts.sum()==M
    write_csv('histogram.csv',[dict(left=l,right=r,count=n,density=n/(M*(r-l)))
                               for l,r,n in zip(bounds,bounds[1:],counts)])
    return dict(n=M,mean=mu,sd=sd,skew=m3/M,kurtosis=m4/M,excess=m4/M-3,
                minimum=float(x.min()),maximum=float(x.max()))


def acf(x):
    # For 0 <= j <= MAX_LAG, calculate sum x[i]*x[i+j] over a block of left indices.
    length = fft.next_fast_len(BLOCK+MAX_LAG, real=True)
    lags = np.arange(MAX_LAG+1)
    xy = np.zeros(len(lags))
    for a in range(0,M,BLOCK):
        left = x[a:a+BLOCK]
        right = x[a:a+BLOCK+MAX_LAG]
        f = fft.rfft(left,n=length)
        g = fft.rfft(right,n=length)
        xy += fft.irfft(f.conj()*g,n=length)[:len(lags)]
    def sums(one):
        return np.r_[0.,np.cumsum(one)]
    head,tail = x[:MAX_LAG], x[-MAX_LAG:][::-1]
    total, ss = x.sum(), x@x
    n = M-lags
    l,r = total-sums(tail), total-sums(head)
    ll,rr = ss-sums(tail**2), ss-sums(head**2)
    rho = (xy-l*r/n)/np.sqrt((ll-l*l/n)*(rr-r*r/n))
    assert abs(rho[0]-1)<1e-12
    errors = []
    for j in (1,105,999,MAX_LAG):
        a,b = x[:-j],x[j:]
        a0,b0 = a.mean(),b.mean()
        check = (a@b/len(a)-a0*b0)/(a.std()*b.std())
        errors.append(abs(check-rho[j]))
    assert max(errors)<1e-12
    hs = 2*lags[1:1001]
    rs = rho[1:1001]
    write_csv('acf.csv',[dict(h=h,rho=r) for h,r in zip(hs,rs)])
    write_csv('acf_210.csv',[dict(h=210*j,rho=rho[105*j]) for j in range(1,101)])
    rows = []
    for d in (3,5,7,11,13,17,19,23,29,31,210):
        yes = hs%d==0
        near = (rho[(hs[yes]-2)//2]+rho[(hs[yes]+2)//2])/2
        rows.append(dict(divisor=d,num=yes.sum(),mean_multiple=rs[yes].mean(),
                         mean_other=rs[~yes].mean(),mean_neighbor_diff=(rs[yes]-near).mean(),
                         mean_abs_multiple=np.abs(rs[yes]).mean(),
                         mean_abs_other=np.abs(rs[~yes]).mean(),max_on_multiple=rs[yes].max()))
    write_csv('lag_divisors.csv',rows)
    def factors(h):
        out = []
        p=2
        while p*p<=h:
            k=0
            while h%p==0:
                k+=1
                h//=p
            if k:
                out.append(str(p) if k==1 else f'{p}^{k}')
            p+=1
        if h>1:
            out.append(str(h))
        return ' × '.join(out)
    write_csv('acf_top.csv',[dict(h=hs[j],rho=rs[j],factors=factors(int(hs[j])))
                              for j in np.argsort(-np.abs(rs))[:20]])
    return max(errors)


def spectrum(x):
    # Exact unpadded DFT. n=b+B*a, k=u+A*v. Transform a, multiply by
    # exp(-2*pi*i*b*u/M), then transform b. Tile the large prime-length stage.
    A,B = 4901,5101
    size = M
    assert A*B == size and size%2 == 1
    first = fft.fft(x.reshape(A,B),axis=0)
    matrix = np.empty((B//2+1,A))
    b = np.arange(B)
    for lo in range(0,A,32):
        u = np.arange(lo,min(lo+32,A))
        twiddle = np.exp((-2j*np.pi/size)*(u[:,None]*b))
        out = fft.fft(first[lo:lo+len(u)]*twiddle,axis=1)
        matrix[:,lo:lo+len(u)] = np.abs(out[:,:B//2+1].T)**2
    del first
    power = matrix.ravel()[:size//2+1]
    direct_errors = []
    for k in (2, size//3, round(size*2/19)):
        value = 0j
        for lo in range(0,size,BLOCK):
            idx = np.arange(lo,min(lo+BLOCK,size))
            phase = np.exp((-2j*np.pi/size)*((idx*k)%size))
            value += np.dot(x[lo:lo+len(idx)],phase)
        direct_errors.append(abs(power[k]/abs(value)**2-1))
    assert max(direct_errors)<1e-10
    power[0] = 0.
    if size%2==0:
        power[-1] *= .5
    total = power.sum()
    error = abs(2*total/(size*(x@x))-1)
    assert error<1e-12
    power /= total
    # Rank distinct local maxima including either end of the positive-frequency range.
    peaks = np.flatnonzero((power[1:-1]>=power[:-2]) & (power[1:-1]>power[2:]))+1
    if power[-1]>power[-2]:
        peaks = np.append(peaks,len(power)-1)
    take = peaks[np.argpartition(power[peaks],-20)[-20:]]
    rows = []
    for j in take[np.argsort(-power[take])]:
        fr = Fraction(int(j),size)
        row = dict(bin=j,freq=float(fr),share=power[j])
        for q in (64,4096):
            rat = fr.limit_denominator(q)
            row[f'rat_{q}'] = f'{rat.numerator}/{rat.denominator}'
            row[f'offset_bins_{q}'] = float((fr-rat)*size)
        rows.append(row)
    write_csv('spectrum_top.csv',rows)
    # Merge overlapping integer bin intervals. All endpoints are obtained with
    # integer arithmetic, even at an exact half-bin tie.
    csum = np.r_[0.,np.cumsum(power)]
    cap = len(power)-1
    arcs = []
    for Q in (8,16,32,64,128,256,512):
        fracs = sorted((Fraction(a,q) for q in range(1,Q+1) for a in range(q//2+1)
                        if gcd(a,q)==1))
        nums = np.array([f.numerator for f in fracs])
        dens = np.array([f.denominator for f in fracs])
        for width in (.5,2,16,64):
            w2 = int(2*width)
            left = np.maximum(1,-((w2*dens-2*size*nums)//(2*dens)))
            right = np.minimum(cap,(2*size*nums+w2*dens)//(2*dens))
            keep = right>=left
            left,right = left[keep],right[keep]
            new = np.r_[True,left[1:]>right[:-1]+1]
            starts = left[new]
            ends = right[np.r_[new[1:],True]]
            share = (csum[ends+1]-csum[starts]).sum()
            covered = (ends-starts+1).sum()
            arcs.append(dict(qmax=Q,radius_bins=width,bins=covered,
                             bin_fraction=covered/cap,energy_fraction=share,
                             enrichment=share/(covered/cap)))
    write_csv('arcs.csv',arcs)
    return dict(fft_length=size,dft_power_check=max(direct_errors),parseval_relerr=error,top20_share=sum(r['share'] for r in rows))


if __name__ == '__main__':
    raw = np.memmap(HERE/'delta2-high.f64',mode='r',dtype='<f8',shape=(M,))
    thirds_by_block(raw)
    info = distribution(raw)
    x = raw-info['mean']
    info['acf_max_check_error'] = acf(x)
    info.update(spectrum(x))
    (HERE/'window.json').write_text(json.dumps(info,indent=2)+'\n')
    print(info)
