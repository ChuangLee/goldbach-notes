"""Compare three binary partitions of the sign and one ternary partition. Optimize all hidden pairings."""
from folds import build, np, json, ROOT


def minimum(x,y,l,r,mid):
    # All viable reorderings use the same residue and the same upper bit.
    a = np.where(l%2==0,x,0.)
    b = np.where(r%2==0,y,0.)
    tags = {'semiprime':r==2, 'negative':b<0, 'positive':b>0,
            'nonzero':b!=0, 'sign':np.sign(b)}
    out = {}
    for name,tag in tags.items():
        val = mid
        mixed = 0
        for i in range(30):
            c,d,t = a[i::30],b[i::30],tag[i::30]
            for h in np.unique(t):
                mask = (t==h)
                k = r[i::30][mask]
                if (k==1).any() and (k!=1).any():
                    mixed += int((k==1).sum())
                val += 2*(np.sort(c[mask])*np.sort(d[mask])[::-1]).sum()
        out[name] = round(float(val)/(2*len(x)+1),10)
        out[name+'_movable_primes'] = mixed
    out['upper_primes'] = int((r==1).sum())
    return out


def sample(n,b,k):
    lo,m = n//4+1,n//2
    l,r = slice(lo,m),slice(n-lo,m,-1)
    return dict(N=n,**minimum(b[l],b[r],k[l],k[r],b[m]**2 if k[m]%2==0 else 0.))


if __name__=='__main__':
    data = json.loads((ROOT/'folds.json').read_text())
    ns = {key:[p['N'] for p in data[key]] for key in ('reference','transfer','fresh')}
    ns['unseen'] = [2**23+210*i+2*(i*i%13)+16 for i in range(8)]
    b,k,_,_ = build(max(map(max,ns.values())))
    out = {key:[sample(n,b,k) for n in targets] for key,targets in ns.items()}
    for key in ('reference','transfer','fresh'):
        for row,old in zip(out[key],data[key]):
            for t in ('semiprime','negative','positive','nonzero','sign'):
                assert old['min_mod30']-1.e-8 <= row[t] <= old['real']['C']+1.e-8
    print(json.dumps(out,indent=1))
