"""Recompute the published toy instances from N alone. Standard library only."""
import json
from math import gcd, isqrt
from pathlib import Path
import sys

from single import solve_one
from solve import collect, extract, parameters, primes, unit_basis


TWO=[2008595214911,2088847405727,2123054725427,2162952487067,2166423119687,2172322076567]
ONE=[95981223293,96195857269,96656689469,97072507373]
HELD=[7151435051,7152705253,7155506053,7156506479,
      7157466947,7159928339,7161419347,7163210893]


def baseline(n,B,t,m):
    base=primes(B)
    small=[p for p in base if n%p==0]
    trivial={str(z):gcd(z,n) for z in sorted({m-1,m,m+1,t-4,t-1,t,t+1})}
    pp={}
    for v in sorted({2,3,t,m}):
        x=v
        for p in base:
            z=p
            while z*p<=n:
                z*=p
            x=pow(x,z,n)
        pp[str(v)]=gcd(x-1,n)
    s=isqrt(n)+1
    a=s
    while True:
        d=a*a-n
        r=isqrt(d)
        if r*r==d:
            break
        a+=1
    x=y=2
    c=1
    for k in range(1,100001):
        x=(x*x+c)%n
        y=(y*y+c)%n
        y=(y*y+c)%n
        z=gcd(x-y,n)
        if z>1:
            break
    return dict(B=B,trial_divisors=small,trial_count=len(base),gcd=trivial,
                p_minus_one_gcd=pp,fermat_steps=a-s+1,fermat_factor=a-r,
                rho_steps=k,rho_gcd=z)


def two(n,keep):
    A,B=560,4096
    t,m=parameters(n)
    data=dict(N=n,A=A,B=B,ell=t,m=m)
    for augmented in (False,True):
        cols,scan=collect(n,A,B,augmented)
        for index,model in enumerate(['anchor','rational']):
            if augmented and model=='rational':
                continue
            name='include_2_3' if augmented else model
            vectors,stats=unit_basis(cols[index],t,m,n,B,model)
            test=extract(n,m,t,vectors,model)
            data[name]=dict(stats=stats,vectors=vectors,result=test,scan=scan)
    if keep is not None:
        keep.append(json.loads(json.dumps(data)))
    for key in ('anchor','include_2_3','rational'):
        for u in data[key]['vectors']:
            del u['relation']
    data['comparison']=baseline(n,B,t,m)
    return data


def one(n,A,rule,keep):
    B=2048
    data=solve_one(n,A,B,True,certificate=keep is not None,rule=rule)
    if keep is not None:
        keep.append(json.loads(json.dumps(data)))
        for u in data['vectors']:
            del u['relation']
    data['comparison']=baseline(n,B,data['ell'],3)
    return data


def run(quick=False):
    out={'two_fields':[],'one_field':[],'holdout':[]}
    cert={'two_fields':[],'one_field':[],'holdout':[]}
    for n in TWO[:1 if quick else None]:
        out['two_fields'].append(two(n,cert['two_fields'] if n==TWO[0] else None))
    for n in ONE[:1 if quick else None]:
        out['one_field'].append(one(n,4096,'odd',cert['one_field'] if n==ONE[0] else None))
    for n in HELD[:1 if quick else None]:
        data=one(n,2304,'include_three',cert['holdout'] if n==HELD[0] else None)
        if n%4==3:
            old=one(n,2304,'odd',None)
            del old['comparison']
            data['without_three']=old
            if n in (HELD[0],HELD[3]):
                for rule in ('least','odd_coprime'):
                    alt=one(n,2304,rule,None)
                    del alt['comparison']
                    data[rule]=alt
        out['holdout'].append(data)
    return out,cert


if __name__=='__main__':
    out,cert=run('--quick' in sys.argv)
    if '--certificate' in sys.argv:
        dst=Path(sys.argv[sys.argv.index('--certificate')+1])
        dst.write_text(json.dumps(cert,separators=(',',':'))+'\n')
    print(json.dumps(out,indent=2))
