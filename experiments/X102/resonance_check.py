"""Exact square-class collision counts and a fixed extended Rademacher sample."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import prod
from pathlib import Path
import json
from kernel_check import factors


SEED=b'RESONANCE-v1'
KERNEL_SIGNS={}


@lru_cache(None)
def prime_sign(p):
    return 1-2*(sha256(SEED+b'/'+str(p).encode('ascii')).digest()[0]&1)


@lru_cache(None)
def sign(n):
    return prod(prime_sign(p) for p in factors(n))


def square_class(row):
    odd=set()
    for n in row:
        for p in factors(n):
            if p in odd:
                odd.remove(p)
            else:
                odd.add(p)
    D=prod(odd)
    s=prod(prime_sign(p) for p in odd)
    assert KERNEL_SIGNS.setdefault(D,s)==s
    return D


def stat(counts, sample):
    total=sum(counts.values())
    assert sample==sum(value*KERNEL_SIGNS[kernel] for kernel,value in counts.items())
    return {'rows':total,'distinct':len(counts),'max_multiplicity':max(counts.values(),default=0),
            'second_moment':sum(v*v for v in counts.values()),
            'seeded_sum':sample,'witness':min(counts,key=lambda x:(-counts[x],x)) if counts else None}


def affine(terms,T):
    counts=Counter()
    sample=0
    for n in range(1,T+1):
        row=tuple(a*n+b for a,b in terms)
        assert min(row)>0
        D=square_class(row)
        s=prod(sign(v) for v in row)
        assert s==KERNEL_SIGNS[D]
        counts[D]+=1
        sample+=s
    return {'forms':terms,**stat(counts,sample)}


def mask(y):
    f=factors(y)
    return len(f)>=4 and len(f)==len(set(f))


def shifts():
    N=2**20
    a,ap=37,43
    B=8192
    points=[]
    for b in range(B,2*B):
        if b%2==0:
            continue
        if 3*(a*b-10)<N or 3*(ap*b+10)>2*N:
            continue
        points.append(b)
    out=[]
    for h in range(-10,11,2):
        classes=Counter()
        gated=Counter()
        exact=visible=0
        delta_plus=delta_minus=0
        for b in points:
            u=a*b-h
            v=ap*b-h
            y=N-u
            yp=N-v
            assert 3*y>=N and 3*yp>=N and 3*y<=2*N and 3*yp<=2*N
            D=square_class((u,v))
            phase=sign(u)*sign(v)
            classes[D]+=1
            exact+=phase
            g,gp=int(mask(y)),int(mask(yp))
            # 9 times the deviation of each pair density from one.
            dp=(3+g*sign(u))*(3+gp*sign(v))-9
            dm=(3-g*sign(u))*(3-gp*sign(v))-9
            assert dp+dm==2*g*gp*phase
            delta_plus+=dp
            delta_minus+=dm
            if g*gp:
                gated[D]+=1
                visible+=phase
        if h==0:
            assert set(classes)=={a*ap}
            assert abs(exact)==len(points)
            assert abs(visible)==sum(gated.values())
        out.append({'shift':h,'determinant':(ap-a)*h,
                    'all':stat(classes,exact),'both_four_or_more':stat(gated,visible),
                    'nine_times_shift_plus':delta_plus,'nine_times_shift_minus':delta_minus})
    return {'N':N,'a':a,'ap':ap,'B':B,'first_b':points[0],'last_b':points[-1],
            'step':2,'rows':len(points),'offsets':out}


def main():
    forms=[
        [(1,0),(3,0),(1,1),(5,5)],
        [(1,0),(3,0),(1,1),(5,6)],
        [(1,0),(3,0),(1,1)],
        [(1,0),(-1,8193)],
        [(1,0),(1,1),(1,2),(1,3),(1,4)],
        [(6,1),(6,5),(12,7),(18,11),(24,5),(30,13)]
    ]
    result={'seed':SEED.decode('ascii'),'actual':shifts(),
            'affine':[affine(f,8192) for f in forms]}
    assert result['affine'][0]['second_moment']==8192**2
    assert result['affine'][0]['witness']==15
    text=json.dumps(result,indent=2,sort_keys=True)+'\n'
    Path(__file__).with_suffix('.json').write_text(text)
    print(text,end='')


if __name__=='__main__':
    main()
