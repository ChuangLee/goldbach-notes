"""Independent checker of the saved witnesses. No imports from the generators."""
import json
import sys
from math import gcd, isqrt, lcm, prod
from pathlib import Path

BASE = Path(__file__).parent


def read(name):
    return json.loads((BASE / (name+'.json')).read_text())


def trial(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))


def table(n):
    ps = []
    for x in range(2,n+1):
        for p in ps:
            if p*p>x:
                ps.append(x)
                break
            if x%p==0:
                break
        else:
            ps.append(x)
    return ps


def library():
    d = read('library')
    w,n = d['W'],d['N']
    ps = table(isqrt(n))
    labels = d['x_by_little_endian_mask']
    assert n==6*w and w%6==0 and len(set(labels))==len(labels)==4096
    for mask,x in enumerate(labels):
        assert x%6==1 and gcd(x,w)==1 and 0<2*x<w
        for j in range(12):
            v = x+j*w if j<6 else n-x-(j-6)*w
            ok = v>1
            for p in ps:
                if p*p>v:
                    break
                if v%p==0:
                    ok = False
                    break
            assert ok==bool(mask&(1<<j)),(mask,j,v)
    slots = read('tiles')
    for row in slots['slots']:
        for a,(p,q,left,right) in enumerate(row['rows']):
            assert p==row['x']+a*slots['W'] and p+q==slots['N']
            assert trial(p)==left and trial(q)==right
    return 12*len(labels)


PS = table(2000)
WHEEL = prod(PS)


def negative(n):
    if n<=2000:
        return not trial(n)
    return gcd(n,WHEEL)>1 or any(pow(a,n-1,n)!=1 for a in (2,3))


def prove(n,tree):
    if n<=1000:
        assert trial(n)
        return
    u,ff = tree[str(n)]
    assert prod(ff)==n-1 and pow(u,n-1,n)==1
    for p in set(ff):
        assert 1<p<n and gcd(n,pow(u,(n-1)//p,n)-1)==1
        prove(p,tree)


def rational(windows):
    pool = read('pool')['rows']
    assert len(pool)==len({row[0] for row in pool})==1024
    for raw,u,*_ in pool:
        p = int(raw)
        q = p//2
        assert p==2*q+1 and (q-1)%2**44==0 and q<2**88
        assert pow(u,(q-1)//2,q)==q-1
        assert pow(2,p-1,p)==1 and gcd(3,p)==1
    out = []
    for row in windows['winners']:
        p,m,n = int(row['P']),row['m'],int(row['N'])
        x,y = map(int,row['pair'])
        assert p==int(pool[row['index']][0]) and p%4==3 and m>=4 and not m&(m-1)
        assert x+y==n==p*m and 1<=row['v']<=row['V']
        for t in [p,p//2,x,y]:
            prove(t,windows['pratt'])
        assert row['v']*x-row['a']*p==row['r']
        count = 0
        # Scan ordinary integer intervals around the grid including both signs
        # and unreduced fractions. No modular inverse or coprimality shortcut.
        for v in range(1,row['V']+1):
            for a in range(m*v+1):
                lo = max(2,(a*p-row['r'])//v+1)
                hi = min(n-2,(a*p+row['r']-1)//v)
                for z in range(lo,hi+1):
                    assert negative(z) or negative(n-z),(v,a,z)
                    count += 1
        out.append([m,row['V'],row['r'],count])
    return out


def trace(u,k,n):
    # Multiply (s*T+t) mod T^2-u*T+1, independently of the Lucas recursion.
    def mul(a,b):
        s,t = a
        x,y = b
        return ((s*x*u+s*y+t*x)%n,(t*y-s*x)%n)
    z,r = (0,1),(1,0)
    while k:
        if k&1:
            z = mul(z,r)
        k >>= 1
        r = mul(r,r)
    return (u*z[0]+2*z[1])%n


def smooth(n,sign,cert):
    total = n-sign
    rem = total
    for p,u in cert:
        assert trial(p) and rem%p==0
        while rem%p==0:
            rem //= p
        if sign==1:
            assert pow(u,total,n)==1 and gcd(pow(u,total//p,n)-1,n)==1
        else:
            assert gcd(u*u-4,n)==1 and trace(u,total,n)==2
            assert gcd(trace(u,total//p,n)-2,n)==1
    assert rem==1


def grids(windows):
    out = []
    for name in ('grid','farey'):
        row = windows[name]
        z,n = row['z'],int(row['N'])
        w = prod(table(z))
        if name=='grid':
            assert n==w*row['m']
            levels = [row['m']]
        else:
            assert n==w*row['t']*lcm(*range(1,z+1))
            levels = range(2,z+1)
        count = 0
        for b in levels:
            assert n%(b*w)==0 and n//b>2*z+2
            for a in range(1,b):
                if name=='farey' and gcd(a,b)>1:
                    continue
                count += 1
                x = a*(n//b)+1
                assert negative(x) or negative(n-x)
        hit = row['escape']
        p,q = map(int,hit['pair'])
        assert p+q==n and (p-1)*hit['b']==n*hit['a']
        smooth(p,1,hit['plus'])
        smooth(q,-1,hit['minus'])
        out.append([name,count,hit['a'],hit['b']])
    return out


def verify_lift():
    d = read('lift')
    q = d['Q']
    assert q==5*7*11*13*17
    ts = [z for z in range(6,6*q+1,6) if gcd(z,q)==1]
    for x,count in d['layers']:
        ts = [z for z in ts if all(gcd((a*z+x)*((3-a)*z-x),q)>1 for a in (1,2))
              and (x==1 or gcd(3*z-x,q)>1)]
        assert len(ts)==count
        if x==17:
            assert ts==[d['base']] and (ts[0]*d['t'])%q==1
    previous = d['tries'][1]
    step = 1
    for nxt in d['chain']:
        step *= previous['r']
        assert int(previous['pair'][0])==previous['r'] and nxt['r']>previous['r']
        assert nxt['step']==step and int(nxt['W'])%step==0
        previous = nxt
    for row in d['tries']+d['chain']:
        w,n = int(row['W']),int(row['N'])
        p,r = map(int,row['pair'])
        assert w%6==0 and w%(6*q)==d['base'] and n==3*w==p+r
        assert w==d['base']+(row['start']+row['step']*row['idx'])*d['period']
        assert p-row['a']*w==row['r']
        prove(p,d['pratt'])
        prove(r,d['pratt'])
        for a in range(4):
            for x in range(max(2,a*w-row['r']+1),min(n-1,a*w+row['r'])):
                assert negative(x) or negative(n-x)
    assert int(d['tries'][2]['W'])%int(d['tries'][1]['pair'][0])==0
    return [row['r'] for row in d['tries']+d['chain']]


def power(full):
    rows = read('power')['rows']
    assert [r[0] for r in rows]==list(range(256,513))
    assert all(0<h<=18 for _,h,*_ in rows)
    selected = []
    for k,h,a,u,v,_ in rows:
        t = k-h
        p = (a<<t)+1
        q = (1<<k)-p
        assert 0<a<1<<h and a%2==1 and max(p,q)<(2**t-1)**2
        assert pow(u,(p-1)//2,p)==p-1
        assert gcd(v*v-4,q)==1 and trace(v,(q+1)//2,q)==q-2
        for z in p,q:
            assert pow(z,2**h,1<<k)==1 and pow(z,2**(h-1),1<<k)!=1
        if not full and k!=370:
            continue
        # All previous layers at once, then the initial segment of the hit layer.
        # Walk both progressions by their integer values. Only sieve exact factors.
        for start,stride,stop in [(2**(t+1)+1,2**(t+1),1<<k),(2**t+1,2**(t+1),p)]:
            size = len(range(start,stop,stride))
            live = bytearray(b'\1')*size
            for d in PS[1:]:
                for z in [0,1<<k]:
                    j = (z-start)*pow(stride,-1,d)%d
                    if j<size:
                        live[j::d] = bytes(1+(size-1-j)//d)
            for j,flag in enumerate(live):
                if flag:
                    x = start+stride*j
                    assert negative(x) or negative((1<<k)-x),(k,x)
        selected.append(k)
    return {'prime_pairs':len(rows),'exclusions':len(selected),
            'first_max':next(row[:3] for row in rows if row[1]==18)}


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    w = read('windows')
    print(json.dumps(dict(endpoints=library(),rational=rational(w),grids=grids(w),lift=verify_lift(),
                          power=power('--full' in sys.argv)),separators=(',',':')))
