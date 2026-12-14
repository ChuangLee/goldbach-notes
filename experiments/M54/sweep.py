"""Original M52 statistic over all even strides, with and without its diagonal."""
from ghost import sieve
import json


def cells(n, w, left, right):
    """Bit x of left/right equals P(x)/P(n-x), respectively."""
    mask = ((1 << w)-1) & ~7
    l = [left >> (i*w) & mask for i in range(6)]
    r = [right >> (i*w) & mask for i in range(6)]
    return [[(u & v).bit_count() for v in r] for u in l]


def sweep(n):
    p, _ = sieve(n)
    p[::2] = bytes(len(p[::2]))
    as_int = lambda s: int(''.join(map(str,s[::-1])),2)
    left, right = as_int(p), as_int(p[::-1])
    def empty():
        return dict(count=0, positive=0, sum=0, erased=0, erased_positive=0, aligned_gain=0)
    out = dict(even=empty(), wheel=empty())
    for w in range(4,n//12+1,2):
        C = cells(n,w,left,right)
        g = sum(C[i][i] for i in range(6))
        e = sum(C[i][i]**2 for i in range(6))
        t = sum(map(sum,C))
        energy = sum(c*c for row in C for c in row)
        u = t-g
        off = u*u-30*(energy-e)
        gain = 2*u*g+g*g-30*e
        phi = t*t-30*energy
        assert off <= 0 and phi == off+gain
        for name, s in out.items():
            if name == 'wheel' and w % 210:
                continue
            s['count'] += 1
            s['positive'] += (phi>0)
            s['sum'] += phi
            s['erased'] += off
            s['erased_positive'] += (off>0)
            s['aligned_gain'] += gain
    return dict(N=n, **out)


if __name__ == '__main__':
    print(json.dumps([sweep(n) for n in (65528,65536,65542)], indent=2))
