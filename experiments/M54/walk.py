"""Signed progressions at one N. Every monomial selects one endpoint type per site."""
import json
from ghost import sets


def pack(values, length, start):
    buf = bytearray((length+7)//8)
    for x in values:
        j = x-start
        assert 0 <= j < length
        buf[j//8] |= 1 << (j%8)
    return int.from_bytes(buf,'little')


def words(left, right, length, h, k, stripe=None):
    """Bit t of each input is membership at a physical address, never its rough rank."""
    assert h>0 and k>=2 and (k-1)*h < length
    end = length-(k-1)*h
    starts = (1 << end)-1
    if stripe is not None:
        assert 0 <= stripe < k
        # The k slots of all starts in this stripe are mutually disjoint.
        starts = sum(((1 << min(h,end-i))-1) << i for i in range(stripe*h,end,k*h))
    out = [starts]
    for j in range(k):
        a,b = left>>(j*h),right>>(j*h)
        out = [group & choice for group in out for choice in (a,b)]
    return [s.bit_count() for s in out]


def signed(cnt):
    return sum(c if i.bit_count()%2==0 else -c for i,c in enumerate(cnt))


def read(n):
    U,V,B,_ = sets(n)
    length = n//32
    v,b = [pack(data, length,n//4) for data in (V,B)]
    bounds = []
    for k in range(2,5):
        hlist = list(range(210,min(65*210, (length-1)//(k-1)+1),210))
        readings = [signed(words(v,b,length,h,k)) for h in hlist]
        best = min(readings)
        h = hlist[readings.index(best)]
        counts = words(v,b,length,h,k)
        stripes = [signed(words(v,b,length,h,k,r)) for r in range(k)]
        assert sum(stripes) == best
        bounds.append(dict(k=k,values=readings,h=h,best=best,VB=counts,striped=stripes,
                           forced=max(0,-min(stripes))))
    # Separate direct audit after all bounds. Never passed to words().
    actual = len(set(B)-set(V))
    assert max(a['forced'] for a in bounds) <= actual
    return dict(N=n,U=len(U),V=len(V),B=len(B),actual=actual,by_length=bounds)


if __name__ == '__main__':
    data = [read(n) for n in [65528,65536,65542]+[1<<e for e in range(17,27)]]
    print(json.dumps(data,separators=(',',':')))
