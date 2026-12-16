"""Two finite support tests. The mark 5 here is a toy, not an asymptotic band."""
from math import isqrt
import json


def prime(n):
    return int(n > 1 and all(n % i for i in range(2, isqrt(n) + 1)))


def run():
    N, mark = 94, 5
    sources = (11, 13)
    targets = tuple(mark * u for u in sources)
    assert all(u % mark and v < N for u,v in zip(sources, targets))
    before, native = ([prime(N-u) for u in side] for side in (sources, targets))
    assert (before, native) == ([1,0],[0,1])
    delta = [1,-1,0,0]
    def pair(a,d):
        return sum(u*v for u,v in zip(a,d))
    def push(d):
        return [0,0,d[0],d[1]]
    def pull(a):
        return [a[2],a[3],0,0]
    indicator = [0,0,1,1]
    detail = [0,0,1,0]
    assert not any(a*d for a,d in zip(indicator,delta))
    assert pair(indicator,push(delta)) == 0
    assert pair(detail,push(delta)) == pair(pull(detail),delta) == 1
    assert push(before+[0,0])[2:] != native
    return dict(N=N,toy_mark=mark,unmarked=sources,marked=targets,
                weights_transported=before,weights_native=native,synthetic_delta=delta,
                observed=[pair(detail,delta),pair(indicator,push(delta)),pair(detail,push(delta))])


if __name__ == '__main__':
    print(json.dumps(run()))
