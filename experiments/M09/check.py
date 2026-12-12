"""Small comparison with [A]'s original predicates and recorded capacities."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from cap import GRID
from dense import quarter
from worlds import NAMES, WORLDS, scan, lib


def check(central, worlds, lp):
    assert list(lib.PRED)==NAMES and lib.WORLDS==WORLDS
    ns, sig, a = scan(worlds, 1024, 8192, 12, 2)
    lib.sieve(8192)
    for i,n in enumerate([*ns,*sig]):
        for w,world in enumerate(WORLDS):
            c = lib.ctx(int(n),world)
            for j,name in enumerate(NAMES):
                if (j>=18) != (i>=len(ns)):
                    continue
                result = lib.PRED[name](c)
                y = np.nan if result is None else result
                assert np.isclose(a[i,j,w],y,equal_nan=True), (int(n),name,world,a[i,j,w],y)
    lo,hi = 1024,8192
    q = quarter(lo,hi)
    buf = subprocess.check_output([central,str(lo),str(hi),'2'])
    counts = np.frombuffer(buf,np.int32).reshape(-1,4)
    for k,n in enumerate(range(lo,hi,2)):
        c = lib.ctx(n,'real')
        assert np.array_equal(lib.stats(c,4,False)[:2],q[k]), n
        assert np.array_equal(lib.stats(c,5,True)[2][1:5],counts[k]), n
    ref = Path(__file__).resolve().parents[2]/'x/rev/gen/R2/lp_cap.jsonl'
    def extract(path):
        return {(r['N'],r['tau'],r['th2']):[r[k] for k in ('cols','rows','P','Bstar')]
                for r in map(json.loads,Path(path).read_text().splitlines()) if 'fam' not in r}
    b = extract(lp)
    a = extract(ref)
    common = a.keys() & b.keys()
    assert len(b)==len(GRID) and len(common)>=9
    for key in common:
        assert a[key]==b[key], (key,a[key],b[key])
    print('ok',len(ns),len(sig),len(counts),len(common))


if __name__=='__main__':
    check(*sys.argv[1:])
