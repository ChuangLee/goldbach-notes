"""Job 42. Same inclusive sample schedule and reductions as lib.pred."""
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'x/rev/pred'))
import lib

NAMES = 'zhang tw tw55 t1 t2 root root_central PI hl typeI O c3_4 rfb_c3 rfb_L rfb_id neg layer gc sig14 sig14_nocross'.split()
WORLDS = 'real liouville random rough hole odd rough100 rough300'.split()


def scan(exe, lo, hi, k, workers):
    step = max(2, ((hi-lo)//k) | 1)
    step += step % 2
    ns = range(lo+lo%2, hi+1, step)
    sig = range(lo+(14-lo)%16, hi+1, 16*max(1, (hi-lo)//16//k))
    tasks = [[n, int(n**.3), int(n**.55), int(n**.4), int(n**(1/3))] for n in ns]
    tasks.extend([n, 0, 0, 0, 0] for n in sig)
    xi = np.random.default_rng(1).integers(0, 2, hi+1).astype('u1')
    run = subprocess.run([exe, str(hi), str(len(tasks)), str(int(hi**.55)), str(workers)],
                         input=xi.tobytes()+np.array(tasks, np.int32).tobytes(),
                         stdout=subprocess.PIPE, check=True)
    a = np.frombuffer(run.stdout, np.float64).reshape(len(tasks),20,8).copy()
    base = a[:len(ns)]
    base[:,5] /= np.array([lib.HL(n) for n in ns])[:,None]
    base[:,6] /= np.array([lib.HL(n, True) for n in ns])[:,None]
    base[:,7] = base[:,6]-.25
    base[:,8] = np.minimum(base[:,5]-.5, 2-base[:,5])
    a[len(ns):,18] /= np.array([lib.HL(n) for n in sig])[:,None]
    a[len(ns):,18] *= 32
    return np.array(ns), np.array(sig), a


def summarize(x):
    valid = x[~np.isnan(x)]
    return [len(valid), int((valid<=0).sum()), round(float(valid.min(initial=np.inf)),5)]


if __name__ == '__main__':
    exe = sys.argv[1]
    lo, hi, k, workers = map(int,sys.argv[2:6])
    ns, sig, a = scan(exe, lo, hi, k, workers)
    if len(sys.argv)>6:
        np.savez_compressed(sys.argv[6], ns=ns, sig=sig, a=a, names=NAMES, worlds=WORLDS)
    res = {name:{w:summarize(a[:,i,j]) for j,w in enumerate(WORLDS)} for i,name in enumerate(NAMES)}
    print(json.dumps(dict(mode='worlds',lo=lo,hi=hi,k=k,res=res)))
