"""Process CPU time in ns. Fixed inputs, cyclic order, fresh caches for every call."""
from statistics import median
from time import process_time_ns
import json
import platform
import sys
from holdout import GROUPS, NEW, Sample, probe, HERE
from periods import AXES, ORDER, f, np
from static import fit
from learn import train


def measured(fn, *args):
    start = process_time_ns()
    value = fn(*args)
    return value,process_time_ns()-start


def run():
    methods = {'scan':'scan','static':NEW,'balance':'balance'}
    _, build = measured(f.Order.grid,AXES)
    _, learning = measured(train)
    _, compile_time = measured(fit)
    rows = []
    for group in GROUPS:
        for n in group:
            sample, setup = measured(Sample,n)
            costs = {}
            y0 = None
            for j in range(3):
                keys = list(methods)
                for k in keys[j:]+keys[:j]:
                    (y, _, _, _), elapsed = measured(probe,[sample],methods[k])
                    if y0 is None:
                        y0 = y
                    assert y == y0
                    costs.setdefault(k,[]).append(elapsed)
            rows.append(dict(n=n,prepare=setup,measured=costs))
    total = {k:sum(median(row['measured'][k]) for row in rows) for k in methods}
    return dict(python=platform.python_version(),machine=platform.machine(),numpy=np.__version__,
                unit='process CPU ns',order_setup=build,train=learning,fit=compile_time,rows=rows,
                preparation=sum(r['prepare'] for r in rows),queries=total)


if __name__ == '__main__':
    timing = run()
    if '--write' in sys.argv:
        (HERE/'cpu.json').write_text(json.dumps(timing,separators=(',',':'))+'\n')
    print({k:v for k,v in timing.items() if k!='rows'})
