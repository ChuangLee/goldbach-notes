"""An additional frozen test not used to pick the AP examples."""
from trial import HERE,sys,vm,hashlib,json
import reflection

raw=(HERE/'challenge.json').read_bytes()
assert hashlib.sha256(raw).hexdigest()=='dd5008505e0e54da1418fe4d8217cd2d9514cf4e0b2270b088ddb06a7d561709'
plan=json.loads(raw)
cases=[]
for h in plan['offsets']:
    source=reflection.Source(plan['base']+h,plan['k'])
    row=[]
    for q in plan['moduli']:
        v=source.lock(q).compare()
        row.append([v['worlds'][w]['pairs'] for w in ('avoid','real','align')])
    # The coarse partitions are exact quotients of the next one.
    assert all(a[0]<=b[0] and a[1]==b[1] and a[2]>=b[2] for a,b in zip(row,row[1:]))
    cases.append(row)
forced={str(q):sum(r[j][0]>0 for r in cases) for j,q in enumerate(plan['moduli'])}
f=HERE/'challenge-results.json'
out=vm.encode(dict(sums=len(cases),moduli=plan['moduli'],rows=cases,forced=forced))+'\n'
if '--write' in sys.argv:
    f.write_text(out)
if f.read_text()!=out:
    raise ValueError('challenge changed')
print(forced)
