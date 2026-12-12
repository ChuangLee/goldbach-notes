"""Independent exact cyclotomic norm checks in PARI/GP."""
import argparse
import csv
from math import inf
from pathlib import Path
from random import Random
import subprocess

from table import HERE, PRIME, Table, points


def check_pari(n, seed, raw=None):
    rng = Random(seed+n)
    t = Table(n,raw)
    cases = []
    for k, masks in enumerate(t.masks):
        if n <= 16:
            pairs = [(i,j) for i in range(len(masks)) for j in range(i+1)]
        else:
            corners = [0,len(masks)//2,len(masks)-1]
            pairs = sorted(set((i,j) for i in corners for j in corners) |
                           {(rng.randrange(len(masks)),rng.randrange(len(masks))) for _ in range(72)})
        for i,j in pairs:
            r,s = points(masks[i]),points(masks[j])
            cases.append((r,s,t.index(k,i,j)))
    for k in range(n+1):
        for _ in range(4):
            r,s = [tuple(sorted(rng.sample(range(n),k))) for _ in range(2)]
            cases.append((r,s,t.lookup(r,s)))
    cmds = [f'z=Mod(x,polcyclo({n}));',
            f'w(r,s)={{my(k=#r,d);if(!k,return(0));d=matdet(matrix(k,k,i,j,z^((r[i]*s[j])%{n})));if(d==0,-1,valuation(norm(d),{t.p}))}};']
    cmds.extend(f'print(w({list(r)},{list(s)}));' for r,s,_ in cases)
    run = subprocess.run(['gp','-q','-f'],input='\n'.join(cmds)+'\n',text=True,
                         capture_output=True,check=True)
    if run.stderr:
        raise RuntimeError(run.stderr[:1200])
    for (r,s,target),result in zip(cases,run.stdout.splitlines(),strict=True):
        expected = -1 if target == inf else target
        if int(result) != expected:
            raise ValueError((n,r,s,target,result))
    # Compare zero membership to the earlier independently indexed orbit catalog.
    if n in (4,8,9):
        old = {}
        with (HERE.parent/'T25-vanishing'/'zero-orbits.tsv').open() as f:
            for row in csv.DictReader(f,delimiter='\t'):
                if int(row['M']) == n:
                    r,s = [tuple(map(int,row[key].split(','))) for key in ('row_rep','col_rep')]
                    assert t.lookup(r,s) == inf
                    old[len(r)] = old.get(len(r),0)+int(row['multiplicity'])
        for k,masks in enumerate(t.masks):
            count = sum(t.sizes[k][i]*t.sizes[k][j] for i in range(len(masks))
                        for j in range(len(masks)) if t.index(k,i,j)==inf)
            assert count == old.get(k,0) == old.get(n-k,0)
    # Exact bounds for the integer representation and the one-byte table.
    for k,base in enumerate(t.bases):
        n0 = k**k if k else 1
        d = n-n//t.p
        assert (t.p-1)**2*n0 <= 8192**2*t.p**(2*(base//d))
        assert n0**d < t.p**(2*(255+base))
        if t.p == 2 and k:
            prev = k-1
            prev_bound_sq = prev**prev if prev else 1
            assert k*k*prev_bound_sq < 32768**2*t.p**(2*(t.bases[prev]//d))
    t.close()
    print(f'M={n}  PARI exact norms={len(cases)}  mismatches=0',flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('M',type=int,nargs='*')
    ap.add_argument('--seed',type=int,default=26035)
    ap.add_argument('--raw-dir',type=Path)
    a = ap.parse_args()
    for n in a.M or PRIME:
        check_pari(n,a.seed,a.raw_dir / f't26-full-{n}.raw' if a.raw_dir else None)
