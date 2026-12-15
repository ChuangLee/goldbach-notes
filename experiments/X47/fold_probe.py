"""A frozen continuation past the first squarefree eight-factor integer."""
from pathlib import Path
import sys
import json

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'X41'))
import folds
import blocks
import bits


def main():
    ns=json.loads((ROOT/'plan.json').read_text())['fold_targets']
    b,k,logs,checks=folds.build(max(ns))
    rows=[]
    for n in ns:
        lo=n//4+1
        stop=n-lo+1
        real=blocks.score(n,b,k,False)
        rolled=blocks.score(n,b,k,True)
        # Independently replay original finite identity and its own rotation.
        full=folds.measure(n,b,k,logs)
        row=dict(N=n,sites=stop-lo,eight_factor_sites=int((k[lo:stop]==8).sum()),
                 eight_factor_absolute_mass=float(abs(b[lo:stop][k[lo:stop]==8]).sum()/(stop-lo)),
                 real=real,rolled=rolled,
                 finite_audit=full['real'],
                 sign_floor=bits.sample(n,b,k)['sign'])
        assert abs(real['raw']-full['real']['restricted'])<1e-8
        assert abs(real['C']-full['real']['C'])<1e-8
        row['real_finite_margin']=real['grouped']-full['real']['threshold']
        # The two old scripts rotate in opposite directions: keep separate labels.
        row['controls']='blocks.py rotation is used for grouped; folds.py rotation unused here'
        rows.append(row)
        print('finished',n,file=sys.stderr,flush=True)
    print(json.dumps(dict(checks=checks,rows=rows),ensure_ascii=False,indent=2))


if __name__=='__main__':main()
