"""Two disjoint reflected prime edges. Keep both one-sided measurements fixed."""
from collections import Counter,defaultdict
from itertools import chain
import json
from integer import sieve
from joint import HERE,case,digest


def switch(lp,raw,m):
    n=raw["N"]
    if not raw["complete"]:
        return dict(mod=m,complete=False,stage="base",why=raw["erase"]["losses"]+raw["add"]["losses"])
    low,stop=raw['bounds'][1],raw['bounds'][-1]
    base=list(map(set,raw['erase']['tables']))
    ps={p for p in range(2,stop) if lp[p]==p}
    cc=[t-ps for t in base]
    assert all(max(x//lp[x] for x in f)<low for f in cc)
    hp={p for p in ps if n-p in ps}
    assert hp.isdisjoint(base[0])
    block={x:i for i,(lo,hi) in enumerate(zip(raw['bounds'],raw['bounds'][1:]))
           if i for x in range(lo,hi) if x in ps}
    kinds=defaultdict(list)
    for p in sorted(hp):
        q=n-p
        if p<q:
            kinds[(block[p],block[q],p%m,q%m)].append((p,q))
    plus=set()
    minus=set()
    witness=[]
    for es in kinds.values():
        for (a,b),(c,d) in zip(es[0::2],es[1::2]):
            # These are exactly the endpoints missing in row 1.
            # Opposite assignments touch one endpoint on each edge.
            minus.update([a,d])
            plus.update([a,b])
            if len(witness)<2:
                witness.append([[a,b],[c,d]])
    want=Counter(block[p] for p in minus)
    assert Counter(block[p] for p in plus)==want
    pool=defaultdict(list)
    for p in sorted(ps-base[1]):
        if p>=low and p not in hp:
            pool[block[p]].append(p)
    short={k:v-len(pool[k]) for k,v in want.items() if v>len(pool[k])}
    if short:
        return dict(mod=m,complete=False,stage="quota",why=short)
    # Make the same preparatory exchange in each version, restoring cell totals.
    change=set(chain.from_iterable(pool[k][:v] for k,v in want.items()))
    def build(moved):
        b0=(base[0]-change)|moved
        b1=(base[1]-moved)|change
        t=[b0,b1,base[2]]
        assert all((x-ps)==u for x,u in zip(t,cc))
        assert all(len(x)==len(ps) for x in t)
        assert all(not ((x^y)-hp-change) for x,y in zip(t,base))
        assert min(moved|change,default=low)>=low
        assert all(sum(p in row for row in t)==2 for p in ps)
        assert all(sum(lo<=x<hi for x in u)==sum(lo<=x<hi for x in v)
                   for u,v in zip(base,t) for lo,hi in zip(raw["bounds"],raw["bounds"][1:]))
        mtx=[[sum(n-x in y for x in z) for y in t] for z in t]
        one=[[sum(n-x in f for x in z) for f in [ps]+cc] for z in t]
        assert [sum(row) for row in mtx]==[2*u[0]+sum(u[1:]) for u in one]
        local=Counter((block[p],p%m,sum((p in row)<<i for i,row in enumerate(t))) for p in hp)
        return mtx,one,local,digest(b0)
    z,one,local,dz=build(minus)
    y,two,other,dy=build(plus)
    assert one==two and local==other
    vec=[1,-1,0]
    assert z[0][0]==0 and y[0][0]==len(plus)
    assert all(y[i][j]-z[i][j]==len(plus)*v*w
               for i,v in enumerate(vec) for j,w in enumerate(vec))
    return dict(mod=m,complete=True,true_pairs=len(hp),moved=len(plus),diagonal=y,opposite=z,
                with_prime_and_c=one,both_row_sums=list(map(sum,z)),examples=witness,
                first_table_hashes=[dz,dy],cells=len(kinds),unpaired=len(hp)-2*len(plus))


def experiment():
    cfg=json.loads((HERE/"switch-plan.json").read_text())
    ids=cfg["seen"]+cfg["failed"]+cfg["fresh"]
    lp=sieve(max(ids))
    rows=[]
    for n in ids:
        raw=case(lp,n,3,*cfg["tau"],raw=True,spread=True)
        rows.append(dict(N=n,answers=[switch(lp,raw,m) for m in cfg["moduli"]]))
        del raw
    return rows


if __name__=="__main__":
    print(json.dumps(experiment(),separators=(",",":")))
