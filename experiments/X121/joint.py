"""A pair of fully specified, finite prime-mask schedules, not a random model."""
from pathlib import Path
from collections import Counter
import json,sys,hashlib
from integer import sieve

HERE=Path(__file__).resolve().parent


def digest(xs):
    return hashlib.sha256(",".join(map(str,sorted(xs))).encode()).hexdigest()[:20]


def case(lp,n,d,a,b,blocks=4,raw=False,spread=False):
    left=(n+2)//3
    end=n-left
    boundaries=[2]+[left+(end+1-left)*j//blocks for j in range(blocks+1)]
    ps={p for p in range(2,end+1) if lp[p]==p}
    cs={x for x in range(2,end+1) if lp[x]!=x and lp[x]**b>=x**a}
    assert all(x//lp[x] in ps for x in cs)
    pp={p for p in ps if n-p in ps}
    cc={x for x in cs if n-x in cs}
    safe={x for x in cs if n-x not in ps and (n-x not in cs or x<n-x)}
    pools=[]
    shared=set()
    summaries=[]
    for lo,hi in zip(boundaries,boundaries[1:]):
        p=[x for x in range(lo,hi) if x in ps]
        c=[x for x in range(lo,hi) if x in cs]
        sizes=[len(p[j::d]) for j in range(d)]
        hit=[x for x in p if x in pp]
        other=[x for x in p if x not in pp]
        gains=[x for x in c if x in cc]
        clear=[x for x in c if x in safe]
        pools.append((p,c,sizes,hit,other,gains,clear))
        shared.update(p[::d] if spread and lo==2 else p[:sizes[0]])
        summaries.append([len(p),len(c),sizes,len(hit),len(gains),len(clear)])
    # Control: nest the omitted sets at the same addresses. The largest one
    # is the union. All counts of individual missing bits in each cell survive.
    nested=[sum(lp[x] in shared and x//lp[x] in shared for x in c) for _,c,*_ in pools]
    def variant(sign):
        omitted=[set() for _ in range(d)]
        added=[set() for _ in range(d)]
        losses=[]
        for i,(p,c,sizes,hit,other,gains,clear) in enumerate(pools):
            order=hit+other if sign=="erase" else other+hit
            if spread and not i:
                order=[x for j in range(d) for x in p[j::d]]
            offset=0
            for j,s in enumerate(sizes):
                omitted[j].update(order[offset:offset+s])
                offset+=s
                if j or not i:
                    candidates=c
                elif sign=="erase":
                    candidates=clear
                else:
                    candidates=gains+[x for x in c if x not in cc]
                chosen=candidates[:s]
                added[j].update(chosen)
                if len(chosen)<s:
                    losses.append([i,j,"supply",s-len(chosen)])
            if i:
                if sign=="erase" and len(hit)>sizes[0]:
                    losses.append([i,0,"forced",len(hit)-sizes[0]])
                if sign=="add" and len(other)<sizes[0]:
                    losses.append([i,0,"keep",sizes[0]-len(other)])
                if sign=="add" and len(gains)>sizes[0]:
                    losses.append([i,0,"plant",len(gains)-sizes[0]])
        assert set.union(*omitted)==ps and sum(map(len,omitted))==len(ps)
        tables=[(ps-m)|e for m,e in zip(omitted,added)]
        common=set.intersection(*tables)
        # Both factors must each have at least one absent label.
        bad=sum(lp[x] in common or x//lp[x] in common for e in added for x in e)
        assert bad==0
        hits=sum(n-x in tables[0] for x in tables[0])
        mixed=sum(n-x in ps for x in tables[0])
        if not losses:
            if sign=="erase":
                assert hits==mixed==0
            else:
                assert hits>=len(pp)+len(cc)
        report=[]
        for lo,hi in zip(boundaries,boundaries[1:]):
            # Marginal counts only. In particular this does not assume
            # equality of the labels of each prime between the variants.
            mask_counts=Counter()
            for x in range(lo,hi):
                if lp[x]==x:
                    mask_counts[sum((x in m)<<j for j,m in enumerate(omitted))]+=1
            report.append([dict(sorted(mask_counts.items())),
                           [sum(x in t for x in range(lo,hi)) for t in tables],
                           [sum(x in e for x in range(lo,hi)) for e in added]])
        result=dict(pairs=hits,with_P=mixed,violations=bad,
                    losses=losses,table_hashes=[digest(t) for t in tables])
        if raw:
            result.update(tables=[sorted(t) for t in tables],report=report)
        return result,report
    u,ru=variant("add")
    v,rv=variant("erase")
    if not u["losses"] and not v["losses"]:
        assert ru==rv
        assert all(x[1]==[s[0]]*d for x,s in zip(ru,summaries))
    return dict(N=n,d=d,tau=[a,b],bounds=boundaries,cells=summaries,
                pp=len(pp),cc=len(cc),nested_eligible=nested,add=u,erase=v,
                same_report=ru==rv,complete=not u["losses"] and not v["losses"])


def run(plan):
    lp=sieve(max(plan["seen"]+plan["fresh"]))
    return [case(lp,n,d,*plan["tau"]) for n in plan["seen"]+plan["fresh"] for d in plan["d"]]


if __name__=="__main__":
    plan=json.loads((HERE/"joint-plan.json").read_text())
    if sys.argv[1:]:
        n,d=map(int,sys.argv[1:3])
        out=case(sieve(n),n,d,*plan["tau"],raw=True,spread="--spread" in sys.argv)
    else:
        out=run(plan)
    print(json.dumps(out,ensure_ascii=False,separators=(",",":")))
