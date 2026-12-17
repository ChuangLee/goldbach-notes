"""Check the lower-address redistribution and change the number of upper cells."""
import json
from joint import HERE,case
from integer import sieve

def probe():
    plan=json.loads((HERE/"joint-plan.json").read_text())
    more=json.loads((HERE/"reroute.json").read_text())
    ns=plan["seen"]+plan["fresh"]+more["fresh"]
    d=3
    lp=sieve(max(ns))
    data=[]
    for n in ns:
        tests=[]
        for blocks in plan["hold"]:
            r=case(lp,n,d,*plan["tau"],blocks=blocks,spread=True)
            cells=r["cells"]
            need=sum(row[2][0] for row in cells)
            c=sum(row[1] for row in cells)
            avail=sum(r["nested_eligible"])
            assert avail<need<=c
            tests.append(dict(grid=blocks,delta=need-avail,filled=r["complete"],same=r["same_report"],
                cells=c,shared=avail,need=need,boost=r["add"]["pairs"],delete=r["erase"]["pairs"],
                first=(r["erase"]["losses"]+r["add"]["losses"]+[None])[0]))
        data.append(dict(N=n,pp=r["pp"],tests=tests))
    return data

if __name__=="__main__":
    print(json.dumps(probe(),separators=(",",":")))
