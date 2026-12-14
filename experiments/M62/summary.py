"""Graph measurements and counterfactual controls using identical address sizes."""
import json
import numpy as np
from scan import HERE, H, layout, sieve
from cross import cuts, reports, FIRST, NS


def load(name):
    return json.loads((HERE/(name+'.json')).read_text())


def controls():
    p = sieve(NS[-1])
    out = []
    for n in NS:
        x = layout(n)
        l,r = p[x],p[n-x]
        key = np.zeros_like(x)
        for i in range(FIRST,FIRST+12):
            key = 2*key+p[x+i*H]
        for k in (9,10):
            for shift in (0,1):
                m,a,b = reports(key>>(10-k),k,l,np.roll(r,shift))
                _,loss = cuts(m,a,b)
                level = m.min(axis=(1,2))
                out.append(dict(N=n,k=k,rotate=shift,
                                floors=[int(loss[level>=t].sum()) for t in (0,1,2,4,8)]))
    return out


def run():
    scans = load('scan')
    trials = load('cross')
    clean = load('audit')['data']
    values = controls()
    out = dict(fixed=sum(s['masks']['1000*']['Q']>0 for s in scans),
               reduced=sum(s['masks']['1000*']['normal']>0 for s in scans),
               feasible=sum(s['raw_opt']>0 for s in clean),
               two=sum(s['frontier'][2]['maximum']>0 for s in scans),
               minimum=min(s['Zmin'] for s in clean))
    for k in (9,10):
        for key,shift in [('same',0),('rotated',1)]:
            v = [z['floors'] for z in values if z['k']==k and z['rotate']==shift]
            if not shift:
                assert [z[0] for z in v]==[s['rows'][k-5]['forced'] for s in trials]
            out[key+str(k)] = dict(hits=[sum(x>0 for x in t) for t in zip(*v)],
                                  forced=[sum(t) for t in zip(*v)])
    return dict(measure=out,minimum_cell=[0,1,2,4,8],controls=values)


if __name__=='__main__':
    print(json.dumps(run(),separators=(',',':')))
