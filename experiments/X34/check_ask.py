"""Repeat the selection arithmetically, with independent grouping and coordinates.
Check the complete generated policies, including branches not taken in the run.
"""
from collections import Counter,defaultdict
from functools import reduce
from itertools import combinations
from operator import xor
from time import process_time_ns
import json
import hashlib

import numpy as np
from verify import read,save,sample,HERE
from mine import atlas,language as terms
import circuit
import inquire


def canonical(words):
    if len(words)!=8 or len(set(words))!=8:
        return
    z=[set(s) for s in combinations(sorted(words),4) if reduce(xor,s)==0]
    if len(z)!=2 or len(set.intersection(*z))!=1:
        return
    s,=set.intersection(*z)
    o,=set(words)-set.union(*z)
    basis=[a^s for row in z for a in sorted(row-{s})[:2]]+[o^s]
    loc={reduce(xor,(a for i,a in enumerate(basis) if k>>i&1),0):k for k in range(32)}
    assert len(loc)==32
    return loc


def recover(P,D):
    jobs={'real':[],'rotation':[]}
    grid=[(1<<p)+a for p in P['bases'] for a in P['offsets']]
    for j,n in enumerate(grid):
        isp,xx,rot=sample(n,P['k'])
        blocks=defaultdict(list)
        for x in xx:
            blocks[x//P['tile']].append(x)
        public=[]
        for i,sites in blocks.items():
            free=[x//2%32 for x in sites if not isp[x]]
            m=canonical(free)
            if m:
                public.append((i,sites,free,m))
        for mode in jobs:
            scan=D[mode]['scans'][j]
            assert scan['n']==n and scan['stats']['selected']==len(public)
            assert scan['stats']['total_bits']==sum(len(s).bit_length() for i,s,f,m in public)
            trials=[]
            for i,sites,free,m in public:
                selected=[x//2%32 for x in sites if isp[n-(rot[x] if mode=='rotation' else x)]]
                if len(selected)!=2:
                    continue
                dx=reduce(xor,selected)
                diff={a^b for a,b in combinations(free,2)}
                f={m[y] for y in range(1,32) if y not in diff}
                assert len(f)==9
                assert all(bool(y&3 and y&12 and y&16)==(y in f) for y in range(32))
                ws=Counter(m[(a//2^b//2)%32] for a,b in combinations(sites,2))
                w=[ws[y] for y in range(32)]
                recorded=scan['trials'][len(trials)]
                assert recorded[:3]==[i,dx,int(m[dx] in f)]
                trials.append(i)
                for pos in (0,1):
                    y=[(v if v in f else None) if pos else int(v in f) for v in range(32)]
                    jobs[mode].append((dict(weights=w,labels=y),m[dx],recorded[4+pos*3]))
            assert len(trials)==len(scan['trials'])
    return jobs


def check():
    plan,r=read('ask-plan'),read('ask')
    assert hashlib.sha256((HERE/'ask-plan.json').read_bytes()).hexdigest()==r['plan']
    by=recover(plan,r)
    jobs=by['real']+by['rotation']
    requests=[s for s,x,t in jobs]
    folder=atlas.HOME/'.cache'
    source=folder/'X34-plans.json'
    plans=json.loads(source.read_text())
    assert len(plans)==len(jobs)
    rows=[[bin(v&h).count('1')%2 for h in range(1,32)] for v in range(32)]
    start=process_time_ns()
    model=circuit.Circuit(rows)
    built=process_time_ns()
    answers=model.batch(requests)
    end=process_time_ns()
    assert [terms.digest(x) for x in answers]==plans
    for a,(s,x,trace) in zip(answers,jobs):
        out,t=inquire.run(a['tree'],rows[x].__getitem__)
        assert out==s['labels'][x] and [j+1 for j,b,c in t]==trace
    # A standalone pair of actions for the term interpreter, not the full table of answers.
    save('menu',dict(rows=rows,instances=requests[:2]))
    summary=dict(states=len(model.gates),gates=model.edges,policies=len(answers),sha256=terms.digest(plans),
                 evaluated={k:len(v) for k,v in by.items()},mismatches=0)
    save('reuse',summary)
    timing=dict(compile_ns=built-start,eval_ns=end-built,total_ns=end-start)
    (folder/'X34-circuit-cpu.json').write_text(terms.code(timing)+'\n')
    print(summary,timing)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    check()
