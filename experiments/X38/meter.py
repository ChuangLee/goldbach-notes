"""Process-time reading for the same compiled answers. Run 'meter.py --record' to replace it."""
from collections import Counter
import json
import platform
from statistics import median
import sys
from time import process_time_ns

import numpy as np

from boxes import read,HERE,emit
from panel import public,profile,sample,truth
from verify_panels import bits,run as check
from transfer import student
import congruent
import induce


def policy(name,word,Y,L,P,ps,x):
    h=5*x//4
    if name=='teacher':
        return sample(*congruent.solve(profile(Y,L))['range'],32,x)
    if name=='student':
        return student(word,Y,P,x)[1]
    d=1
    if name=='CRT-zero':
        for p in ps:
            if congruent.length(x,h,p*d,0)<32:
                break
            d*=p
    elif name=='uniform':
        d=2
    else:
        raise ValueError(name)
    return sample(x,h,d,0,32,x)


def certify(order,A,Z,x,b):
    for i,n in enumerate(order,1):
        A&=~(Z<<(n-x+1))
        if A.bit_count()<b:
            return i
    return 33


def timepass(transfer,j):
    times=Counter()
    times_by={}
    word=transfer['program']
    for r in transfer['records']:
        s=r['spec']
        x=s['x']
        t=process_time_ns()
        Y,L,ps=public(s,False)
        P=np.flatnonzero(L)
        mask=np.zeros(5*x//4-1-x//2,dtype=bool)
        mask[Y-x//2]=True
        A=bits(mask)
        Z=bits(L[::-1])
        # The count b is the same supplied observation for all arms.
        times['public']+=process_time_ns()-t
        arms=['teacher','CRT-zero','student','uniform']
        for name in arms[j:]+arms[:j]:
            start=process_time_ns()
            order=policy(name,word,Y,L,P,ps,x)
            mid=process_time_ns()
            end=certify(order,A,Z,x,r['count'])
            elapsed=process_time_ns()
            times['select-'+name]+=mid-start
            times['verify-'+name]+=elapsed-mid
            times[name]+=elapsed-start
            times_by.setdefault(s['part'],Counter())[name]+=elapsed-start
            assert order==r['answers'][name]['probes'] and end==r['answers'][name]['paid']
    return dict(total=times,groups=times_by)


def run():
    start=process_time_ns()
    examples=read('examples')
    full=read('panels')
    for (v,key),r in zip(examples,full['records']):
        _,_,_,obs=public(r['spec'])
        assert congruent.solve(obs)['range'][2:]==key
    target=process_time_ns()
    program=induce.learn(examples)
    finish=process_time_ns()
    assert program==read('program')
    results=read('transfer')
    runs=[timepass(results,j) for j in range(4)]
    t=process_time_ns()
    check()
    verify=process_time_ns()-t
    mids={k:round(median(q['total'][k] for q in runs)/1e6,3) for k in runs[0]['total']}
    print(mids,'train ms',(finish-target)/1e6,'targets ms',(target-start)/1e6)
    out=dict(python=platform.python_version(),numpy=np.__version__,machine=platform.machine(),
             process_ns=runs,teacher_public_ns=target-start,fit_ns=finish-target,
             full_independent_replay_ns=verify,median_ms=mids)
    if sys.argv[1:]==['--record']:
        emit('meter',out)


if __name__=='__main__':
    run()
