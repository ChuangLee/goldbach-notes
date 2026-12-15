"""Paired unseen panels. The small program accepts no upper assignment."""
from collections import Counter,defaultdict
from random import Random
import numpy as np

from boxes import emit,read
from panel import public,profile,pack,select,sample,measure,truth
import induce


def specs():
    g=read('learn-plan')['new']
    for b in g['bases']:
        for a in g['offsets']:
            x=(1<<b)+a
            rng=Random(x+g['seed'])
            u=2*rng.randint(1,x//4)
            v=2*rng.randint(1,256)
            for kind in g['types']:
                yield dict(x=x,k=g['k'],part=kind,shift=u if kind!='prime' else 0,
                           lower=v if kind=='both' else 0)


def encode(Y,P,x,m,word):
    _,nu,nl=word
    k=int(P.searchsorted(32))
    return dict(range=[x,5*x//4,2,0],minimum=m,upper=Y[:nu].tolist(),lower=P[k:k+nl].tolist())


def student(word,Y,P,x):
    data=encode(Y,P,x,32,word)
    pred=induce.predict(word,data)
    return pred,sample(*pred['range'],32,x)


def run():
    word=read('program')['program']
    stats=defaultdict(Counter)
    results=[]
    for i,s in enumerate(specs()):
        metric=stats[s['part']]
        Y,L,primes=public(s,False)
        P=np.flatnonzero(L)
        x=s['x']
        pred,order=student(word,Y,P,x)
        if i in (0,1,2):
            emit('new-'+str(i),encode(Y,P,x,32,word))
        taught,controls=select(profile(Y,L),primes)
        arms={k:controls[k] for k in ['uniform','CRT-zero']}
        arms.update(teacher=controls['learned'],student=order)
        # All decisions above have already been taken.
        labels=truth(s,Y)
        b=len(labels)
        assert np.isin(labels,Y).all()
        rows={}
        for name,seq in arms.items():
            _,r=measure(L,Y,b,seq)
            rows[name]=r
            metric['probes-'+name]+=min(32,r['paid'])
            metric['fail-'+name]+=int(r['paid']>32)
            metric['visits-'+name]+=min(32,r['paid'])*len(Y)
            metric['zeros']+=int(r['zero'] is not None)
        u,c=rows['uniform']['paid'],rows['student']['paid']
        metric.update(n=1,better=c<u,worse=c>u,same_program=pred['range']==taught['range'],
                      full_profile=29*(len(P)+len(Y)),full_search=sum(taught['cost'].values()),
                      short_profile=pred['cost']['histogram'],short_addresses=pred['cost']['addresses'],
                      short_search=pred['cost']['scores']+pred['cost']['trials'])
        results.append(dict(spec=s,proposed=pred,teacher=taught,answers=rows,
                            hidden=pack(labels),eligible=len(Y),count=b,support=pack(Y)))
        print(i,s['part'],x,pred['range'][2:],taught['range'][2:],[r['paid'] for r in rows.values()],flush=True)
    for k,r in stats.items():
        print(k,dict(r))
    emit('transfer',dict(program=word,stats=dict(stats),records=results))


if __name__=='__main__':
    run()
