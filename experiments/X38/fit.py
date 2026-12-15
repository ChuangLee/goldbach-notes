"""Freeze a learned change of representation before evaluating its transfer."""
from boxes import read,emit
from panel import public,select
import induce
import numpy as np


def packet(Y,lower,x,nu=512,nl=512):
    # Support arrays are public sorted input. No hidden assignment supplied.
    primes=np.flatnonzero(lower)
    begin=int(primes.searchsorted(32))
    return dict(range=[x,5*x//4,2,0],minimum=32,upper=Y[:nu].tolist(),
                lower=primes[begin:begin+nl].tolist())


def run():
    examples=[]
    for r in read('panels')['records']:
        spec=r['spec']
        Y,lower,primes,obs=public(spec)
        guess,arms=select(obs,primes)
        assert guess==r['proposed']
        examples.append([packet(Y,lower,spec['x']),guess['range'][2:]])
    emit('examples',examples)
    result=induce.learn(examples)
    print(result)
    emit('program',result)


if __name__=='__main__':
    run()
