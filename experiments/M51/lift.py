"""Use the same inverse for the prime exceptions and then lift it to real N."""
from math import gcd, prod
from pathlib import Path
import json
from windows import first, prove


def lift():
    b = 3
    ps = [5,7,11,13,17]
    q = prod(ps)
    candidates = [t for t in range(q) if gcd(t,q)==1]
    layers = []
    for x in [1]+ps+[19]:
        # x=1, a=0 is not a split. For x prime only the opposite endpoint
        # can be hit when a=0. Both endpoints exceed 17 at a=1,2.
        candidates = [t for t in candidates if
                      (x==1 or gcd(t*x-b,q)>1) and
                      all(gcd((t*x+a)*(t*x+a-b),q)>1 for a in (1,2))]
        layers.append([x,len(candidates)])
        if x==17:
            t0, = candidates
    base,period = 6*pow(t0*6,-1,q),6*q
    tree = {}
    def sample(j0,step,count,improve=None):
        attempts = []
        for i in range(count):
            attempts.append(first(base+(j0+i*step)*period,b,1))
            if improve is not None and attempts[-1][0]>improve:
                break
        idx = max(range(len(attempts)),key=lambda i:attempts[i][0])
        r,_,a,x = attempts[idx]
        w = base+(j0+idx*step)*period
        prove(x,tree)
        prove(3*w-x,tree)
        return dict(start=j0,step=step,count=len(attempts),idx=idx,W=str(w),N=str(b*w),r=r,a=a,
                    pair=[str(x),str(b*w-x)])
    start = 2**47
    main = sample(start,1,4096)
    escaped = int(main['pair'][0])
    assert escaped==main['r']
    shift = -(base+period*start)*pow(period,-1,escaped)%escaped
    retry = sample(start+shift,escaped,4096)
    # Keep all forced factors and re-evaluate every previous row, including
    # the ones not controlled by the CRT. Stop on the first gap above 1000.
    cur,step,chain = main,1,[]
    while cur['r']<=1000 and len(chain)<5:
        if int(cur['pair'][0])!=cur['r']:
            break
        step *= cur['r']
        shift = -(base+period*start)*pow(period,-1,step)%step
        nxt = sample(start+shift,step,16384,cur['r'])
        if nxt['r']<=cur['r']:
            break
        chain.append(nxt)
        cur = nxt
    return dict(chain=chain,b=b,Q=q,layers=layers,t=t0,base=base,period=period,pratt=tree,
                tries=[sample(0,1,1),main,retry])


if __name__=='__main__':
    data = lift()
    print(data['layers'],data['tries'])
    Path(__file__).with_name('lift.json').write_text(json.dumps(data,indent=1)+'\n')
