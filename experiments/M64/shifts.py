"""Only the old positions are used when compiling masks into actual positive shifts."""
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/'M60'
sys.path.insert(0,str(OLD))
from words import indices, survivors, primes, passes

FIVE = [453,150,232,436,410]
SIX = [436,279,90,228,358,57]
CHAIN = [35,33,63,261,255,201,171,225,3]
OFF = [481,458,372,472,334]
WEIGHT = [1,-2,-1,1,1]


def members(mask):
    return [i for i in range(9) if mask>>i&1]


def realize(values, masks, stop=40000000, first=2):
    needed = set(masks)
    hits = {}
    sieve = [(p,pow(2,-1,p)) for p in primes(5000) if p!=2]
    block = 250000
    for start in range(first,stop+1,2*block):
        if not needed:
            break
        size = min(block,(stop-start)//2+1)
        alive = [survivors(start,size,-v,sieve) for v in values]
        # The old M60 sieve assumes all arguments exceed the sieve limit.
        # Here a short shift can make the argument equal to the sieving prime.
        for i,v in enumerate(values):
            if start+v<=5000:
                alive[i] |= sum(1<<((p-start-v)//2) for p,_ in sieve
                                if 0<=p-start-v<2*size and (p-start-v)%2==0)
        for mask in sorted(needed):
            ok = -1
            for i in members(mask):
                ok &= alive[i]
            for j in indices(ok):
                h = start+2*j
                if all((h+v in primes(17) if h+v<=17 else passes(h+v))==bool(mask>>i&1)
                       for i,v in enumerate(values)):
                    hits[mask] = h
                    needed.remove(mask)
                    break
    if needed:
        raise ValueError(f'not found by {stop}: {needed}')
    return [hits[m] for m in masks]


if __name__=='__main__':
    nums = json.loads((OLD/'words.json').read_text())['order']
    def table(values,masks):
        return dict(order=values,masks=masks,h=realize(values,masks))
    chain = table(CHAIN,FIVE+OFF)
    chain['backup'] = realize(CHAIN,FIVE,first=max(chain['h'])+2)
    print(json.dumps(dict(five=table(nums,FIVE),six=table(nums,SIX),chain=chain),separators=(',',':')))
