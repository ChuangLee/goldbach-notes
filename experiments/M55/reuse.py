"""Pack rows with coprime values. Cost each by a certified minimum prime size."""
import json
from pathlib import Path
from math import gcd,prod
from model import odds, rows

BASE = Path(__file__).parent
PRIMES = odds(65535)


def lower(f):
    return next((p for p in PRIMES if f%p==0),65537)


def pack(items,y):
    product = 1
    chosen = []
    for b,x,a,f in sorted(items,reverse=True):
        if b>y and gcd(f,product)==1:
            product *= f
            chosen.append([x,a,b])
    return chosen


def cap(costs,B):
    temp = 1
    for i,c in enumerate(sorted(costs)):
        temp *= c
        if temp>B:
            return i
    return len(costs)


def value(w,x,a,s):
    return (3*w+s-x) if not a else (a*w+x)*((3-a)*w+s-x)


def anchor(w,R,s,y,v):
    assert w%2==0 and s in (0,2)
    data = []
    for _,a,x in rows(s,3*R):
        f = value(w,x,a,s)
        data.append((lower(f),x,a,f))
    chosen = pack(data,y)
    costs = [b for x,a,b in chosen]
    result = dict(W=str(w),R=R,s=s,y=y,residual=sum(b>y for b,x,a,f in data),pack=chosen,
                  k=len(chosen),product_bits=prod(costs).bit_length(),
                  same_max=cap(costs,w),either_max=cap(costs,w*(5*w+s)*(4*w+s)))
    if v:
        A = abs(v-w)
        D = A*(2*v+w+s)*(v+2*w+s)
        result['move'] = dict(W=str(v),old_rows_retained=sum(
            b>y and gcd(f,value(v,x,a,s))>1 for b,x,a,f in data),
            pack_retained=[[x,a] for x,a,b in chosen if gcd(value(w,x,a,s),value(v,x,a,s))>1],
            same_max=cap(costs,A),either_max=cap(costs,D))
    return result


def edge(sample):
    n = int(sample['N'])
    items = [(lower(n-x),x,0,n-x) for x in odds(sample['E']-1)]
    chosen = pack(items,17)
    costs = [b for x,a,b in chosen]
    return dict(N=str(n),E=sample['E'],k=len(chosen),pack=chosen,
                product_bits=prod(costs).bit_length(),keep_max=cap(costs,n))


def transport(ws):
    domain = [(x,a) for _,a,x in rows(2,7980)]
    wheel = prod(odds(31))
    F = [[value(w,x,a,2) for x,a in domain] for w in ws]
    indices = [i for i,f in enumerate(F[0]) if gcd(f,wheel)==1]
    residual = [[f[i] for i in indices] for f in F]
    arcs = []
    for i,w in enumerate(ws):
        j = (i+1)%len(ws)
        bank = prod(F[i])
        links = [[k for k,f in enumerate(residual[i]) if gcd(f,g)>1] for g in residual[j]]
        outside = [k for k,g in enumerate(residual[j]) if gcd(g,bank)==1]
        arcs.append(dict(old=str(3*w+2),new=str(3*ws[j]+2),adj=links,
                         same=sum(k in L for k,L in enumerate(links)),
                         edges=sum(map(len,links)),no_source=links.count([]),outside=outside))
    return dict(order='x,a sorted by 3x-2a then a',total=len(domain),
                residual=[domain[i] for i in indices],arcs=arcs)


def run():
    data = json.loads((BASE.parent/'M51/lift.json').read_text())
    chain = data['tries'][1:2]+data['chain']
    anchors = [anchor(int(row['W']),row['r']-1,0,17,int(nxt['W']) if nxt else None)
               for row,nxt in zip(chain,chain[1:]+[None])]
    samples = json.loads((BASE/'pairs.json').read_text())['samples']
    ws = [int(row['N'])//3 for row in samples if row['source']=='M55-block']
    anchors.extend(anchor(w,2660,2,31,v) for w,v in zip(ws,ws[1:]+ws[:1]))
    (BASE/'graph.json').write_text(json.dumps(transport(ws),separators=(',',':'))+'\n')
    edges = [edge(row) for row in samples]
    for obj in anchors+edges:
        print({k:v for k,v in obj.items() if k!='pack'})
    (BASE/'reuse.json').write_text(json.dumps(dict(joint=anchors,edge=edges),
                                             separators=(',',':'))+'\n')


if __name__=='__main__':
    run()
