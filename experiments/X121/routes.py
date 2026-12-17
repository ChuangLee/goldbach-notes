"""Turn an antichain of required combinations into two monotone survivor counts.

    python3.11 -B experiments/X121/routes.py
    python3.11 -B x/kg think run term:root | python3.11 -B experiments/X121/routes.py -
    echo '{"routes":[["a","b"],["a","c","d"]]}' | python3.11 -B experiments/X121/routes.py -
"""
from collections import Counter
from itertools import product,combinations
from fractions import Fraction as Q
import hashlib,json,sys
from history import HERE,branches,survive


def pack(routes,old=False):
    names=sorted(set().union(*map(set,routes)))
    edges=[sorted(row) for row in routes]
    if not all(edges) or not names or any(len(set(row))!=len(row) for row in edges):
        raise ValueError("nonempty sets of distinct names are required")
    if any(set(i)<=set(j) or set(j)<=set(i) for i,j in combinations(edges,2)):
        raise ValueError("use only the distinct minimal sets")
    # An independent ring per set, an empty product for a singleton.
    b=0
    signs={v:[] for v in names}
    for e in edges:
        for i,x in enumerate(e):
            signs[x].append(([] if len(e)==1 else [b+i,b+(i+1)%len(e)],int(i==0)))
        if len(e)>1:
            b+=len(e)
    # The corrected guard is (x0-x1)(x2-x3). Its orientation is public.
    guard=((1,False),(2,False),(4,True),(8,True))
    paths=list(branches(0,len(names),4+2*b))
    tables=[Counter(),Counter()]
    for x,path in zip(names,paths):
        for cols,h in signs[x]:
            terms=[(0,0)] if old else [(5,0),(6,1),(9,1),(10,0)]
            for bit,opened in (guard+path if old else path):
                terms=[(t|bit,a^int(opened)) for t,a in terms]+(terms if opened else [])
            for j in cols:
                terms=[(t | (1<<(4+2*j+side)),a^side) for t,a in terms for side in range(2)]
            for row,a in terms:
                if not a:
                    tables[0][row]+=1
                if not (a^h):
                    tables[1][row]+=1
    return names,edges,signs,b,tables


def primed(tables,names,b,bits):
    active=10+sum(1<<(4+2*j+z) for j,z in enumerate(bits))
    traces=[[],[]]
    for i in range(len(names)):
        for r in range(2):
            traces[r].append(survive(tables[r],active))
        active|=1<<(4+2*b+i)
    assert all(sorted(row,reverse=True)==row for row in traces)
    return traces


def check(paths):
    names,edges,signs,b,tables=pack(paths)
    cards=4+2*b+len(names)-1
    assert sum(tables[0].values())==sum(tables[1].values())
    # Directly audit every column and every degree of a product.
    def profile(M):
        degrees=Counter()
        hits=Counter()
        for row,value in M.items():
            assert row.bit_length()<=cards and (row&15) in (5,6,9,10)
            degrees[row.bit_count()]+=value
            while row:
                bit=row&-row
                hits[bit.bit_length()-1]+=value
                row-=bit
        return sorted(degrees.items()),sorted(hits.items())
    hist=profile(tables[0])
    assert hist==profile(tables[1])
    def hashset(M):
        return hashlib.sha256(json.dumps(sorted(M.items())).encode()).hexdigest()
    sample=[]
    for j in range(3):
        bits=[((k+j)*j+k//3)%2 for k in range(b)]
        obs=primed(tables,names,b,bits)
        signals=[]
        for row in range(2):
            signals.append([sum((-1)**(row*h+sum(bits[k] for k in c)) for c,h in signs[v])
                            for v in names])
        bases=[[2*a-s for a,s in zip(c,z)] for c,z in zip(obs,signals)]
        assert bases[0]==bases[1]
        if sample:
            assert bases[0]==sample[0]["twice_baseline"]
        sample.append(dict(raw=obs,twice_baseline=bases[0]))
    # Read the support components back from the actual requested pair variables.
    parent={}
    def group(x):
        while parent[x]!=x:
            x=parent[x]
        return x
    for v in names:
        for a,h in signs[v]:
            if a:
                i,j=a
                parent.setdefault(i,i)
                parent.setdefault(j,j)
                parent[group(i)]=group(j)
    rings={}
    for v in names:
        for a,h in signs[v]:
            key=group(a[0]) if a else v
            rings.setdefault(key,[]).append((v,a,h))
    reports=[]
    for data in rings.values():
        affected=sorted(v for v,a,h in data)
        width=len(affected)
        assert sum(h for _,_,h in data)%2==1
        assert all(k==2 for k in Counter(i for _,pair,_ in data for i in pair).values())
        assert len(set(affected))==width
        # Uniform independent pair signs. Check all deletions without evaluating
        # the whole root at all 2**b inputs. Each component can be checked locally.
        if width<=9:
            cols=sorted(set(k for _,a,h in data for k in a))
            worlds=[Counter(),Counter()]
            for z in product((0,1),repeat=len(cols)):
                val=dict(zip(cols,z))
                for j in range(2):
                    worlds[j][tuple((j*h+sum(val[k] for k in pair))%2 for _,pair,h in data)]+=1
            assert not (worlds[0]&worlds[1])
            for i in range(width):
                def drop(M):
                    c=Counter()
                    for row,q in M.items():
                        c[row[:i]+row[i+1:]]+=q
                    return c
                assert drop(worlds[0])==drop(worlds[1])
        reports.append([affected,str(Q(2,2**width))])
    assert sorted(e for e,v in reports)==sorted(edges)
    # Independent end-to-end verification of the full distribution on small inputs.
    exhaust=None
    if b<=10 and len(names)<=10:
        freq=[Counter(),Counter()]
        for bits in product((0,1),repeat=b):
            for j,t in enumerate(primed(tables,names,b,bits)):
                freq[j][tuple(t)]+=1
        exhaustive=0
        for size in range(len(names)+1):
            for idx in combinations(range(len(names)),size):
                def read(M):
                    c=Counter()
                    for t,m in M.items():
                        c[tuple(t[i] for i in idx)]+=m
                    return c
                selected={names[i] for i in idx}
                assert (read(freq[0])!=read(freq[1]))==any(set(e)<=selected for e in edges)
                if sorted(selected) in edges:
                    def mean(M):
                        from math import prod
                        return Q(sum(cnt*prod(row[i] for i in idx) for row,cnt in M.items()),2**b)
                    assert mean(freq[0])-mean(freq[1])==Q(2,2**size)
                exhaustive+=1
        exhaust=exhaustive
    return dict(labels=names,views=len(names),groups=len(edges),separate_resets=sum(len(e)==1 for e in edges),
                by_size=dict(sorted(Counter(map(len,edges)).items())),pairs=b,cards=cards,rows=sum(tables[0].values()),
                degrees=hist[0],hashes=[hashset(M) for M in tables],emissions=signs,
                moments=reports,tested_deletions=sum(map(len,edges)) if max(map(len,edges))<=9 else None,
                example=sample[0],small_exhaustion=exhaust)


def old_guard(routes):
    names,_,_,b,T=pack(routes,old=True)
    d=[Counter(t.bit_count() for t in row.elements()) for row in T]
    n=4+2*b+len(names)-1
    singles=[sum(c for r,c in row.items() if r&(1<<j)) for j in range(n) for row in T]
    assert singles[0::2]==singles[1::2] and d[0]!=d[1]
    return dict(cards=n,rows=[sum(q.values()) for q in d],single_hits_equal=True,
                different_degrees=[dict(sorted(q.items())) for q in d])


def suite():
    r=json.loads((HERE/'routes.json').read_text())['routes']
    return dict(root=check(r),original_guard=old_guard(r),small=check([["a","b"],["a","c","d"]]),
                rewired=check([["a","c"],["a","b","d"]]))


if __name__=="__main__":
    if sys.argv[1:]:
        cfg=json.load(sys.stdin if sys.argv[1]=="-" else open(sys.argv[1]))
        result=check(cfg['routes'] if 'routes' in cfg else cfg['value'])
    else:
        result=suite()
    print(json.dumps(result,ensure_ascii=False,separators=(",",":")))
