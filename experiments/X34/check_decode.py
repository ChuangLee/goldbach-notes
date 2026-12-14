"""Check worst depth without importing a search routine or its equivalence tables.

All possible extension tests, including duplicates, are retained as bit positions.
Minimal cuts come from maximal false rows by direct enumeration of balanced words.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations

from check_scale import mask,members,subsets,truth
from verify import read,sample,save


def targets(v):
    return tuple(truth(4,i)[v] for i in (1,2,3))


def paths(u):
    out=[set() for _ in range(3)]
    cuts=set()
    for v in subsets(u):
        for i in (1,2,3):
            bit=truth(4,i)
            if not bit[v] and all(bit[v|1<<j] for j in members(u-v)):
                cuts.add(u-v)
            if bit[v] and not any(bit[v^(1<<j)] for j in members(v)):
                out[i-1].add(v)
    height={}
    for c in sorted(cuts):
        sub=[x for x in cuts if x!=c and x&~c==0]
        union=0
        for x in sub:
            union|=x
        if union!=c:
            height[c]=1+max([height.get(x,0) for x in sub],default=0)
    assert set(height.values())=={1,2}
    return out,[{c for c in height if height[c]==i} for i in (1,2)]


def node_map(t,layers,u):
    if isinstance(t,dict):
        assert set(t)=={'1','2','3'} and all(type(v) is bool for v in t.values())
        return tuple(int(t[str(i)]) for i in (1,2,3))
    k,added,a,b=t
    assert type(k) is int and k in (0,1)
    m=mask(added)
    assert added==list(members(m)) and not m&~u
    return ([c for c in layers[k] if not c&m],node_map(a,layers,u),node_map(b,layers,u))


def apply(tree,s):
    n=0
    while type(tree[0]) is list:
        checks,no,yes=tree
        tree=yes if all(c&s for c in checks) else no
        n+=1
    return tree,n


def lower(r,groups,layers):
    # Each bit of every probe denotes one insertion on a fresh copy.
    # A probe fails at v iff at least one unhit cut avoids that insertion.
    xs=r['addresses']
    assert xs==list(members(mask(x for group in groups for s in group for x in members(s))))
    def expand(v):
        assert type(v) is int and 0<=v<1<<len(xs)
        return mask(xs[i] for i in members(v))
    size=1<<len(xs)
    possible=(1<<(size*2))-1
    column={}
    for i,layer in enumerate(layers):
        for c in layer:
            add=sum(1<<k for k,x in enumerate(xs) if c>>x&1==0)
            column[c]=sum(1<<v for v in subsets(add))<<(size*i)
    @lru_cache(None)
    def response(v):
        s=expand(v)
        out=0
        for c,bits in column.items():
            if not s&c:
                out|=bits
        return out
    @lru_cache(None)
    def change(p):
        assert sorted(p)==list(range(len(xs)))
        repl={x:xs[k] for x,k in zip(xs,p)}
        for g in [*groups,*layers]:
            assert {mask(repl[j] for j in members(s)) for s in g}==g
        return lambda v:mask(p[j] for j in members(v))
    cert=[]
    # Core representatives in local bit order, not the solver's row IDs.
    for instr,*args in r['lower']:
        if instr=='rename':
            j,p=args
            assert 0<=j<len(cert)
            depth,support,_=cert[j]
            move=change(tuple(p))
            rows={move(v) for v in support}
        elif instr=='all':
            assert args and all(0<=j<len(cert) for j in args)
            common=possible
            rows=set()
            for j in args:
                h,support,split=cert[j]
                common&=split
                rows.update(support)
            assert not common
            depth=1+min(cert[j][0] for j in args)
        else:
            rows=set(args)
            assert len(rows)==len(args)>1
            labels=[targets(expand(v)) for v in args]
            if instr=='labels':
                assert len(set(labels))==len(rows)
                depth=(len(rows)-1).bit_length()
            else:
                assert instr=='pack' and labels[0] not in labels[1:]
                used=0
                for v in args[1:]:
                    delta=response(v)^response(args[0])
                    assert delta and not used&delta
                    used|=delta
                depth=len(args)-1
        base=response(min(rows))
        split=0
        for v in rows:
            split|=base^response(v)
        cert.append((depth,rows,split))
    assert cert[-1][0]==r['worst']
    return len(cert[-1][1])

def classify(rows):
    summary=Counter()
    totals=Counter()
    hist=Counter()
    cases=[]
    catalog={}
    for row in rows:
        u=row['u']
        assert u not in catalog
        groups,layers=paths(u)
        tree=node_map(row['tree'],layers,u)
        labels=set()
        costs=Counter()
        for v in subsets(u):
            answer,cost=apply(tree,v)
            assert answer==targets(v)
            labels.add(answer)
            costs[cost]+=1
            totals['inputs']+=row['size']
            totals['raw']+=3*row['size']
            totals['fixed']+=row['fixed']*row['size']
            totals['adaptive']+=cost*row['size']
            totals['stop']+=row['size']*(3-2*answer[0])
            totals['extra']+=row['size']*(1 if answer[0] else 2+max(answer)+answer[2])
            hist[cost]+=row['size']
        assert len(labels)==5 and max(costs)==row['worst']
        assert sum(j*n for j,n in costs.items())==row['sum']
        core=lower(row,groups,layers)
        cases.append([u,row['worst'],core,len(row['lower'])])
        printed=[u,row['worst'],core,len(row['lower'])]
        print(*printed,flush=True)
        summary[row['worst']]+=row['size']
        # Independently construct the canonical inverse using ordered tuple
        # relabelings. The first map with the right public alphabet is paid once.
        count=0
        for image in permutations([1,2,4,8]):
            cols=[sum(image[i] for i in members(w)) for w in range(16)]
            # image here is input -> output. Invert the axis permutation for
            # the lexicographic order used to break ties.
            tag=tuple(image.index(1<<i) for i in range(4))
            for delta in range(16):
                v=mask(cols[w]^delta for w in members(u))
                if v not in catalog:
                    catalog[v]={}
                    count+=1
                record=catalog[v]
                if not record or (tag,delta)<record['tag']:
                    record.update(u=u,tree=tree,tag=(tag,delta),fixed=row['fixed'],
                                  back={x^delta:i for i,x in enumerate(cols)})
        assert count==row['size']
    fmt=lambda c:[list(r) for r in sorted(c.items())]
    assert len(catalog)==5384
    return catalog,cases,dict(totals=totals,worst=fmt(summary),costs=fmt(hist))


def grid(catalog,spec=None,old=None):
    if spec is None:
        spec=read('decode-plan')['grid']
    if old is None:
        old=read('decode-grid')
    out={}
    for name in ('real','rotation'):
        c=Counter()
        answers=[]
        hist=Counter()
        for b in spec['bases']:
            for k in spec['offsets']:
                n=2**b+k
                flag,x,rot=sample(n,spec['k'])
                part={}
                for v in x:
                    part.setdefault(v//spec['tile'],[]).append(v)
                c.update(inputs=1,sites=len(x),nonempty=len(part))
                for t,xs in part.items():
                    upper=[v for v in xs if flag[n-(v if name=='real' else rot[v])]]
                    if len(upper)!=2 or (sum(v//2%16 for v in upper)!=15):
                        continue
                    c['centered']+=1
                    public=mask(v//2%16 for v in xs)
                    if public not in catalog:
                        continue
                    item=catalog[public]
                    raw=mask(v//2%16 for v in xs if not flag[v])
                    safe=mask(item['back'][w] for w in members(raw))
                    answer,j=apply(item['tree'],safe)
                    assert answer==targets(raw)==targets(safe)
                    actual=sum(flag[v] for v in upper)
                    assert answer[0] or actual
                    answers.append([n,t,public,item['u'],safe,upper,actual,list(answer),j])
                    c.update(strict=1,pairs=actual,forced=1-answer[0],fixed=item['fixed'],raw=3,
                             stop=3-2*answer[0],extra=1 if answer[0] else 2+max(answer)+answer[2],adaptive=j)
                    hist[j]+=1
        assert answers==old[name]['records'] and c==old[name]['totals']
        assert [list(r) for r in sorted(hist.items())]==old[name]['costs']
        out[name]=c
    return out


if __name__=='__main__':
    record=read('decode')
    catalog,cases,summary=classify(record['cases'])
    assert summary==record['all']
    print(summary,flush=True)
    data=grid(catalog)
    print(data,flush=True)
    save('decode-check',dict(cases=cases,summary=summary,grid=data))
