"""A sender with no private receiver information beyond activation.

All candidate codebooks and public adaptive orders are functions of the
physical addresses alone. An upper bit enters the action-only algorithm by
a single callback, and is audited after it returns.
"""
from collections import Counter
from itertools import combinations
import hashlib
import json
import subprocess
from time import process_time_ns

from twins import HERE,PLAN,W,choose,sites,write
import channel
import terms

SPEC=json.loads((HERE/'wire-plan.json').read_text())
assert PLAN['k']==SPEC['k'] and SPEC['tile']==W
CACHE=HERE.parents[1]/'x/kg/.cache'
MAX=23
CLOCK=Counter()
NAMES=('raw','flag','map')
BASE=1<<MAX


def families(words):
    """Each candidate = two affine planes through s and a point outside their span."""
    pool=sorted(set(words))
    planes=[set((x,y,z,t)) for x,y,z,t in combinations(pool,4) if x^y^z^t==0]
    found=set()
    count=0
    for a,b in combinations(planes,2):
        if len(a&b)!=1:
            continue
        s=next(iter(a&b))
        flat={s^x^y for x in a for y in b}
        core=a|b
        holes=[s^x^y for x in a-b for y in b-a]
        assert len(core)==7 and len(flat)==16 and len(holes)==9
        for z in pool:
            if z in flat:
                continue
            mask=sum(1<<(z^x) for x in holes)
            assert mask.bit_count()==9 and not mask&1
            found.add(mask)
            count+=1
    return count,sorted(found)


def edges(block,allowed):
    return tuple(sum(1<<j for j,y in enumerate(block) if allowed>>(x^y)&1) for x in block)


def codes(block):
    # An address difference may have several physical realizations.
    pairs=Counter(x^y for x,y in combinations(block,2))
    letters=sorted(pairs)
    w=[pairs[d] for d in letters]
    count,masks=families(block)
    assert masks
    union=0
    for m in masks:
        union|=m
    # Bytes keep each column for equality testing without giant JSON integers.
    flags=[bytes((m>>d)&1 for m in masks).hex() for d in letters]
    maps=[d if (union>>d)&1 else None for d in letters]
    msg={}
    # For action alone add the single row of all non-pair assignments.
    other=(1<<len(block))-sum(w)
    for name,labels,missing in [('raw',letters,None),('flag',flags,'00'*len(masks)),('map',maps,None)]:
        for mode,data,ws in [('pair',labels,w),('action',labels+[missing],w+[other])]:
            b=channel.book(data,ws)
            rep=b['representatives']
            assert all(data[i]==data[rep[c]] for i,c in enumerate(b['classes']))
            msg[mode+'.'+name]=b
    return dict(letters=letters,full=sum(w),count=count,masks=tuple(masks),
                public=edges(block,union),messages=msg)


def orders(graphs):
    source=HERE/'order.cpp'
    runner=CACHE/'X34-order'
    CACHE.mkdir(parents=True,exist_ok=True)
    subprocess.run(['c++','-std=c++17','-O3','-Wall','-Wextra',str(source),'-o',str(runner)],check=True)
    graphs=sorted(set(g for g in graphs if len(g)<=MAX))
    payload=''.join(' '.join(map(str,[len(g),*g]))+'\n' for g in graphs)
    import resource
    def cpu():
        usage=resource.getrusage(resource.RUSAGE_CHILDREN)
        return usage.ru_utime+usage.ru_stime
    begin=cpu()
    result=subprocess.run([str(runner)],input=payload,text=True,check=True,capture_output=True)
    CLOCK['cpp_seconds']+=cpu()-begin
    lines=result.stdout.splitlines()
    assert len(lines)==len(graphs)
    plans={}
    for row,g in zip(lines,graphs):
        v,*order=map(int,row.split())
        assert sorted(order)==list(range(len(g))) and 0<=v<=len(g)<<len(g)
        plans[g]=(v,order)
    return plans


def public_design():
    designs={}
    samples=[]
    t=process_time_ns()
    for p in SPEC['bases']:
        for h in SPEC['offsets']:
            n=(1<<p)+h
            x,l,r,_=sites(n,False)
            selection=list(choose(x,l))
            samples.append((n,x,l,r,selection))
            for _,a,b,*_ in selection:
                block=tuple(((x[a:b]>>1)&31).tolist())
                if block not in designs:
                    designs[block]=codes(block)
    CLOCK['addresses_select_and_codebooks_ns']+=process_time_ns()-t
    assert len({n for n,*_ in samples})==64
    return samples,designs


def read(g,bits,order=None,adapt=False):
    seen=set()
    def ask(i):
        assert i not in seen
        seen.add(i)
        return bits[i]
    pair,trace=channel.inspect(g,ask,order,adapt)
    assert len(seen)==len(trace)
    return pair,len(trace)


def communicate(c,plan,dx,mode,mask,raw_dx):
    """Receiver uses the representative and only its own column."""
    letters=plan['letters']
    target=(dx if dx is not None and mask>>dx&1 else None)
    lengths=[]
    for name in NAMES:
        symbol=raw_dx if name=='raw' else dx
        i=len(letters) if symbol is None else letters.index(symbol)
        key=mode+'.'+name
        book=plan['messages'][key]
        k=book['classes'][i]
        sent=book['codes'][k]
        rank=book['representatives'][book['codes'].index(sent)]
        y=(letters+[None])[rank]
        output=(y if y is not None and mask>>y&1 else None)
        if name=='raw':
            assert y==raw_dx and output==target
        elif name=='flag':
            assert (target is not None)==(output is not None)
        else:
            assert output==target
        c[key+'.width']+=book['fixed']
        c[key+'.prefix']+=len(sent)
        c[key+'.classes']+=len(book['codes'])
        c[key+'.load']+=book['loss']
        lengths.append(len(sent))
    return lengths


def trial(block,bits,mask,plan,plans,c,case,first):
    g=plan['public']
    n=len(g)
    assert mask in plan['masks']
    c.update(sites=n,activation=1,total_bits=n.bit_length(),templates=plan['count'],columns=len(plan['masks']),
             public_empty=int(not any(g)),public_edges=sum(v.bit_count() for v in g)//2)
    ordered,q=read(g,bits)
    threshold,t=read(g,bits,adapt=True)
    assert ordered==threshold
    c.update(ordered=q,threshold=t)
    opt=None
    if g in plans:
        value,order=plans[g]
        optimal,opt=read(g,bits,order,True)
        assert optimal==ordered
        c.update(optimal=opt,ordered_capped=q,fair_loss23=value<<(MAX-n),capped=1)
        c['optimal_win' if opt<q else 'optimal_tie' if opt==q else 'optimal_loss']+=1
        if opt>q:
            first.setdefault('fair_loses',case+[list(g),order,bits,q,opt])
    else:
        first.setdefault('large',case+[n])
    # Delivery for the action-only scan uses no unrevealed upper value.
    delivered=block[ordered[0]]^block[ordered[1]] if ordered else None
    every_pair=tuple(((1<<n)-1)^(1<<j) for j in range(n))
    direct,early=read(every_pair,bits)
    raw_dx=block[direct[0]]^block[direct[1]] if direct else None
    action=communicate(c,plan,delivered,'action',mask,raw_dx)
    # Only now read the truth for verification and the full-D experiment.
    probed=list(i for i,v in enumerate(bits) if v)
    dx=block[probed[0]]^block[probed[1]] if len(probed)==2 else None
    assert ordered==(probed if dx is not None and g[probed[0]]>>probed[1]&1 else [])
    assert delivered==dx or delivered is None
    assert raw_dx==dx
    private,p=read(edges(block,mask),bits)
    hit=dx is not None and bool(mask>>dx&1)
    assert bool(private)==hit and (not hit or private==ordered)
    third=probed[2]+1 if len(probed)>2 else n
    _,raw=read(edges(block,0xfffffffe),bits)
    assert p<=q<=raw<=early<=third<=n
    c.update(private=p,raw_nonzero=raw,any_two=early,third=third,positive=int(hit),
             public_positive=int(bool(ordered)),marked=len(probed))
    pair=None
    if dx is not None:
        pair=communicate(c,plan,dx,'pair',mask,dx)
        c.update(two=1,five=5,ways=plan['full'],zero=int(dx==0))
        if pair[2]>pair[0]:
            first.setdefault('prefix_loses',case+[dx,pair])
    first.setdefault('hit' if hit else 'miss',case+[list(block),mask,bits,delivered,dx])
    return [*case,dx,delivered,int(hit),third,early,raw,q,p,t,opt,pair,action]


def batch():
    samples,designs=public_design()
    print('public designs',len(designs),flush=True)
    plans=orders(z['public'] for z in designs.values())
    (CACHE/'X34-wire-plans.json').write_text(terms.code([[g,loss,path] for g,(loss,path) in plans.items()])+'\n')
    print('distinct public graphs',len(plans),flush=True)
    hist=Counter()
    for _,x,l,r,selection in samples:
        hist.update(b-a for i,a,b,*_ in selection)
    output=dict(plan=hashlib.sha256((HERE/'wire-plan.json').read_bytes()).hexdigest(),
                sizes=sorted(hist.items()),designs=len(designs),graphs=len(plans),fair_den=BASE)
    for name in ['real','rotation']:
        t=process_time_ns()
        first={}
        rows=[]
        total=Counter()
        for n,x,l,r,selection in samples:
            if name=='rotation':
                new,low,r,fixed=sites(n,True)
                assert (new==x).all() and (low==l).all() and not fixed
            c=Counter(tiles=len(set((x//W).tolist())),lower_sites=len(x),selected=len(selection))
            trials=[]
            for i,a,b,K,profile,codes_ in selection:
                block=tuple(((x[a:b]>>1)&31).tolist())
                mask=sum(1<<y for y in codes_)
                assert mask==sum(1<<y for y in set(range(32))-{v^u for u in K for v in K})
                bits=r[a:b].astype(int).tolist()
                v=trial(block,bits,mask,designs[block],plans,c,[n,i],first)
                if v[4]:
                    assert sum(l[a:b]&r[a:b])>=1
                trials.append(v)
            c.update(sums=int(c['positive']>0))
            rows.append([n,c['selected'],c['positive'],terms.digest(trials)])
            total.update(c)
        for method in NAMES:
            for mode in ['pair','action']:
                label=mode+'.'+method
                value=total[label+'.prefix']+(total['total_bits'] if mode=='pair' else 0)
                total[label+'.reply']=value
                total[label+'.activated']=value+total['activation']
                total[label+'.bitmap']=value+total['tiles']
        output[name]=dict(total=dict(total),first=first,runs=rows)
        print(name,dict(total),flush=True)
        CLOCK[name+'_scan_and_audit_ns']+=process_time_ns()-t
    return output


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    out=batch()
    write('wire',out)
    (CACHE/'X34-wire-cpu.json').write_text(json.dumps(CLOCK,sort_keys=True)+'\n')
