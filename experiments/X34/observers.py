"""Frozen tests for synthesizing the whole alphabet of questions."""
from collections import Counter
from random import Random

from mine import write
from verify import read
from check_scale import mask,orbit,subsets,truth
from menu_scale import family
import observer
import observe
import pivotal
import terms
import unioncode
from test_observer import check_all


def grid(d,lookup):
    # Independent replay of every centered tile, including successes.
    from verify import sample
    plan=read('erase-plan')['grid']
    result={name:Counter() for name in ('real','rotation')}
    first={}
    for b in plan['bases']:
        for delta in plan['offsets']:
            n=(1<<b)+delta
            flags,x,rot=sample(n,plan['k'])
            for name,totals in result.items():
                public={}
                marked={}
                for v in x:
                    i=v//plan['tile']
                    w=v//2%(1<<d)
                    public[i]=public.get(i,0)|(1<<w)
                    if flags[n-(v if name=='real' else rot[v])]:
                        marked.setdefault(i,[]).append(w)
                for i,a in marked.items():
                    if len(a)==2 and a[0]+a[1]==(1<<d)-1:
                        u=public[i]
                        h,old,cost,rep=lookup[u]
                        totals[old,h,cost]+=1
                        if h<old:
                            first.setdefault(name,[n,i,u,rep,old,h,cost])
    expected=read('erase')
    ans={}
    for name,z in result.items():
        n=sum(z.values())
        assert n==expected[name]['dims'][str(d)]['total']['requests']
        ans[name]=dict(total=n,strict=sum(v for (old,h,k),v in z.items() if h<old),
                       first=first.get(name),rows=[[*k,v] for k,v in sorted(z.items())])
    return ans


def scale(d):
    classes=read('scale-menu')[str(d)]
    table=Counter()
    lookup={}
    cases={}
    digest=[]
    direct_states=0
    for r in classes['representatives']:
        u=r['u']
        rows={str(q):[p for p in g if not mask(p)&~u] for q,g in family(d).items() if q<=3}
        m=observer.Menu(rows)
        header=m.header()
        old=min(map(len,r['menus']))
        h=header['minimum']
        assert h<=old
        # Check every initial state of each orbit representative with independent fills.
        # Each output bit of the decoder queries its layer at a fixed extension.
        # Pre-evaluate the truth tables for those masked extensions.
        def compile_calls(plan,groups):
            return [[[[mask(g) for g in groups[k] if g<=set(kept)] for k,kept in clause]
                     for clause in row] for row in plan]
        def evaluate(program,v):
            return [all(any(all(v&g for g in probe) for probe in clause) for clause in row)
                    for row in program]
        decode=compile_calls(m.decode,m.layers)
        encode=compile_calls(m.encode,m.cuts)
        layers=[[mask(g) for g in layer] for layer in m.layers]
        for v in subsets(u):
            assert evaluate(decode,v)==[truth(d,int(i))[v] for i in m.names]
            assert evaluate(encode,v)==[all(v&h for h in layer) for layer in layers]
            direct_states+=1
        digest.append(m.program())
        cells=orbit(u,d)
        for s in cells:
            lookup[s]=(h,old,header['decode_reads'],u)
        table[old,h]+=len(cells)
        if h<old:
            cases.setdefault(str(old),dict(u=u,groups={k:[sorted(v) for v in a] for k,a in rows.items()},
                                           program=m.program(),best=r['menus']))
    assert len(lookup)==classes['summary']['alphabets']
    return dict(checked=direct_states,digest=terms.digest(digest),table=[[*k,v] for k,v in sorted(table.items())],
                examples=cases,observations=grid(d,lookup))


def test_book(menu,book,prev,rng):
    t=book.t
    samples=[]
    order=sorted(menu.atoms)
    for count in (0,1,4,13,31,45,67,110,126,133,134):
        a=frozenset(rng.sample(order,count))
        packet=book.pack(a)
        b=book.unpack(packet)
        assert b==menu.close(a,t)
        if isinstance(menu,pivotal.Memory):
            assert menu.truth(a)==menu.truth(b)
        else:
            assert menu.execute(menu.encode,menu.cuts,b)[0]==menu.evaluate(menu.layers,a)
            assert menu.execute(menu.decode,menu.layers,b)[0]==[any(p<=a for p in g) for g in menu.paths]
        x=rng.choice(order)
        assert book.step(packet,['add',x])==book.pack(a|{x})
        if prev:
            assert book.step(packet,['erase',x],prev)==prev.pack(a-{x})
        samples.append(packet)
    for rank in [0,1,book.size//2,book.size-2,book.size-1]:
        pkt=dict(t=t,key=book.key,bits=format(rank,'0'+str(book.width)+'b'))
        assert book.pack(book.unpack(pkt))==pkt
    return terms.digest(samples)


def test_research():
    r=read('revision')
    sha,data,*_=observe.snapshot(read('erase-plan')['base'])
    assert r['base']==sha
    root=pivotal.Memory(r['paths'])
    menu=observer.Menu(observer.branches(data))
    assert root.atoms==menu.atoms
    direct_cost=observer.direct(menu)
    for item in direct_cost['factors']:
        for yes,s in item['examples']:
            ans=observer.read_now(menu,direct_cost,frozenset(s))
            assert ans['answers']==dict(zip(menu.names,menu.evaluate(menu.cuts,set(s))))
            assert len(ans['reads'])==ans['bits']==ans['worst']
    result=dict(snapshot=sha,program=menu.program(),immediate=direct_cost)
    print('research',menu.header(),direct_cost['patterns'],direct_cost['bits'],direct_cost['worst'],flush=True)
    rng=Random(34007)
    for name,model in [('branches',menu),('root',root)]:
        prev=None
        levels=[]
        for t in range(len(root.atoms)+1):
            b=unioncode.Code(model,t)
            if name=='root':
                assert b.generators==r['sizes']['cuts']
                assert [t,b.size,b.width]==r['sizes']['levels'][t]
            sample=test_book(model,b,prev,rng)
            levels.append(dict(b.summary(),sample=sample))
            prev=b
            if b.size==1<<len(root.atoms):
                break
        print(name,len(levels),[x['bits'] for x in levels[:8]],flush=True)
        result[name]=levels
    return result


if __name__=='__main__':
    result=dict(exhaustive=check_all(),research=test_research(),scale={})
    print(result['exhaustive'],flush=True)
    for d in (3,4):
        v=scale(d)
        print(d,v['checked'],v['table'],[(name,r['total'],r['strict'],r['first']) for name,r in v['observations'].items()],flush=True)
        result['scale'][str(d)]=v
    write('observers',result)
