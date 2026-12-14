"""Two different actions, with the same menu of linear observations.
Run the deployed trees by calling one bit oracle at a time. Only afterwards
construct the complete address difference, its two sites and the true hit count.
"""
from collections import Counter
from contextlib import contextmanager
from itertools import combinations
from time import process_time_ns
import json
import hashlib
import numpy as np
from twins import HERE,W,choose,sites,write,spectrum,PLAN
import inquire
import atlas
import terms

P=json.loads((HERE/'ask-plan.json').read_text())
assert W==P['tile'] and P['k']==PLAN['k'] and P['bits']==[1,2,3,4,5]
FIELDS=('flag','map')
READ=inquire.binary(5)
CLOCK=Counter()
POLICIES=[]


@contextmanager
def timed(what):
    t=process_time_ns()
    yield
    CLOCK[what]+=process_time_ns()-t


def table(profile):
    s,o,r,p=profile
    axes=[r[0]^s,r[1]^s,p[0]^s,p[1]^s,o^s]
    return spectrum.transport([0]+axes,[0,1,2,4,8,16])


def target(y,which):
    yes=bool(y&16 and y&3 and y&12)
    return int(yes) if which=='flag' else (y if yes else None)


def ambient():
    with timed('uniform.compile'):
        model=inquire.Questions(READ)
        out={}
        for name in FIELDS:
            y=[target(a,name) for a in range(32)]
            t=model.compile(y)
            assert t['worst']==5 and t['loss']==(74 if name=='flag' else 86)
            assert len(inquire.fixed_parity(5,y,[1]*32))==5
            out[name]=t
    return out


def physical(images,lower_coords):
    # Neither true upper labels nor the difference are available to this step.
    ways=Counter(a^b for a,b in combinations(images,2))
    w=[ways[y] for y in range(32)]
    allowed={a^b for a,b in combinations(lower_coords,2)}
    assert {i for i in range(1,32) if i not in allowed}=={i for i in range(32) if target(i,'flag')}
    with timed('public.init'):
        q=inquire.Questions(READ)
    t={}
    for name in FIELDS:
        y=[int(bool(x and x not in allowed)) if name=='flag'
           else (x if x and x not in allowed else None) for x in range(32)]
        with timed(name+'.fixed.compile'):
            fixed=inquire.fixed_parity(5,y,w)
        with timed(name+'.adaptive.compile'):
            opt=q.compile(y,w)
        POLICIES.append(terms.digest({k:v for k,v in opt.items() if k!='subproblems'}))
        t[name]=dict(opt=opt,fixed=fixed,values=y)
    return w,t


def one(n,mode,base):
    x,l,b,stationary=sites(n,mode=='rotation')
    with timed('select'):
        selected=list(choose(x,l))
    c=Counter(tiles=int(len(np.unique(x//W))),selected=len(selected),fixed_points=stationary,
              total_bits=0,scan_sites=0,two=0,positive=0,all5=0,full_sites=0)
    trials=[]
    for i,a,z,K,profile,codes in selected:
        c.update(total_bits=(z-a).bit_length(),scan_sites=z-a)
        # Charge the total to every method.
        right=b[a:z].astype(int).tolist()
        if sum(right)!=2:
            continue
        c.update(two=1,all5=5,full_sites=z-a)
        block=((x[a:z]>>1)&31).tolist()
        with timed('axes'):
            tr=table(profile)
            images=[tr[v] for v in block]
            lower_coords=[tr[u] for u in K]
            assert sorted(tr[u] for u in codes)==[y for y in range(32) if target(y,'flag')]
            where=[[h for h,u in enumerate(images) if READ[u][j]] for j in range(31)]
        w,direct=physical(images,lower_coords)
        decisions={}
        trace=[]
        for f in FIELDS:
            record=direct[f]
            versions={'ambient':base[f]['tree'],'physical':record['opt']['tree']}
            def read(j):
                return sum(right[r] for r in where[j])%2
            for k,tree in versions.items():
                key=f+'.'+k
                with timed(key+'.eval'):
                    output,log=inquire.run(tree,read)
                c[key]+=len(log)
                c[key+'.sites']+=sum(len(where[j]) for j,v,price in log)
                decisions[key]=output
                trace.append([j+1 for j,v,price in log])
            fixed=record['fixed']
            c[f+'.fixed']+=len(fixed)
            c[f+'.fixed.sites']+=sum(len(where[h-1]) for h in fixed)
            trace.append(fixed)
            with timed(f+'.fixed.eval'):
                read_fixed=tuple(read(h-1) for h in fixed)
            # Model costs on all possible physical two-site assignments.
            c[f+'.optimal.loss']+=record['opt']['loss']
            c[f+'.optimal.mass']+=sum(w)
            record['observed']=read_fixed
        # Audit only. Reconstruct the true difference and all physically possible rivals.
        with timed('audit'):
            u,v=[j for j,d in enumerate(right) if d]
            dx=block[u]^block[v]
            y=images[u]^images[v]
            assert tr[dx]==y
            flag=bool(dx and all(s^t!=dx for s,t in combinations(K,2)))
            assert flag==bool(target(y,'flag'))
            if flag:
                c['positive']+=1
                assert (l[a+u] or l[a+v]) and spectrum.arrange(profile,dx)
            for f in FIELDS:
                record=direct[f]
                fixed_table={}
                price=prior=0
                for h,count in enumerate(w):
                    if count:
                        row=READ[h]
                        expected=record['values'][h]
                        brief=tuple(row[j-1] for j in record['fixed'])
                        assert fixed_table.setdefault(brief,expected)==expected
                        for k,m in [('ambient',base[f]),('physical',record['opt'])]:
                            ans,log=inquire.run(m['tree'],row.__getitem__)
                            assert ans==expected
                            if k=='physical':
                                price+=count*len(log)
                            else:
                                prior+=count*len(log)
                c[f+'.ambient.loss']+=prior
                assert price==record['opt']['loss']<=min(prior,len(record['fixed'])*sum(w))
                assert fixed_table[record['observed']]==record['values'][y]
                assert all(decisions[f+'.'+k]==record['values'][y] for k in ('ambient','physical'))
            c['audited_pairs']+=sum(w)
            trials.append([i,dx,int(flag),*trace])
    return dict(n=n,stats=dict(c),trials=trials,
                selection=hashlib.sha256(terms.code(selected).encode()).hexdigest())


def batch():
    base=ambient()
    results={}
    grid=[(1<<p)+a for p in P['bases'] for a in P['offsets']]
    assert len(set(grid))==64
    for mode in ('real','rotation'):
        scans=[]
        for j,n in enumerate(grid):
            scans.append(one(n,mode,base))
            if j%16==15:
                print(mode,j+1,sum(r['stats']['two'] for r in scans),flush=True)
        count=Counter()
        for r in scans:
            count.update(r['stats'])
        trials=[[r['n'],*v] for r in scans for v in r['trials']]
        first={k:next((r for r in trials if cond(r)),None) for k,cond in (
            ('positive',lambda r:r[3]),('flag.full',lambda r:len(r[4])==5),
            ('flag.shorter',lambda r:len(r[4])>len(r[5])),
            ('flag.longer',lambda r:len(r[4])<len(r[5])),
            ('map.shorter',lambda r:len(r[7])>len(r[8])),
            ('map.longer',lambda r:len(r[7])<len(r[8])))}
        print(mode,dict(count),flush=True)
        results[mode]=dict(total=dict(count),scans=scans,first=first)
    assert [r['selection'] for r in results['real']['scans']]==[r['selection'] for r in results['rotation']['scans']]
    return dict(results,uniform=base,plan=hashlib.sha256((HERE/'ask-plan.json').read_bytes()).hexdigest(),
                schema='N in scan, tile, raw dx, flag, flag.ambient, flag.physical, flag.fixed, map.ambient, map.physical, map.fixed')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('enable assertions')
    result=batch()
    write('ask',result)
    out=atlas.HOME/'.cache'
    out.mkdir(exist_ok=True)
    (out/'X34-plans.json').write_text(terms.code(POLICIES)+'\n')
    (out/'X34-ask-cpu.json').write_text(terms.code(CLOCK)+'\n')
    print('cpu ns',CLOCK)
