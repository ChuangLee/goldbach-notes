"""One edit on actual lower addresses. Keep all centered two-mark requests."""
from collections import Counter,defaultdict
from functools import lru_cache
import hashlib
import numpy as np

from mine import write
from verify import read
import balance
import pivotal
import terms
from menu_scale import bits,family,members,orbits
from tiles import sites,margins,PLAN as ORIGINAL


@lru_cache(None)
def classes(d):
    rows=read('scale-menu')[str(d)]['representatives']
    answer={}
    for v,g in zip(rows,orbits(d)):
        assert v['u']==g[0] and v['size']==len(g)
        for u in g:
            answer[u]=v
    assert len(answer)==1<<(1<<d)
    return answer


@lru_cache(None)
def answers(d,active):
    s=frozenset(members(active))
    return [int(any(p<=s for p in f)) for q,f in family(d).items() if q<=3]


def show_fill(d,q,active):
    atoms=dict(balance.catalogue(d)['atoms'])
    for k in (1,q):
        for seq in atoms[k]:
            if set(seq)<=active:
                assert balance.valid(d,seq*(q//k))
                return seq*(q//k)
    raise ValueError('no filling')


def request(d,xx,safe,upper):
    full=(1<<d)-1
    word={v:(v>>1)&full for v in xx}
    value=lambda s:{word[i] for i in s}
    u=bits(word.values())
    assert len(upper)==2 and word[upper[0]]^word[upper[1]]==full
    info=classes(d)[u]
    base=answers(d,bits(value(safe)))
    current=len(set(upper)-safe)
    releases=[]
    missing=[]
    if not base[0]:
        paths=[[i,j] for i in xx for j in xx if i<j and word[i]^word[j]==full]
        m=pivotal.Memory(paths)
        a=safe&m.atoms
        assert not m.truth(a) and current>0
        prices=m.prices(a)
        for v in upper:
            if v in safe:
                continue
            other=next(i for i in upper if i!=v)
            repeated=sorted(i for i in safe if word[i]==word[v])
            k=len(repeated)
            w=m.witness(a,a|{v})
            assert prices[v]==k==w['price'] and w['wins']==1
            z=(a-set(repeated))|{other}
            assert not m.truth(z) and m.truth(z|{v})
            assert not k or current==2
            releases.append([v,k])
        for v in xx:
            if v in m.atoms:
                continue
            assert word[v]^full not in word.values()
            after=answers(d,bits(value(safe^{v})))
            assert after[0]==base[0]
            for q in range(2,len(after)+1):
                if after[q-1]!=base[q-1]:
                    assert not info['one'] and v not in upper
                    missing.append([v,q,after[q-1]])
    return current,base,releases,missing,info


def witness(d,row,key):
    n,t,xx,initial,upper,count,base,releases,missing,rep=row
    safe=set(initial)
    word={v:(v>>1)%2**d for v in xx}
    out=dict(n=n,tile=t,d=d,x=xx,safe=initial,marks=upper,count=count,before=base,representative=rep)
    if key[0]=='depth':
        v,k=next(pair for pair in releases if pair[1]==key[1])
        repeated=sorted(i for i in safe if word[i]==word[v])
        other=next(i for i in upper if i!=v)
        out.update(pivot=v,word=word[v],twin_count=count-1,remove=repeated,insert=other,depth=k)
    elif key[0]=='missing':
        v,q,answer=next(a for a in missing if a[1]==key[1])
        good=safe^{v} if answer else safe
        seq=show_fill(d,q,{word[i] for i in good})
        physical=[min(i for i in good if word[i]==j) for j in seq]
        out.update(pivot=v,word=word[v],q=q,after=answer,fill=physical,twin_count=count)
    return out


class Audit:
    def __init__(self,d):
        self.d=d
        self.c=Counter()
        self.examples={}
        self.hist=Counter()
        self.ns=defaultdict(set)
        self.key=hashlib.sha256()

    def put(self,n,t,xx,safe,upper):
        current,base,depth,changes,info=request(self.d,xx,safe,upper)
        menu=info['menus']
        least=min(map(len,menu))
        before=min(len(x) for x in menu if set(x)<={1,2,3})
        key=[n,t,xx,sorted(safe),upper,current,base,depth,changes,info['u']]
        self.key.update((terms.code(key)+'\n').encode())
        self.c.update(requests=1,pairs=current,forced=int(not base[0]),unit=int(info['one']),
                      forced_pairs=len(depth),moves=len(changes))
        self.c['least_'+str(least)]+=1
        self.hist[tuple(base)]+=1
        tags=set()
        if before>least:
            tags.add(('reduced',before))
        for v,k in depth:
            self.c['paired_'+str(k)]+=1
            tags.add(('depth',k))
        for v,q,out in changes:
            self.c['toggles_'+str(q)]+=1
            self.c['to_'+str(q)+'_'+str(out)]+=1
            tags.add(('missing',q))
        for tag in sorted(tags):
            name=tag[0]+'_'+str(tag[1])
            self.c[name]+=1
            self.ns[name].add(n)
            if name not in self.examples:
                self.examples[name]=witness(self.d,key,tag)

    def finish(self):
        return dict(d=self.d,total=self.c,by_n={k:len(g) for k,g in self.ns.items()},
                    answers=sorted([list(v),k] for v,k in self.hist.items()),
                    sha256=self.key.hexdigest(),examples=self.examples)


def run(plan,control):
    assert plan['k']==ORIGINAL['k'] and plan['tile']==ORIGINAL['tile']
    buckets={d:Audit(d) for d in plan['d']}
    grid=[(1<<b)+e for b in plan['bases'] for e in plan['offsets']]
    counts=Counter()
    for n in grid:
        x,a,b,fixed=sites(n,control)
        assert not fixed
        tile=x//plan['tile']
        rows=int(tile[-1])+1
        sizes=np.bincount(tile)
        ends=np.cumsum(sizes)
        y=margins(tile,(x>>1)&15,b,rows,4)
        counts.update(grid=1,sites=len(x),tiles=int(sum(sizes>0)),pairs=int((a&b).sum()),
                      double=int((y[:,0]==2).sum()))
        for d,r in buckets.items():
            ok=(y[:,0]==2)&np.all(y[:,1:d+1]==1,axis=1)
            for t in np.nonzero(ok)[0]:
                take=slice(ends[t]-sizes[t],ends[t])
                xx=x[take]
                r.put(n,int(t),xx.tolist(),set(xx[~a[take]].tolist()),xx[b[take]].tolist())
    return dict(core=counts,dims={str(d):obj.finish() for d,obj in buckets.items()})


if __name__=='__main__':
    result={}
    for kind,flag in [('real',False),('rotation',True)]:
        row=run(read('erase-plan')['grid'],flag)
        print(kind,row['core'],flush=True)
        for d,o in row['dims'].items():
            print(d,o['total'],o['by_n'],o['answers'],flush=True)
        result[kind]=row
    write('erase',result)
