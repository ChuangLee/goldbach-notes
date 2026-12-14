"""Replay the arithmetic from a Python sieve and exhaustive sorted multisets."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import groupby,combinations
import json
from check_scale import orbit,mask,truth
from verify import read,sums,sample,prime,save


def check(plan):
    stats={}
    sources=read('scale-menu')
    public={}
    for d in plan['d']:
        public[d]={}
        for r in sources[str(d)]['representatives']:
            for u in orbit(r['u'],d):
                public[d][u]=r
    index=read('erase')
    for mode in index:
        stats[mode]=dict(core=Counter(),dims={d:dict(c=Counter(),sha=sha256(),n=defaultdict(set),
                         hist=Counter(),verified=set()) for d in plan['d']})
    for b in plan['bases']:
        for offset in plan['offsets']:
            n=(1<<b)+offset
            isp,x,rot=sample(n,plan['k'])
            for t,loc in groupby(x,key=lambda i:i//plan['tile']):
                positions=list(loc)
                eligible={i for i in positions if not isp[i]}
                for mode,s in stats.items():
                    other=lambda i:n-(i if mode=='real' else rot[i])
                    marked=[i for i in positions if isp[other(i)]]
                    both=len(set(marked)-eligible)
                    s['core'].update(tiles=1,sites=len(positions),pairs=both,double=int(len(marked)==2))
                    if len(marked)!=2:
                        continue
                    for d,o in s['dims'].items():
                        w={i:i//2%(1<<d) for i in positions}
                        if sums([w[i] for i in marked],d)!=[2]+[1]*d:
                            continue
                        letters=lambda a:mask(w[i] for i in a)
                        answer=lambda a:[truth(d,j)[letters(a)] for j in range(1,d)]
                        possible=answer(eligible)
                        assert possible[0]==any(w[i]+w[j]==(1<<d)-1 for i,j in combinations(eligible,2))
                        info=public[d][letters(positions)]
                        menu=info['menus']
                        least=min(len(p) for p in menu)
                        old=min(len(p) for p in menu if all(q<=3 for q in p))
                        c=o['c']
                        c.update(requests=1,unit=int(info['one']),pairs=both,forced=1-possible[0])
                        c['least_'+str(least)]+=1
                        o['hist'][tuple(possible)]+=1
                        changes=[]
                        delays=[]
                        events=set()
                        if least<old:
                            events.add('reduced_'+str(old))
                        for v in positions:
                            opposite=[z for z in positions if w[z]+w[v]==(1<<d)-1]
                            if not opposite:
                                after=answer(eligible^{v})
                                assert after[0]==possible[0]
                                for q,(i,j) in enumerate(zip(possible,after),1):
                                    if i!=j:
                                        assert not info['one'] and v not in marked
                                        changes.append([v,q,j])
                                        c['toggles_'+str(q)]+=1
                                        c['to_'+str(q)+'_'+str(j)]+=1
                                        events.add('missing_'+str(q))
                            if not possible[0] and v in marked and v not in eligible:
                                # A minimal extension on the winning side needs at
                                # most one new address, the partner of the pivot.
                                def separated(k):
                                    for e in combinations(eligible,k):
                                        a=eligible-set(e)
                                        for z in opposite:
                                            if not truth(d,1)[letters(a|{z})] and truth(d,1)[letters(a|{v,z})]:
                                                return True
                                    return False
                                k=next(k for k in range(len(eligible)+1) if separated(k))
                                delays.append([v,k])
                                c['paired_'+str(k)]+=1
                                events.add('depth_'+str(k))
                                assert k==sum(w[i]==w[v] for i in eligible)
                        c.update(forced_pairs=len(delays),moves=len(changes))
                        key=[n,t,positions,sorted(eligible),marked,both,possible,delays,changes,info['u']]
                        o['sha'].update((json.dumps(key,separators=(',',':'))+'\n').encode())
                        for e in events:
                            c[e]+=1
                            o['n'][e].add(n)
                            if e in o['verified']:
                                continue
                            r=index[mode]['dims'][str(d)]['examples'][e]
                            assert all(r[k]==v for k,v in zip(['n','tile','x','safe','marks','count','before'],key))
                            assert all(prime(i)==isp[i] and prime(other(i))==isp[other(i)] for i in positions)
                            if e.startswith('depth_'):
                                assert [r['pivot'],r['depth']] in delays
                                assert len(r['remove'])==r['depth'] and r['insert'] in marked
                                restored=(eligible-set(r['remove']))|{r['insert']}
                                assert not answer(restored)[0] and answer(restored|{r['pivot']})[0]
                                assert len(set(marked)-(eligible|{r['pivot']}))==r['twin_count']==both-1
                            elif e.startswith('missing_'):
                                q=r['q']
                                assert [r['pivot'],q,r['after']] in changes
                                a=eligible^{r['pivot']} if r['after'] else eligible
                                assert set(r['fill'])<=a and max(Counter(r['fill']).values())<=q
                                assert sums([w[i] for i in r['fill']],d)==[2*q]+[q]*d
                                assert both==r['twin_count']
                            o['verified'].add(e)
    out={}
    for mode,group in stats.items():
        group['core']['grid']=len(plan['offsets'])*len(plan['bases'])
        assert dict(group['core'])==index[mode]['core']
        out[mode]={}
        for d,r in group['dims'].items():
            goal=index[mode]['dims'][str(d)]
            assert dict(r['c'])==goal['total']
            assert {k:len(v) for k,v in r['n'].items()}==goal['by_n']
            assert r['sha'].hexdigest()==goal['sha256']
            assert sorted([list(k),v] for k,v in r['hist'].items())==goal['answers']
            assert r['verified']==set(goal['examples'])
            out[mode][str(d)]=dict(sha256=r['sha'].hexdigest(),examples=len(r['verified']),
                                    moves=r['c']['moves'],prices=r['c']['forced_pairs'])
    return out


if __name__=='__main__':
    result=check(read('erase-plan')['grid'])
    save('erase-check',result)
    print(result)
