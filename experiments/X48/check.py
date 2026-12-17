"""Trial division independent of all four cutoffs, permutations and pair counts."""
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path
from audit import trial
import majority
import race


def verify(mbin,rbin,path):
    ns=[64,86,100,242,312,352,384,432,488,630,770,1280,1610,2246,5104,8128,8192,13566]
    facts=[trial(i) for i in range(max(ns)+1)]
    moved=double=0
    for n,obs,raw in zip(ns,majority.process(majority.read(mbin,ns)),race.run_cases(rbin,ns)):
        rr,detail=race.analyse(raw)
        assert obs['N']==rr['N']==n
        I=[x for x in range(n) if n<3*x<2*n]
        classes=defaultdict(list)
        for x in I:classes[x%210].append(x)
        nxt={x:y for c in classes.values() for x,y in zip(c,c[1:]+c[:1])}
        def label(x,u):
            if len(facts[x])==1:return 0
            return 1 if facts[x][0]**u.numerator>n**u.denominator else -1
        for us in majority.U:
            m=obs['obs'][us]
            v={x:label(x,Q(us)) for x in I}
            assert [list(v.values()).count(i) for i in (0,1)]==m['pop']
            def pair(z,rot=False):
                c=Counter((z[nxt[x]] if rot else z[x],z[n-x]) for x in I)
                return [c[i,j] for i in range(2) for j in range(2)]
            assert pair(v)==m['real'] and pair(v,True)==m['rotated']
            w=v.copy()
            singles=doubles=0
            for c in classes.values():
                edges=[[x for x in c if 2*x<n and v[x]==v[n-x]==i] for i in [0,1]]
                doubles+=min(len(edges[0]),len(edges[1])//2)
                for x,y in zip(*edges):
                    w[x],w[y]=w[y],w[x]
                    singles+=1
                assert Counter(w[x] for x in c)==Counter(v[x] for x in c)
            assert singles==m['moved'] and doubles==m['two_edge_budget']
            assert pair(w)==m['synthetic'] and all((v[x]<0)==(w[x]<0) for x in I)
            moved+=singles
            double+=doubles
            if sum(m['real']) and m['pop'][1]:
                h=sum(m['pop'])
                a=m['real'][-1]*h*h
                b=sum(m['real'])*m['pop'][1]**2
                assert m['tests']['real']['relative_ok']==(20*a>=19*b if us=='8' else 50*a>=47*b)
        for row,spec in zip(detail,race.SPECS):
            name,u,cut,j,_,_=spec
            top=Q(cut)
            z=rr['by_band'][name]
            tab=defaultdict(lambda:[0]*8)
            unit=[0,0]
            for x in I:
                f=facts[n-x]
                if len(f)!=1 and (len(f)!=2 or f[0]**u<=n or f[0]**top.denominator>n**top.numerator):
                    continue
                b=len(f)-1
                unit[b]+=1
                for shift,t in [(0,x),(4,nxt[x])]:
                    c=label(t,Q(j))
                    if c>=0:tab[x%210][shift+2*c+b]+=1
            assert unit==z['ordinary']
            assert row==[[r,*a] for r,a in sorted(tab.items())]
    mx=max(majority.batches()['large'])
    def load(name,field):
        return next(r for r in json.loads((path/(name+'.json')).read_text())[field] if r['N']==mx)
    m=load('majority','records')['obs']['8']
    z=load('race','rows')['by_band']['two']
    for i,j in [('real','pairs'),('rotated','rotated')]:
        assert m[i][::2]==z[j][::2]
    assert moved>=double
    return dict(evens=ns,majority_tables=4*len(ns),race_tables=3*len(ns),
                same_residue_swaps=moved,with_two_disjoint_RR=double,large_prime_column=mx)


if __name__=='__main__':
    print(json.dumps(verify(sys.argv[1],sys.argv[2],Path(sys.argv[3])),indent=2))
