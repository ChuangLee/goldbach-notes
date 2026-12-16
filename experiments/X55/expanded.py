"""合并同一行类下的列，按 SHARED.md 中更长的行数重算。"""
import itertools, math, random
from rectangles import sieve, primes, J_cost, cfg, H, segment, small_factors, singular, export
def experiment(N,ps):
    rng=random.Random(9277+N)
    low=N//4;flags=segment(low,N//3+1,ps)
    L=math.log(N)
    ell=math.log(L)
    z=L/ell
    WP=[p for p in ps if p<=z]
    W=math.prod(WP); phi=math.prod(p-1 for p in WP)
    P=W/(phi*L)
    D=math.prod((p-2)/(p-1) for p in WP if N%p)
    S=singular(N,ps)
    tail=S/(L*P*D)
    out={'N':N,'W':W,'P':P,'D':D,'剩余局部校正':tail,'矩形':[]}
    for c in cfg['相对行位置']:
        A=int(c*math.sqrt(N));V=2*N/(3*A)
        assert H*V<(H*A)**2 and ps[-1]>H*V
        r=int(math.log(V)/math.log(1/(1.1*P)))
        data={'A':A,'r':r,'公共列门槛':math.ceil(math.exp(.08*r)),
              'V乘P幂':V*P**r,'logV除以r加logP':math.log(V)/r+math.log(P)}
        blocks=[]
        for a in range(W):
            if math.gcd(a,W)>1:continue
            qs=[p for p in ps if A<=p<=H*A and p%W==a]
            bs=[p for p in ps if p>H*A and V<=p<=H*V and math.gcd(N-a*p,W)==1]
            assert all(p>A*H for p in bs)
            real=[];shift=[];independent=[]
            F=[int(flags[N-q*b-low]) for q in qs for b in bs]
            byclass={}
            for i,q in enumerate(qs):
                for j,b in enumerate(bs):
                    byclass.setdefault(b%W,[]).append(i*len(bs)+j)
            sh=F[:]
            for idx in byclass.values():
                for i,j in zip(idx,idx[1:]+idx[:1]):sh[i]=F[j]
            def encode(F):
                return [sum(F[i*len(bs)+j]<<j for j in range(len(bs))) for i in range(len(qs))]
            blocks.append((qs,bs,encode(F),encode(sh),encode([int(rng.random()<P) for _ in F])))
        assert len(blocks)==phi
        for pp,key in enumerate(['真实','同余轮换','独立']):
            nhit=good=untested=total=hits_removed=0
            highest=[];mtotal=0;edges=0
            for row in blocks:
                qs,bs=row[:2];masks=row[2+pp]
                mtotal+=len(qs)*len(bs)
                edges+=sum(bin(m).count('1') for m in masks)
                for ids in itertools.combinations(range(len(qs)),r):
                    total+=1
                    M=(1<<len(bs))-1
                    for i in ids:M&=masks[i]
                    selected=[qs[i] for i in ids]
                    j=J_cost(selected,z,ps)
                    obs=bin(M).count('1')
                    hits_removed+=obs>=data['公共列门槛']
                    if j>r/math.sqrt(ell):continue
                    good+=1
                    nhit+=obs>=data['公共列门槛']
                    if not highest or obs>highest[0]:
                        highest=[obs,selected,[b for j,b in enumerate(bs) if M>>j&1],j]
            data[key]={'边率除以P':edges/(P*mtotal),'余项校正后':edges/(tail*P*mtotal),
              '组合数':total,'过碰撞门':good,'有矩形':nhit,'删碰撞条件':hits_removed,
              '最大_列数行列碰撞':highest}
            if key=='真实' and highest:
                _,rows,cols,_=highest
                ar=[N-q*b for q in rows for b in cols]
                assert len(set(ar))==len(ar) and all(flags[p-low] for p in ar)
        assert data['真实']['边率除以P']==data['同余轮换']['边率除以P']
        out['矩形'].append(data)
    return out
if __name__=='__main__':
    ps=primes(100000)
    export('expanded.json',[experiment(N,ps) for N in cfg['矩形原例']+cfg['迁移']])
