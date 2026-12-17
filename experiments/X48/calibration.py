"""Use the same S row, with a finite population correction frozen before twelve new N."""
from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict, Counter
from audit import trial
from bounds import above, below
from real import root, dec
from short import measure, apply
import json
import sys
import subprocess


def trial_swap(n):
    a=range(n//3+1,(2*n-1)//3+1)
    tags={}
    classes=defaultdict(list)
    for i in a:
        p=trial(i)
        tags[i]=0 if len(p)==1 else 1 if p[0]**3>n else 2 if p[0]**8>n else 3
        classes[i%210].append(i)
    w=tags.copy()
    moves=0
    for c in classes.values():
        pp,ss=([i for i in c if 2*i<n and tags[i]==tags[n-i]==t] for t in [0,2])
        for i,j in zip(pp,ss):
            w[i],w[j]=w[j],w[i]
            moves+=1
        assert Counter(w[i] for i in c)==Counter(tags[i] for i in c)
    assert all((tags[i]==3)==(w[i]==3) for i in a)
    table=[[0]*4 for _ in range(4)]
    for i in a:table[w[i]][w[n-i]]+=1
    return moves,table


def signed(tab,shift):
    p,h,s,_=map(sum,tab)
    sp,sh,ss,_=tab[2]
    raw=Q(sp-sh,sp+sh+ss)
    mean=Q(p-h,p+h+s)
    gap=raw-mean
    return {'difference':dec(gap),'compare':gap<=shift,'absolute':raw<=Q(1,11)}


def run(data,binary):
    a,b,h,d,r=(Q(data['certificate'][k]) for k in ['a','b','h','d_upper','d_lower'])
    # h has been rounded up to 9 places; use a lower endpoint for the largest theta.
    lo=h-Q(1,10**9)
    eps=Q(1,50)
    theta=(1-lo)/(1+lo+r)+eps
    gain=a-b*h-b*d*theta
    assert 0<theta<Q(1,11) and gain>0
    out={'asymptotic':dict(shift=str(eps),theta_upper=above(theta),G_HH_lower=below(gain))}
    old=data['cases'][len(data['checked']):]
    ns=[2**25+2*(877*i+643) for i in range(6)]+[q+v for q in [11**8,13**8,311**3] for v in [-1,1]]
    assert len(set(ns))==len(ns)==12 and set(ns).isdisjoint(r['N'] for r in data['cases'])
    test=data['checked']+ns
    raw=''.join(f'{n} {root(n,Q(1,8))} {root(n,Q(1,3))}\n' for n in test)
    rows=subprocess.run([binary,'swapS'],input=raw,text=True,capture_output=True,check=True).stdout.splitlines()
    new=[]
    for n,line in zip(test,rows):
        z,*v=map(int,line.split())
        assert n==z and len(v)==35
        m=[v[i:i+4] for i in range(0,32,4)]
        case=measure(n,m[:4],m[4:],*v[-3:-1])
        k=v[-1]
        w=[r[:] for r in m[:4]]
        for i in [0,2]:
            w[i][i]-=2*k
            w[i][2-i]+=2*k
            assert w[i][i]>=0 and sum(w[i][:3])==sum(m[i][:3])
        if n in data['checked']:
            assert (k,w)==trial_swap(n)
        else:
            case.update(SS_moves=k,SS_table=w)
            new.append(case)
    assert [r['N'] for r in new]==ns
    def sample(rows):
        stats={}
        def stat(pairs):
            pairs=list(pairs)
            return dict(passes=sum(r['compare'] for n,r in pairs),
                absolute=sum(r['absolute'] for n,r in pairs),
                min_gap=min((r['difference'],n) for n,r in pairs),
                max_gap=max((r['difference'],n) for n,r in pairs),
                first_failure=next((n for n,r in pairs if not r['compare']),None))
        for key in ['real','rot210']+(['SS_table'] if 'SS_table' in rows[0] else []):
            stats[key]=stat((r['N'],signed(r[key],eps)) for r in rows)
        def fixed(row):
            tmp=apply(row['real'],*row['moves'])
            assert signed(tmp,eps)==signed(row['real'],eps)
            return tmp[0][0]<=1
        stats['extended_clears']=[r['N'] for r in rows if fixed(r)]
        stats['size']=len(rows)
        if 'SS_table' in rows[0]:
            stats['SS_clears']=sum(r['SS_table'][0][0]<=1 for r in rows)
        return stats
    out.update(original=sample(old[:50]),fresh=sample(old[50:]),transfer=sample(new),trial=data['checked'],cases=new)
    # A post-hoc alternative from the independent reviewer. Keep the original counterexample.
    for shift in (eps,Q(1,40),Q(13,500)):
        cutoff=theta-eps+shift
        ok=a-b*h-b*d*cutoff
        assert ok>0
        all_rows=data['cases']+new
        def misses(k):
            return [r['N'] for r in all_rows if not signed(r[k],shift)['compare']]
        out.setdefault('including_small',[]).append(dict(shift=str(shift),theta_upper=above(cutoff),
                lower=below(ok),total=len(all_rows),real_miss=misses('real'),rotation_miss=misses('rot210')))
    return out


if __name__=='__main__':
    print(json.dumps(run(json.loads(Path(sys.argv[1]).read_text()),sys.argv[2]),separators=(',',':')))
