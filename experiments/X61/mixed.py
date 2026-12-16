"""在同一个整数中心配出 Ω 奇偶总数相同的两张真表。"""
from cycle import *
def signs(record, scale=1):
    lab=record['labels']
    for cyc in permutations('12345678'[:record['k']]):
        primes=[lab[u] for u in cyc]
        yield math.prod(primes),primes,scale*(1 if len(cyc)%2 else -1)

def check(data,passed):
    quartet,*triples=data
    N,X=quartet['N'],quartet['X']
    assert len(triples)==4 and all(r['N']==N and r['X']==X for r in triples)
    for r in data:describe(r,passed)
    U=min(r['U'] for r in data)
    nums=[]
    prime=[]
    for i,r in enumerate(data):
        for n,p,s in signs(r,1 if i else -1):
            (prime if len(p)==1 else nums).append([n,p,s])
    assert len(set(n for n,p,s in prime+nums))==len(prime+nums)
    assert sum(s for n,p,s in prime)==2
    nums += [w for w in prime if w[-1]>0][:2]
    counts=Counter()
    mons=Counter()
    cuts=Counter()
    colors=Counter()
    for n,p,s in nums:
        assert all(x in passed for x in p+[N-n]) and 67*X<100*n<98*X
        assert n==math.prod(p) and len(set(p))==len(p)
        counts[s]+=1
        mons[len(p)]+=s
        colors[len(p)%2,s]+=1
        for j in range(len(p)+1):
            for u in itertools.combinations(p,j):
                cuts[math.prod(u)]+=s
    assert all(v==0 for d,v in cuts.items() if d<=U)
    assert mons=={1:2,2:-1,3:-2,4:1} and counts=={-1:18,1:18}
    assert all(colors[j,1]==colors[j,-1] for j in [0,1])
    first=min(d for d in cuts if cuts[d])
    # 保留每一个补数的素性与两表计数，错配实际地址。
    shifted=sum(n+(N-nums[(i+1)%len(nums)][0])==N for i,(n,p,s) in enumerate(nums))
    assert not shifted
    local=Counter()
    for n,p,s in nums:
        for j in range(len(p)+1):
            for w in itertools.combinations(p,j):
                d=math.prod(w)
                if d<=U:local[d,len(p)%2]+=s
    witness=min((d,x,v) for (d,x),v in local.items() if v)
    return dict(N=N,X=X,U=U,prime_gap=2,low=sum(d<=U for d in cuts),
                first_detection=[first,cuts[first]],coefficients=[mons[j] for j in range(1,5)],
                parity_each=[colors[j,1] for j in (0,1)],first_local=witness,
                first_local_opposite=local[witness[0],1-witness[1]],shifted_additive_hits=shifted,
                rows=nums)

def main():
    f=ROOT/'mixed.json'
    c=json.loads((ROOT/'pratt.json').read_text())
    base=json.loads((ROOT/'cycle.json').read_text())[0]
    if '--verify' in sys.argv:
        d=json.loads(f.read_text())
        c.update(d['extra_cert'])
        data=[base]+d['triples']
        assert d['test']==json.loads(json.dumps(check(data,prove(c))))
    else:
        data=[base]
        seen={n for n,p,s in signs(base)}
        for seed in range(1,100):
            r=find(3,seed)
            if not r:continue
            points={n for n,p,s in signs(r)}
            if points&seen:continue
            seen.update(points)
            data.append(r)
            if len(data)==5:break
        rng=random.Random(42)
        added={}
        for r in data[1:]:
            for n in sorted(describe(r)[1]):certificate(n,added,rng)
        added={n:r for n,r in sorted(added.items()) if str(n) not in c}
        c.update(added)
        d=dict(triples=data[1:],extra_cert=added,test=check(data,prove(c)))
        f.write_text(json.dumps(d,separators=(',',':'))+'\n')
    print({k:v for k,v in d['test'].items() if k!='rows'})
    print('seeds',[r['seed'] for r in data])
if __name__=='__main__':main()
