"""Independent checks for minima, CRT witnesses, factor budgets and graph edges."""
import sys
import json
from pathlib import Path
from math import gcd,prod

HERE = Path(__file__).parent
sys.path.insert(0,str(HERE.parent/'M51'))
from verify import prove,negative,table,trial

PS = table(65536)
P0 = {5:7,7:19,11:31,13:43,17:67,19:103,29:181,37:271,41:331,
      43:419,47:499,53:613}  # first missed prime from Math Discoveries, edition 5


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


def minima():
    data = read('pairs')
    samples = {}
    for d in data['samples']:
        n,e,j = int(d['N']),d['E'],d['J']
        assert n>20*max(j,e)>0 and n%2==0 and d['T']==min(3*e,j)
        for tag in ['edge','inner']:
            p,q = map(int,d[tag])
            assert p+q==n
            prove(p,data['pratt'])
            prove(q,data['pratt'])
            assert (p==e) if tag=='edge' else (abs(3*p-n)==j)
        for p in range(2,e):
            assert negative(p) or negative(n-p)
        for p in range((n-j)//3+1,(n+j-1)//3+1):
            assert negative(p) or negative(n-p)
        samples[n]=d
    assert len(samples)==len(data['samples'])==24
    assert [samples[n]['E'] for n in (2795935116574469638,3325581707333960528)]==[9629,9781]
    return samples


def compare(samples):
    history=read('history')
    vals=history['T_in_increasing_known_p']
    assert len(vals)==history['known']==1101
    assert all(int(c)==sum(t>=int(k) for t in vals) for k,c in history['counts_T_at_least'].items())
    assert sorted(vals,reverse=True)[:7]==[t for t,e,n in history['first_T_desc']]
    for t,e,n in history['first_T_desc']:
        assert (samples[int(n)]['T'],samples[int(n)]['E'])==(t,e)
    for scan in read('extend'):
        for i,N in scan['found']:
            n=int(N)
            assert n==3*(scan['base']+(scan['start']+i)*scan['period'])+scan['s']
            assert int(scan['lo'])<=n<int(scan['hi'])
            assert max(vals)<3*scan['R']<samples[n]['T']
            assert all((n-scan['s'])//3%q==v for q,v,e,j in scan['trace'])
    return max(vals),max(obj['T'] for obj in samples.values())


def addresses(s,T,mode):
    # Enumerate ordinary offsets, independently of the generator's divisibility test.
    for a in range(3):
        if (mode==1 and a) or (mode==2 and not a):
            continue
        for x in range(-3,T//3+6,2):
            t=3*x-a*s
            if 0<t<=T and (a or trial(x)):
                yield x,a


def f(w,s,x,a):
    n = 3*w+s
    p = a*w+x
    return n-p if not a else p*(n-p)


def cover():
    records={}
    for line in (HERE/'cover.txt').read_text().splitlines():
        y,s,mode,t,nodes,*ws = map(int,line.split())
        qs = [p for p in PS if 2<p<=y]
        assert len(qs)==len(ws) and nodes>=1
        H=prod(qs)
        w=2*sum(v*(H//q)*pow(2*H//q,-1,q) for q,v in zip(qs,ws))
        w+=2*H*(y+t+2)
        assert w%2==0 and all(w%q==v for q,v in zip(qs,ws))
        rows=list(addresses(s,t,mode))
        escaped=[3*x-a*s for x,a in rows if gcd(f(w,s,x,a),H)==1]
        assert escaped and min(escaped)==t
        if y<=17:
            # Try every even residue, without pruning by capacities.
            for b in range(0,2*H,2):
                assert any(gcd(f(b,s,x,a),H)==1 for x,a in rows)
        records[y,s,mode]=t
    assert len(records)==126
    for y in PS[2:16]:
        assert records[y,2,2]==records[y,-2,2]
        for s in (0,2,-2):
            assert records[y,s,0]<=min(records[y,s,1],records[y,s,2])
        if y in P0:
            assert max(records[y,s,1] for s in (0,2,-2))==3*P0[y]
    return len(records)


def verify_pack(row,domain,bounds):
    used=1
    prices=[]
    for x,a,b in row['pack']:
        g=domain[x,a]
        assert g>1 and gcd(g,used)==1 and 17<b<=65537
        used*=g
        for q in PS:
            if q>=b:
                break
            assert g%q
        prices.append(b)
    assert len(prices)==row['k'] and prod(prices).bit_length()==row['product_bits']
    prices.sort()
    for maximum,h in bounds:
        assert 0<=h<len(prices) and prod(prices[:h])<=maximum<prod(prices[:h+1])


def reuse(samples):
    data=read('reuse')
    for d in data['edge']:
        n=int(d['N'])
        assert samples[n]['E']==d['E']
        verify_pack(d,{(p,0):n-p for p in PS if 2<p<d['E']},[(n,d['keep_max'])])
    for d in data['joint']:
        s,w,y,R=d['s'],int(d['W']),d['y'],d['R']
        assert 3*R<samples[3*w+s]['T'] and s in (0,2)
        H=prod(p for p in PS if p<=y)
        D={(x,a):f(w,s,x,a) for x,a in addresses(s,3*R,0) if gcd(f(w,s,x,a),H)==1}
        assert len(D)==d['residual']
        bounds=[(w,d['same_max']),(w*(4*w+s)*(5*w+s),d['either_max'])]
        if 'move' in d:
            m=d['move']
            v=int(m['W'])
            assert 3*R<samples[3*v+s]['T'] and v!=w and (v-w)%H==0
            P=abs(v-w)*(2*v+w+s)*(v+2*w+s)
            bounds.extend([(abs(v-w),m['same_max']),(P,m['either_max'])])
            kept=set()
            for (x,a),g in D.items():
                h=gcd(g,f(v,s,x,a))
                if h>1:
                    kept.add((x,a))
                    assert gcd(h,P)>1
            assert len(kept)==m['old_rows_retained']
            assert [[x,a] for x,a,b in d['pack'] if (x,a) in kept]==m['pack_retained']
        verify_pack(d,D,bounds)
    return len(data['edge']),len(data['joint'])


def graph(samples):
    data,trace=read('graph'),read('search')
    block=trace['block'][-1]
    ns = [int(n) for k,n in block['found']]
    base,m,start=block['base'],block['period'],block['start']
    assert ns==list(map(int,(HERE/'block.txt').read_text().splitlines()[:3]))
    assert [int(n) for k,n in block['found']]==[3*(base+(start+k)*m)+2 for k,n in block['found']]
    assert m==prod(p for p in PS if p<=31) and 3*(base+start*m)+2==2305843363356679508
    assert all(2**61<=n<2795935116574469638 and samples[n]['T']>7980 for n in ns)
    rr=list(addresses(2,7980,0))
    assert len(rr)==data['total']==3044
    for i,arc in enumerate(data['arcs']):
        n,v=int(arc['old']),int(arc['new'])
        assert n==ns[i] and v==ns[(i+1)%3]
        small=sorted([[x,a] for x,a in rr if gcd(f(n//3,2,x,a),m)==1],
                     key=lambda z:3*z[0]-2*z[1])
        assert small==data['residual'] and len(small)==211
        F=[f(n//3,2,x,a) for x,a in small]
        G=[f(v//3,2,x,a) for x,a in small]
        old=prod(f(n//3,2,x,a) for x,a in rr)
        adj=[[j for j,z in enumerate(F) if gcd(z,g)>1] for g in G]
        assert adj==arc['adj'] and sum(map(len,adj))==arc['edges']
        assert sum(gcd(a,b)>1 for a,b in zip(F,G))==arc['same']
        assert sum(gcd(prod(F),b)==1 for b in G)==arc['no_source']
        assert [j for j,g in enumerate(G) if gcd(old,g)==1]==arc['outside']
    return [a['same'] for a in data['arcs']]


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions required')
    d=minima()
    print('minima',len(d),'T',compare(d),'packs',reuse(d),'shared',graph(d),'covers',cover())
