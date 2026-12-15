"""Independent raw matrix oracle for the inverse X40 problem.

Do not expand the naive matrix by matrix algorithm at n*k > 16. The raw
oracle indexes a bit vector by the entire binary matrix. It has no access to
any formula for exchanging rows and columns.
"""
from itertools import combinations, product
from math import comb
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1]/'x/kg'),str(HERE.parent/'X40')]
from panel import bits, plan
from discover import families


def design(n,k,types):
    """Yield a batch of questions, and the face coordinates they read.

    Each rule is a list of minimally accepted row masks, interpreted on
    k columns. A decoder entry [A,Y] asks if output mask Y is accepted.
    A is a candidate hidden face on the n rows.
    """
    if n<2 or k<2 or types not in ('two','free'):
        raise ValueError('n,k >= 2 and types = two or free')
    E, W = (1<<n)-1, (1<<k)-1
    def ask(blocks):
        rows = [(W,)]*n
        for group,cols in blocks:
            rule = tuple(sorted(W^(1<<j) for j in bits(cols)))
            for i in bits(group):
                rows[i] = rule
        return tuple(rows)
    if types=='two':
        if k<n:
            for A in range(1,E):
                if A.bit_count()<=k:
                    Z=(1<<A.bit_count())-1
                    yield ask([(A,Z)]), [(A,W^Z)]
        else:
            for A in range(1,1<<(n-1)):
                B=E^A
                yield ask([(A,A),(B,B)]),[(A,W^A),(B,W^B),(E,W^E)]
    else:
        for T in combinations(range(n),min(k,n)):
            decoder = []
            for Z in range(1,1<<len(T)):
                A=sum(1<<T[j] for j in bits(Z))
                decoder.append((A,W^Z))
            yield ask([(1<<i,1<<j) for j,i in enumerate(T)]),decoder


class Oracle:
    def __init__(self,n,k):
        self.size = 1<<(n*k)
        self.all = (1<<self.size)-1
        def bit(i):
            m=1<<i
            return self.all//((1<<(2*m))-1)*((1<<m)-1)<<m
        cell=[[bit(i*k+j) for j in range(k)] for i in range(n)]

        def apply(rule,v):
            out=0
            for witness in rule:
                term=self.all
                for i in bits(witness):
                    term &= v[i]
                out |= term
            return out

        self.tests = list(families(k))
        self.row = {rule:[apply(rule,v) for v in cell] for rule in self.tests}
        self.rules = list(families(n))
        self.col = {}
        for f in self.rules:
            # For each Y, bitmask of matrices whose successful columns
            # form a subset of Y. This encodes upward closure.
            valid=[self.all]
            for col in zip(*cell):
                fail=self.all^apply(f,col)
                valid=[x & fail for x in valid]+valid
            self.col[f] = valid
        self.apply = apply

    def ask(self,rows):
        v=[self.row[rule][i] for i,rule in enumerate(rows)]
        out={}
        for f in self.rules:
            premise=self.apply(f,v)
            out[f]=sum(1<<j for j,t in enumerate(self.col[f]) if t & premise)
        return out

    def binary_designs(self,n):
        for a in self.tests:
            yield (a,)*n
        for a,b in combinations(self.tests,2):
            for g in range(1,(1<<n)-1):
                yield tuple(a if g>>i&1 else b for i in range(n))


def run(n,k,exhaust=True):
    oracle=Oracle(n,k)
    faces=[a for a in range(1,1<<n) if a.bit_count()<=k]
    truth={f:sum(1<<a for a in faces if any(s&a==a for s in f)) for f in oracle.rules}
    counts={}
    for types in ('two','free'):
        seen={f:0 for f in oracle.rules}
        count,amount=0,0
        for rows,decoder in design(n,k,types):
            data=oracle.ask(rows)
            for f,v in data.items():
                for a,y in decoder:
                    assert (v>>y&1)==(truth[f]>>a&1), (rows,f,a,y,v)
                    seen[f] |= (v>>y&1)<<a
            amount+=len(decoder)
            count+=1
        assert truth==seen
        counts[types]=[count,amount]
    assert counts['two'][0]==(len(faces) if k<n else (1<<(n-1))-1)
    assert counts['free'][0]==comb(n,min(n,k))
    reply=dict(n=n,k=k,rules=len(truth),shadows=len(set(truth.values())),
               matrices=oracle.size,designs=counts)
    if exhaust:
        def mask_law(a):
            return tuple(v for v in range(1,1<<n) if v.bit_count()==a.bit_count())
        pairs = {a:(mask_law(a),tuple(x for x in mask_law(a) if x!=a))
                 for a in faces if a!=(1<<n)-1}
        hist=[0,0,0]
        covered=set()
        unique=set()
        for rows in oracle.binary_designs(n):
            data=oracle.ask(rows)
            vals={}
            for f,v in data.items():
                assert vals.setdefault(truth[f],v)==v
            hits = tuple(a for a,(u,v) in pairs.items() if data[u]!=data[v])
            assert len(hits)<=1+(k>=n)
            if len(hits)==2:
                assert hits[0]^hits[1]==(1<<n)-1
            unique.add(hits)
            covered.update(hits)
            hist[len(hits)]+=1
        assert covered==pairs.keys()
        reply.update(two_type_hist=hist,profiles=sum(hist),distinct_panels=len(unique))
    return reply


def original():
    """Held fixed: eight target addresses and the actual X42 programs."""
    import higher
    a=json.loads((HERE.parent/'X42/tables.json').read_text())
    b=json.loads((HERE.parent/'X42/matching.json').read_text())
    result=[]
    for m,n in zip(a,b,strict=True):
        f,g=m['two']['law'],n['law']
        item=higher.probe(f,g)
        # Enumerate all subsets without the hitting-set implementation.
        def smaller(s,h):
            return any(s.issubset(t) for t in h['minimal'])
        possible=[set(s) for k in range(9) for s in combinations(f['ports'],k)
                  if smaller(set(s),f)!=smaller(set(s),g)]
        assert possible and len(possible[0])==len(item['face'])
        assert item['answers']==[higher.evaluate(
                higher.substitute(h,item['rules'],'across'),item['test']) for h in (f,g)]
        result.append(dict(x=m['x'],probe=item))
    return result


def transfer():
    source=json.loads((HERE/'reviews/rare-transfer.json').read_text())
    w=source['worlds']
    tests=source['tests']
    warm=[[name,[a]*len(w),load] for name,a,load in source['warm']]
    groups={'warm':warm,'both':tests,
            'same':[v for v in tests if v[0].endswith('/33554954')]}
    for group in ('thin','wide'):
        groups[group]=[v for v in tests if v[0].startswith(group)]
    rec={k:plan(dict(worlds=w,tests=t,minimize_load=True)) for k,t in groups.items()}
    assert [rec[k]['classes'] for k in ('warm','thin','wide','both')]==[1,6,3,7]
    assert rec['both']['calls']==rec['same']['calls']==2
    assert rec['same']['load']==rec['both']['load']==12
    c=source['collision']
    for k in ['old','new']:
        rec[k]=plan(dict(worlds=c['worlds'],tests=c[k]))
    assert [rec[k]['classes'] for k in ('old','new')]==[1,2]
    return rec


if __name__=='__main__':
    out=dict(matrices=[],transfer=transfer(),X42=original())
    for n,k in [(2,2),(3,2),(3,3),(4,2),(4,3),(4,4)]:
        res=run(n,k,n*k<=12)
        print(res,flush=True)
        out['matrices'].append(res)
    path=HERE/'shadow.json'
    raw=json.dumps(out,separators=(',',':'))+'\n'
    if '--check' in sys.argv:
        assert raw==path.read_text()
    else:
        path.write_text(raw)
