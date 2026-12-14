"""One row per physical word. The verifier uses every projected histogram."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from hashlib import sha256
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def dump(v):
    return json.dumps(v,sort_keys=True,separators=(',',':'),ensure_ascii=False)


def digest(v):
    return sha256(dump(v).encode()).hexdigest()


def read(name):
    return json.loads((HERE/(name+'.json')).read_text())


class Model:
    def __init__(self,tag):
        panel = json.loads((ROOT/'x/kg/fibers'/('M64-'+tag+'.json')).read_text())
        assert len(panel['reads'])==16
        groups = defaultdict(list)
        for start,y,v in panel['rows']:
            a,b = v[0],v[15]
            assert v==[(a&(15-t))|(b&t) for t in range(16)] and y==(a&b).bit_count()
            groups[a,b].append(int(start))
        self.words = sorted(groups)
        self.ids = [sorted(groups[x]) for x in self.words]
        self.c = list(map(len,self.ids))
        self.g = [(x&y).bit_count() for x,y in self.words]
        self.n = len(self.words)
        self.A = [[int((x&u)==u and (y&v)==v) for x,y in self.words]
                  for u,v in product(range(16),repeat=2) if not u&v]
        self.columns = [[i for i,a in enumerate(col) if a] for col in zip(*self.A)]
        self.qt = [x%2+2*(y%2) for x,y in self.words]
        self.tag = tag
        self.cut = dict(real=28,rolled=42)[tag]
        self.sha = digest([self.words,self.ids,self.g])

    def residual(self,p):
        scale,*mult = p
        assert len(mult)==len(self.A) and scale>=1 and all(type(v)==int for v in p)
        return [g*scale-sum(mult[j] for j in col) for g,col in zip(self.g,self.columns)]

    def packet(self,p):
        return [p[0]]+list(map(abs,self.residual(p)))

    def mask(self,words):
        a = words[:]
        u = []
        for j in self.qt:
            u.append(a[j]&1)
            a[j] >>= 1
        assert not any(a)
        return u

    def validate(self,z):
        assert len(z)==self.n and all(type(v)==int and abs(v)<=c for v,c in zip(z,self.c))
        assert all(sum(t*v for t,v in zip(row,z))==0 for row in self.A)
        low = sum(max(i,0) for i in z)
        high = low+sum((c-abs(i))//2 for c,i in zip(self.c,z))
        return low, high, sum(g*i for g,i in zip(self.g,z))


def start(binary,model,mode,best,prices):
    import subprocess
    p = subprocess.Popen([str(binary),mode],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
    print(model.n,model.cut,file=p.stdin)
    for (x,y),m in zip(model.words,model.c):
        print(x,y,m,file=p.stdin)
    print(*best,len(prices),file=p.stdin)
    for price in prices:
        print(*model.packet(price),file=p.stdin)
    p.stdin.flush()
    return p
