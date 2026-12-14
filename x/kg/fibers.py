"""Finite labeled examples. Check separation, exhibit collisions and minimize extra reads.
Panel files are plain JSON. A graph query never runs experiment code.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import log2
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]


def validate(p):
    for k in ('id','title','scope','target'):
        if not isinstance(p.get(k),str) or not p[k].strip():
            raise ValueError('missing panel '+k)
    for k in ('reads','refs'):
        a = p[k]
        if (not isinstance(a,list) or not a or not all(isinstance(s,str) and s.strip() for s in a)
                or len(a)!=len(set(a))):
            raise ValueError('duplicate or empty '+k)
    if not isinstance(p['rows'],list) or not p['rows']:
        raise ValueError('empty panel')
    names = set()
    for name,y,x in p['rows']:
        if not isinstance(name,str) or not name or name in names:
            raise ValueError('empty or repeated sample')
        names.add(name)
        if (not isinstance(x,list) or len(x)!=len(p['reads']) or
                not all(type(a) is int for a in [y]+x)):
            raise ValueError('expected integer label and integer vector')
    if 'contrast' in p:
        arms = p['contrast']
        if (not isinstance(arms,list) or len(arms)!=2 or
                not all(isinstance(g,list) and g and all(isinstance(x,str) and x in names for x in g)
                        for g in arms) or len(arms[0])!=len(arms[1])):
            raise ValueError('contrast needs two nonempty equal-size lists of sample ids')
    if not isinstance(p.get('sources'),dict) or not p['sources']:
        raise ValueError('missing panel sources')


def check_sources(p,root=ROOT):
    for rel,key in p['sources'].items():
        if not re.fullmatch(r'experiments/[MRX][0-9]+/[A-Za-z0-9_-]+[.]json',rel):
            raise ValueError('expected an experiment JSON file')
        f = root.resolve()/rel
        if not f.is_file() or f.resolve()!=f or sha256(f.read_bytes()).hexdigest()!=key:
            raise ValueError('changed or indirect source '+rel)


def index(root,node,link):
    for path in sorted((root/'x/kg/fibers').glob('*.json')):
        raw = path.read_bytes()
        p = json.loads(raw)
        validate(p)
        if path.stem!=p['id']:
            raise ValueError('panel id differs from file stem')
        key = 'fiber:'+p['id']
        meta = {k:v for k,v in p.items() if k!='rows'}
        meta.update(n=len(p['rows']),sha256=sha256(raw).hexdigest())
        node(key,'fiber',p['title'],meta,path.relative_to(root).as_posix())
        for ref in p['refs']:
            link(ref,'replay',key)


def inspect(p,only=None,at=None,mix=None,mod=None,minimum=False):
    validate(p)
    names = p['reads']
    selected = names if only is None else only
    if len(set(selected))!=len(selected) or not set(selected)<=set(names):
        raise ValueError('unknown or repeated read')
    pos = [names.index(k) for k in selected]
    if mix is not None and (len(mix)!=len(pos) or not all(type(n) is int for n in mix)):
        raise ValueError('one integer weight per selected read')
    if mod is not None and (type(mod) is not int or mod<2):
        raise ValueError('modulus must be at least two')
    if minimum and (mix is not None or mod is not None):
        raise ValueError('minimize original reads only')
    rows = p['rows']
    anchor = None
    if at is not None:
        anchor = next((r for r in rows if r[0]==at),None)
        if anchor is None:
            raise ValueError('unknown sample '+at)
    def project(x):
        v = tuple(x[i] for i in pos)
        if mix is not None:
            v = (sum(w*a for w,a in zip(mix,v)),)
        return v if mod is None else tuple(a%mod for a in v)
    groups = defaultdict(list)
    for row in rows:
        groups[project(row[2])].append(row)
    if anchor:
        v = project(anchor[2])
        groups = {v:groups[v]}
    n = sum(map(len,groups.values()))
    ambiguous = 0
    entropy = 0
    witness = None
    for v,block in groups.items():
        counts = Counter(y for _,y,_ in block)
        if len(counts)>1:
            ambiguous += len(block)
            entropy += sum(b*log2(len(block)/b) for b in counts.values())/n
            if witness is None:
                a = anchor or block[0]
                b = next(r for r in block if r[1]!=a[1])
                witness = dict(one=a[0],other=b[0],labels=[a[1],b[1]],values=list(v),
                               changed=[k for k,u,w in zip(names,a[2],b[2]) if u!=w])
    out = dict(panel=p['id'],target=p['target'],scope=p['scope'],reads=selected,mix=mix,
               mod=mod,at=at,samples=n,cells=len(groups),ambiguous=ambiguous,
               conditional_bits=round(entropy,9),witness=witness)
    if anchor:
        out.update(values=list(v),labels=sorted(set(r[1] for r in block)))
    if not anchor and 'contrast' in p:
        # Multiplicities are significant. Compare sums, unlinked histograms and linked tuples.
        lookup = {name:(y,project(x)) for name,y,x in rows}
        arms = [[lookup[name] for name in group] for group in p['contrast']]
        labels = [sum(y for y,v in g) for g in arms]
        tuples = [[v for y,v in g] for g in arms]
        width = len(tuples[0][0])
        hist = [[Counter(v[i] for v in g) for i in range(width)] for g in tuples]
        means = [[sum(v[i] for v in g) for i in range(width)] for g in tuples]
        gap = Fraction(abs(labels[0]-labels[1]),2*len(arms[0]))
        out['contrast'] = dict(n=len(arms[0]),targets=labels,same_sums=means[0]==means[1],
                               same_margins=hist[0]==hist[1],same_joint=Counter(tuples[0])==Counter(tuples[1]),
                               additive_lower=str(gap) if hist[0]==hist[1] else None)
    if minimum:
        # Each pair of differently labeled rows gives one set of separating reads.
        # Only inclusion-minimal sets need to be hit. Keep the witness for each.
        pairs = ((anchor,b) for b in rows) if anchor else combinations(rows,2)
        need = {}
        for a,b in pairs:
            if a[1]==b[1]:
                continue
            d = sum(1<<j for j,i in enumerate(pos) if a[2][i]!=b[2][i])
            need.setdefault(d,[a[0],b[0]])
        minimal = []
        for mask in sorted(need,key=lambda m:(bin(m).count('1'),m)):
            if not any((edge&mask)==edge for edge in minimal):
                minimal.append(mask)
        def decode(mask):
            return [k for j,k in enumerate(selected) if mask>>j&1]
        # Incremental transversal enumeration, discarding strict supersets after each step.
        choices = {0}
        for e in minimal:
            candidates = {c|1<<j for c in choices for j in range(len(pos)) if e>>j&1}
            choices = set()
            for c in sorted(candidates,key=lambda v:(bin(v).count('1'),v)):
                if not any((k&c)==k for k in choices):
                    choices.add(c)
        best = min((len(decode(m)) for m in choices),default=None)
        out['minimum'] = dict(size=best,sets=[decode(m) for m in sorted(choices) if len(decode(m))==best],
                              constraints=[[decode(m),need[m]] for m in minimal])
    return out


def load_panel(db,key):
    return query(db,key,_panel=True)


def query(db,key=None,_panel=False,**kwargs):
    available = {}
    for k,raw,location in db.execute("select id,body,path from node where kind='fiber' order by id"):
        meta = json.loads(raw)
        if key and key not in (k,meta['id']):
            continue
        f = ROOT/location
        data = f.read_bytes()
        if sha256(data).hexdigest()!=meta['sha256']:
            raise ValueError('stale panel index '+k)
        p = json.loads(data)
        check_sources(p)
        if key:
            if _panel:
                validate(p)
                return p,meta['sha256']
            return inspect(p,**kwargs)
        available[k] = dict(samples=meta['n'],target=meta['target'],reads=meta['reads'])
    if key:
        raise ValueError('unknown panel '+key)
    return available
