"""Predict the first new address a piece of work will actually use.

The library, draft, known reads, and number of new references are side
information. Log loss is for those new addresses only. Each reader makes
a normalized prediction. A row's feedback can only affect later forecasts.
"""
from collections import Counter,defaultdict
from math import fsum,log2,sqrt
from pathlib import Path
import re
import subprocess

import experience
import recall
import terms


def clean(text):
    s=experience.clean(text)
    return re.sub(r'(?i)(?:fact|il|rev|proc|tool|survey|term):[\w@.:\-]+|(?<![\da-z])[mrx]\d{1,3}(?!\d)','',s)


def labels(r):
    return r['refs'] if 'refs' in r else experience.readings(r)


def as_fact(f,filename,n):
    links=experience.unique(a['from'] for a in f.get('steps',[]) if a['from'].startswith('fact:'))
    return dict(claim=f['statement'],file=filename,n=n,g=f.get('grade') or '.',kv={'if':f['scope']},refs=links)


def arrival(root,rev='HEAD'):
    """Age is measured at the *file's* first Git arrival, never the edit date."""
    r=subprocess.run(['git','log','--reverse','--no-renames','--diff-filter=A','--format=::%H',
                      '--name-only',rev,'--','x/il/*.il','x/kg/surveys/*.json'],cwd=root,
                     capture_output=True,text=True,check=True)
    age={}
    tick=Counter()
    for line in r.stdout.splitlines():
        if line.startswith('::'):
            stage=set()
        elif line.endswith(('.il','.json')):
            ext=Path(line).suffix
            if ext not in stage:
                tick[ext]+=1
                stage.add(ext)
            age.setdefault(Path(line).name,tick[ext])
    return age


def entry(k,r):
    v=[k,r['g'],r['claim']]
    # The complete guard travels with a suggestion. Other fields stay addressable.
    guards={a:b for a,b in r['kv'].items() if a in ('if','by','N','tol','dep','scale','was','outcome','verdict')}
    return v+[guards] if guards else v


def priced(rows,keys,limit):
    """Exact serialized array cost. Never abbreviate a negative or a hypothesis."""
    left=limit-2
    if left<0:
        raise ValueError('too small for a reading array')
    used=[]
    skipped=[]
    for k in keys:
        card=entry(k,rows[k])
        price=len(terms.code(card).encode())+int(bool(used))
        if price<=left:
            used.append(card)
            left-=price
        elif len(skipped)<5:
            skipped.append(k)
        if left<10:
            break
    assert len(terms.code(used).encode())==limit-left
    return used,limit-left,skipped


def unit(d):
    z=fsum(d.values())
    return {k:v/z for k,v in d.items()}


def mix(probs,w):
    if probs.keys()!=w.keys():
        raise ValueError('incompatible predictor registry')
    alphabet=next(iter(probs.values())).keys()
    return {k:fsum(v*probs[a][k] for a,v in w.items()) for k in alphabet}


def ordered(d):
    return sorted(d,key=lambda k:(-d[k],k))


def update(old,forecasts,targets,share=1/16):
    """One Bayes step per spent address. Predict all addresses of a row before updating."""
    if len(targets)!=len(set(targets)) or not 0<=share<=1 or set(old)!=set(forecasts):
        raise ValueError('invalid feedback')
    for k in targets:
        posterior=unit({a:v*forecasts[a][k] for a,v in old.items()})
        old={a:v*(1-share)+share/len(old) for a,v in posterior.items()}
    return old


def uniform(names):
    return {k:1/len(names) for k in names}


def restart(weights):
    """Open a new file with a half-share of the calibrated prior."""
    return unit({k:(v+1/len(weights))/2 for k,v in weights.items()})


def transfer(local,foreign,links):
    """Route a quarter of explicitly bound probability. Residue stays local."""
    if not local:
        return {}
    flow=Counter()
    for k,p in foreign.items():
        reach=sorted(set(links.get(k,()))&local.keys())
        if reach:
            for u in reach:
                flow[u]+=p/(4*len(reach))
    residue=1-fsum(flow.values())
    return {k:residue*p+flow[k] for k,p in local.items()}


def grams(s):
    pieces=re.findall(r'[a-z]{3,}|\d+|[一-鿿]+',s.lower())
    return {v[i:i+3] for v in pieces for i in range(max(1,len(v)-2))}


class Readers:
    """The library is a past snapshot. Input rows contain no future connections."""
    def __init__(self,rows,edges,age):
        self.rows=rows
        self.age=age
        self.old=recall.Memory(dict(nodes=rows,edges=edges))
        self.grams={}
        self.roles=Counter()
        self.source=Counter()
        self.cited=Counter()
        df=Counter()
        for k,r in rows.items():
            self.roles[r['g']]+=1
            self.grams[k]=grams(clean(r['claim']))
            df.update(self.grams[k])
            for u in labels(r):
                if u in rows and rows[u]['file']!=r['file']:
                    self.cited[u]+=1
                    self.source[rows[u]['g']]+=1
        self.idf={t:log2((1+len(rows))/(.5+n)) for t,n in df.items()}
        self.latest=max([age.get(r['file'],0) for r in rows.values()]+[0])

    def predict(self,q,peers=(),seen=()):
        q=clean(q)
        known=experience.unique(k for k in reversed(seen) if k in self.rows)
        scope=sorted(self.rows.keys()-set(known))
        if not scope:
            return {}
        family=Counter()
        near=Counter()
        for i,k in enumerate(known):
            family[self.rows[k]['file']]+=1/(1+i)
            for b in self.old.adj[k]:
                near[b]+=1/(1+i)
        peers=[clean(t) for t in peers]
        # Common voters with the earlier reader. The tail of an empty text
        # match stays exchangeable rather than exploiting the spelling of IDs.
        def rank(keys):
            r={k:i for i,k in enumerate(x for x in keys if x in allowed)}
            return {k:r.get(k,len(scope)) for k in scope}
        allowed=set(scope)
        a=rank(self.old.context(q,[]))
        b=rank(self.old.context(q,peers))
        c=rank(self.old.rank(q,'idf'))
        here=grams(q)
        there=set().union(*(grams(s) for s in peers))-here
        def score(k):
            doc=self.grams[k]
            return (fsum(self.idf[t] for t in sorted(doc&here))+
                    .3*fsum(self.idf[t] for t in sorted(doc&there)))/sqrt(5+len(doc))
        lang={k:score(k) for k in scope}
        d=rank(k for k in ordered(lang) if lang[k])
        raw=defaultdict(dict)
        for k in scope:
            r=self.rows[k]
            f,g=r['file'],r['g']
            age=self.latest-self.age.get(f,self.latest)
            time=(2+age)**-1.65
            role=(1+self.source[g])/(8+self.roles[g])
            previous=1+6*family[f]+10*near[k]
            lexical=1/(a[k]+3)+1/(b[k]+3)+1/(c[k]+3)+1/(d[k]+3)
            votes=dict(uniform=1,claim=(a[k]+3)**-1.25,prefix=(b[k]+3)**-1.25,
                       text=(c[k]+3)**-1.25,grams=(d[k]+3)**-1.25,time=time,
                       role=role,used=1+self.cited[k],neighbors=previous,
                       lexical=lexical**1.6,near=lexical**1.6*previous,
                       history=lexical**1.6*time,topic=lexical**1.6*sqrt(time*role*previous),
                       recent=(b[k]+3)**-1.25*time,recent_near=(b[k]+3)**-1.25*time*previous,
                       recent_role=(b[k]+3)**-1.25*time*role,background=previous*time*role)
            for name,v in votes.items():
                raw[name][k]=v
        return {name:unit(data) for name,data in raw.items()}


def measure(p,expected):
    order=ordered(p)
    return dict(top=order[:5],hits=sum(k in order[:5] for k in expected),
                bits=round(fsum(-log2(p[k]) for k in expected),7))
