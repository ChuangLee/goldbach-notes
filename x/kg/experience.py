"""Learn an ordering from old IL actions. A read belongs to a session, not a claim.
Use only a draft and earlier lines. No field of a new answer enters the query.
"""
from collections import Counter,defaultdict
import json
from math import sqrt,log
from pathlib import Path
import re

import attention
import recall
import terms


def clean(s):
    return re.sub(r'(?<!\w)(?:[MRXGFN]\d{2,3}|(?:rev|il|bus|fact|term|tool|proc|task):[\w.@:-]+|[0-9a-f]{6})(?!\w)',
                  '',s).strip(' :')


def readings(row):
    return list(dict.fromkeys('il:'+a for a in row['kv'].get('via','').split()))


def earlier(records):
    files=defaultdict(list)
    for k,r in records.items():
        files[r['file']].append((r['n'],k))
    for file in sorted(files):
        seen,context=[],[]
        for n,k in sorted(files[file]):
            r=records[k]
            yield k,r,tuple(context),tuple(seen)
            context.append(clean(r['claim']))
            seen.extend(readings(r))


def unique(seq):
    return list(dict.fromkeys(seq))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def graph_rows(db):
    parse=terms.parser().parse
    return {k:dict(parse(body),file=Path(path.split('#')[0]).name,n=int(path.split('#L')[-1]))
            for k,body,path in db.execute("select id,body,path from node where kind='il' order by id")}


class Rank:
    def __init__(self,rows):
        self.rows=rows
        self.words,self.tags={},{}
        self.by=defaultdict(Counter)
        self.end=Counter()
        df=Counter()
        for k,r in rows.items():
            for old in readings(r):
                self.by[old][r['file']]+=1
            v=clean(r['claim'])
            self.tags[k]=attention.axes(v)
            self.words[k]=recall.tokens(v)
            df.update(self.words[k])
            self.end[r['file']]=max(self.end[r['file']],r['n'])
        self.idf={t:log((1+len(rows))/(n+.5)) for t,n in df.items()}

    def features(self,draft,context,reads,exclude=None):
        """The candidate document is never the document under construction."""
        q=clean(draft)
        here,ops=recall.tokens(q),attention.axes(q)
        old=set().union(*(recall.tokens(clean(s)) for s in context))
        block=old-here
        scope={k for k,r in self.rows.items() if r['file']!=exclude}
        just=unique(k for k in reversed(reads) if k in scope)
        order={k:1/(1+i) for i,k in enumerate(just)}
        family=Counter(self.rows[k]['file'] for k in just)
        texts={}
        rank=defaultdict(list)
        for k in sorted(scope):
            r=self.rows[k]
            w=self.words[k]
            def hit(a):
                return sum(self.idf[t] for t in sorted(w&a))/sqrt(5+len(w))
            main=hit(here)
            prior=hit(block)
            action=len(ops&self.tags[k])
            joint=main+.4*prior+.28*action
            texts[k]=(main,prior,action,joint)
            rank[r['file']].append(joint)
        score={f:sum(sorted(v,reverse=True)[:3])/3 for f,v in rank.items()}
        top=max(score.values(),default=0.) or 1.
        peak=max((t[3] for t in texts.values()),default=0.) or 1.
        for k,(a,b,c,t) in texts.items():
            r=self.rows[k]
            f=r['file']
            # Drop *all* popularity edges from the query document.
            count=len(self.by[k])-int(exclude in self.by[k])
            among=(max(rank[f]) or 1.)
            pos=r['n']/self.end[f]
            value=(a/4,b/6,c/3,t/peak,t/among,score[f]/top,pos,
                   min(count,4)/4,int(count>0),int(a>0),int(b>0),
                   *[int(r['g']==g) for g in '+?>x~'],
                   int(k in order),order.get(k,0.),int(f in family),min(4,family[f])/4)
            yield k,value

    def fit(self):
        """Averaged pairwise margin updates on old references versus hard rivals.
        The two heads share features. Only the second sees previous read IDs.
        """
        train=[]
        for k,r,peers,reads in earlier(self.rows):
            want=[a for a in readings(r) if a in self.rows and self.rows[a]['file']!=r['file']]
            if not want:
                continue
            v=dict(self.features(r['claim'],peers,reads,r['file']))
            raw=[j for j in v if j not in want]
            selected=unique(j for f in (0,1,3,5,7,16,18) for j in
                            sorted(raw,key=lambda a:-v[a][f])[:16])
            if selected:
                for a in want:
                    train.append((v[a],[v[j] for j in selected]))
        def head(size):
            weights=[0.]*size
            mean=[0.]*size
            for epoch in range(8):
                for y,others in train:
                    rival=max(others,key=lambda z:dot(weights,z))
                    gap=[a-b for a,b in zip(y[:size],rival)]
                    loss=1-dot(weights,gap)
                    if loss>0:
                        step=min(.08,loss/(.1+dot(gap,gap)))
                        weights=[w+step*x for w,x in zip(weights,gap)]
                    mean=[a+b for a,b in zip(mean,weights)]
            return [round(x/max(8*len(train),1),9) for x in mean]
        return dict(examples=len(train),prefix=head(16),reads=head(20))

    def rank(self,model,q,peers=(),reads=(),exclude=None):
        data=dict(self.features(q,peers,reads,exclude))
        def order(head):
            return sorted(data,key=lambda k:(-dot(model[head],data[k]),k))
        return dict(fit=order('prefix'),session=order('reads'))


def source(graph,work=None):
    rows=graph_rows(graph)
    name=(work.removesuffix('.il')+'.il') if work else None
    inside=sorted((r for r in rows.values() if r['file']==name),key=lambda r:r['n'])
    outside={k:r for k,r in rows.items() if r['file']!=name}
    return outside,[clean(r['claim']) for r in inside],[k for r in inside for k in readings(r) if k in outside]


def split(order,prefix,claim,seen,limit=5):
    """Retain past references as handles. Pay for text only at new locations."""
    old=unique(reversed(seen))
    used=set(old)
    votes=Counter()
    # A learned-only ranking damaged first contacts. Keep the direct query
    # and whole-draft ordering as separate voters, with no past IDs in them.
    for seq in (order['session'],prefix,claim):
        for j,k in enumerate(a for a in seq if a not in used):
            votes[k]+=1/(j+3)
    return dict(revisit=old[:limit],fresh=sorted(votes,key=lambda k:(-votes[k],k))[:limit])


def cached(learner,folder):
    """Regenerate when the input records, learning code or vocabulary change."""
    import os
    import tempfile
    import atlas
    import lens
    files=[Path(m.__file__) for m in (attention,atlas,recall,lens)]+[Path(__file__)]
    stamp=terms.digest([learner.rows,[p.read_text() for p in files]])
    folder.mkdir(exist_ok=True,parents=True)
    target=folder/('rank-'+stamp+'.json')
    if target.is_file():
        data=json.loads(target.read_text())
        if data['stamp']==stamp and data['sha256']==terms.digest(data['model']):
            return data['model'],stamp
    model=learner.fit()
    with tempfile.NamedTemporaryFile(dir=folder,mode='w',delete=False) as file:
        file.write(terms.code(dict(model=model,stamp=stamp,sha256=terms.digest(model))))
    os.replace(file.name,target)
    return model,stamp


def resume(db,work,q,peers=(),read=(),limit=5):
    import atlas
    rows,context,seen=source(db,work)
    for key in read:
        if key not in rows:
            raise ValueError('expected an earlier IL record '+key)
    seen.extend(read)
    context.extend(peers)
    # Keep original occurrence keys, including those of repeated claims.
    edges=[e for e in db.execute("select a,rel,b from edge where a like 'il:%' and b like 'il:%'")
           if e[0] in rows and e[2] in rows]
    old=recall.Memory(dict(nodes=rows,edges=edges))
    cleanq=clean(q)
    learner=Rank(rows)
    model,stamp=cached(learner,atlas.HOME/'.cache')
    order=learner.rank(model,cleanq,context,seen)
    prefix=old.context(cleanq,context)
    claim=old.context(cleanq,[])
    out=split(order,prefix,claim,seen,limit)
    return dict(out,work=work,prefix=len(context),earlier_reads=len(set(seen)),
                training=model['examples'],model=stamp,from_session=order['session'][:limit],
                from_prefix=prefix[:limit])
