"""Token ledger for a single frozen, completely reconstructible archive projection."""
from collections import Counter
from contextlib import closing
from hashlib import sha256
import json
import sqlite3

from history import archive,graph
from mine import write,HERE
import atlas
import conclusion
import kernel
import lexicon
import terms

BASE='de4743137fd44945a69a33dfd5fc5933c0155edb'
LIMIT=120000


def restore(db,at=BASE):
    rows=[]
    files=dict(archive(at,'x/il','x/kg','x/rev/laws.jsonl'))
    for k,r in graph(files)['nodes'].items():
        path='x/il/'+r['file']
        rows.append((k,'il',files[path].splitlines()[r['n']-1],path+'#L'+str(r['n'])))
    for path,raw in files.items():
        if path.startswith('x/kg/surveys/') and path.endswith('.json'):
            survey=json.loads(raw)
            for f in survey['facts']:
                k,v=conclusion.normalize(survey,f)
                rows.append((k,'knowledge',terms.code(v),path))
        if path.startswith('x/kg/terms/') and path.endswith('.jsonl'):
            for s in raw.splitlines():
                if s.strip():
                    rows.append((json.loads(s)[0],'term',s,path))
    for k,path in [('paper','x/kg/literature'),('procedure','x/kg/procedures'),
                   ('instrument','x/kg/instruments'),('law','x/rev/laws')]:
        for s in files[path+'.jsonl'].splitlines():
            if s.strip():
                rows.append((kernel.KINDS[k]+json.loads(s)['id'],k,s,path+'.jsonl'))
    db.execute('create table node(id text primary key,kind,body,path)')
    db.executemany('insert into node values(?,?,?,?)',rows)
    return kernel.render(db)


def rows(body):
    return [s for s in body.split('\n') if s and not s.startswith(('#','>'))]


def analyze(tok,source,encoded):
    count=lambda s:len(tok.encode_ordinary(s))
    literal=encoded==source
    if literal:
        n=0
        body=expanded=source
    else:
        meta,table,body=lexicon.sections(encoded)
        n=len(table)
        expanded=lexicon.expand(encoded)
    assert expanded==source
    head,entries=kernel.parse(source)
    assert kernel.parse(expanded)==(head,entries)
    # Preserve the whole prefix. Charge the dictionary and all section headings.
    lines=encoded.split('\n')
    lo,hi=0,len(lines)-1
    while lo<hi:
        mid=(lo+hi+1)//2
        if count('\n'.join(lines[:mid])+'\n')<=LIMIT:
            lo=mid
        else:
            hi=mid-1
    taken=count('\n'.join(lines[:lo])+'\n')
    offset=0 if literal else n+1
    length=len(rows('\n'.join(lines[offset:lo])))
    assert 0<=length<=len(entries)
    names={r[0] for r in entries[:length]}
    edges=sum(u in names for k,d,g in entries[:length] for rel,u in g)
    covered=Counter(k.split(':')[0] for k in names)
    original,compressed=rows(source),rows(body)
    assert len(original)==len(compressed)==len(entries)
    changed=Counter()
    hidden=Counter()
    for (k,v,e),a,b in zip(entries,original,compressed):
        kind=k.split(':')[0]
        ap,ax,ae=lexicon.split(a)
        bp,bx,be=lexicon.split(b)
        assert (ap,ae)==(bp,be)
        if ax!=bx:
            changed[kind]+=1
        # Probe a literal row's full leading decision field before decoding.
        if kind in ('il','fact') and not bx.startswith(ax.split('\t',1)[0]):
            hidden[kind]+=1
    return dict(bytes=len(encoded.encode()),tokens=count(encoded),dictionary=n,
                directory_tokens=count(encoded[:len(encoded)-len(body)]),changed=changed,
                hidden=hidden,after_expansion=0,whole=length,covered=covered,edges=edges,
                budget_used=taken,sha256=sha256(encoded.encode()).hexdigest())


def run():
    import tiktoken
    tok=tiktoken.get_encoding('o200k_base')
    with closing(sqlite3.connect(':memory:')) as db:
        src=restore(db)
    header,original=kernel.parse(src)
    out=dict(commit=BASE,model='o200k_base',limit=LIMIT,projection=header['id'],
             counts=header['counts'],edges=sum(header['edges'].values()),variants={})
    for mode in ('literal','number','glyph','direct-number','direct-glyph'):
        protected=mode.startswith('direct')
        data=src if mode=='literal' else lexicon.train(src,tok,mode.split('-')[-1],protected)
        info=analyze(tok,src,data)
        if protected:
            assert not info['hidden']
        out['variants'][mode]=info
        print(mode,info['tokens'],info['whole'],info['edges'],info['hidden'],flush=True)
    return out


if __name__=='__main__':
    write('lexicon',run())
