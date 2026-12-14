"""Historical replay, with git objects treated as inert data. No import from a snapshot.
The late IL is used only for queries and cross-round labels. The retrieval index
sees the earlier tree. All methods receive the same uncited string.
"""
from collections import defaultdict
from contextlib import closing
import io
import json
from pathlib import Path
import re
import sqlite3
import subprocess
import tarfile

from mine import HERE,write
import atlas
import attention
import basis
import conclusion
import corpus
import recall
import terms

Q=json.loads((HERE/'questions.json').read_text())
IL=terms.parser()


def archive(commit,*paths):
    h=subprocess.check_output(['git','rev-parse',commit],cwd=atlas.ROOT).decode().strip()
    if not re.fullmatch('[0-9a-f]{40}',h):
        raise ValueError('expected pinned commit')
    buf=subprocess.check_output(['git','archive',h,'--',*paths],cwd=atlas.ROOT)
    with tarfile.open(fileobj=io.BytesIO(buf),mode='r:') as ar:
        for f in ar:
            if f.isfile() and f.name.endswith(('.md','.il','.json','.jsonl','.py')):
                yield f.name,ar.extractfile(f).read().decode()


def graph(files):
    rows=[]
    for name,raw in files.items():
        if name.endswith('.il'):
            for i,s in enumerate(raw.splitlines(),1):
                if s and s[0] in IL.G-{'#'}:
                    rows.append(dict(IL.parse(s),file=Path(name).name,n=i))
    return IL.graph(rows)


def snapshot(db,commit,with_scope=True):
    files=dict(archive(commit,'x/il','x/kg','x/rev/tree.jsonl','experiments','x/ideas/index.jsonl'))
    before=graph(files)
    corpus.schema(db)
    nodes=set()
    links=set()
    def add(k,kind,title,v,path):
        body=v if isinstance(v,str) else terms.code(v)
        row=(k,kind,title,body,path)
        t=terms.project(row)
        if kind=='procedure' and not with_scope:
            # The first frozen diagnostic exposed signatures only in this field.
            # Both projections retain the exact same underlying procedure record.
            t[3]=v['signature']
        corpus.store(db,t,kind,title,path,terms.digest(row),body)
        nodes.add(k)
    for k,r in before['nodes'].items():
        path='x/il/'+r['file']
        raw=files[path].splitlines()[r['n']-1]
        add(k,'il',r['claim'],raw,path+'#L'+str(r['n']))
    links.update(map(tuple,before['edges']))
    for name,raw in files.items():
        if re.fullmatch(r'experiments/M\d+/RESULTS.md',name):
            add(name.split('/')[1],'experiment',raw.split('\n',1)[0],raw,name)
        if re.fullmatch(r'x/kg/research-[^/]+.md',name):
            add('kg:'+Path(name).stem,'kg',raw.split('\n',1)[0],raw,name)
        if re.fullmatch(r'x/kg/surveys/[^/]+.json',name):
            s=json.loads(raw)
            sid='survey:'+s['id']
            add(sid,'survey',s['question'],{k:v for k,v in s.items() if k!='facts'},name)
            for f in s['facts']:
                key,val=conclusion.normalize(s,f)
                add(key,'knowledge',val['statement'],val,name)
                links.add((sid,'records',key))
                links.update((key,'documented-by',src) for src in val['sources'])
                links.update((k,'compares',key) for k in val['targets'])
    for name,kind,pref,title in [('x/kg/projects','project','task:','question'),
              ('x/kg/instruments','instrument','tool:','id'),('x/kg/literature','paper','paper:','title'),
              ('x/kg/coords','coord','coord:','id'),('x/kg/findings','finding','find:','id'),
              ('x/kg/procedures','procedure','proc:','title'),('x/ideas/index','card','','title'),
              ('x/rev/tree','reverse','rev:','stmt')]:
        for s in files.get(name+'.jsonl','').splitlines():
            if not s.strip():
                continue
            r=json.loads(s)
            key=pref+r['id']
            if key not in nodes:
                add(key,kind,r[title],r,name+'.jsonl')
            links.update((key,'uses',x) for x in r.get('uses',[]))
            if kind=='coord':
                links.add((key,'locates',r['id']))
                links.update((key,'evidence',x) for x in r.get('ev',[]))
            if kind=='paper':
                for ids in r.get('links',{}).values():
                    links.update((x,'cites',key) for x in ids)
    db.executemany('insert into link values(?,?,?)',sorted((a,r,b) for a,r,b in links if a in nodes and b in nodes))
    db.commit()
    return before


def questions(old,end):
    later=graph(dict(archive(end,'x/il')))
    for k,r in later['nodes'].items():
        if k in old['nodes']:
            continue
        ids=['il:'+h for h in r['kv'].get('via','').split() if 'il:'+h in old['nodes']
             and old['nodes']['il:'+h]['file']!=r['file']]
        if ids:
            claim=re.sub(r'(?<!\w)(?:[MRXGFN]\d{2,3}|(?:rev|il|bus|fact|tool):[\w.-]+)(?!\w)','',r['claim'])
            yield k,claim.strip(' :'),ids


def replay(commit,probes=(),future=False,end=Q['baseline'],with_scope=True):
    out=[]
    peers=defaultdict(list)
    with closing(sqlite3.connect(':memory:')) as db:
        g=snapshot(db,commit,with_scope)
        old=recall.Memory(g)
        s=attention.Search(db)
        items=list(questions(g,end)) if future else []
        if future:
            latest=graph(dict(archive(end,'x/il')))
        for i,(q,w,*extra) in enumerate(probes):
            items.append((str(i),q,['il:'+k for k in w]))
        for k,q,ids in items:
            assert all(x in g['nodes'] for x in ids)
            def il(order):
                return [x for x in order if x in g['nodes']]
            group=latest['nodes'][k]['file'] if future else k
            previous=peers[group]
            order=s.scores(q)[0]
            channels=s.parents(q,order,previous)
            assert channels['context']==old.rank(q,'context',previous)
            results=dict(context=old.rank(q,'context'),idf=old.rank(q,'idf'),
                         literal=il(s.scores(q,operators=False,propagate=False)[0]),
                         ops=il(s.scores(q,propagate=False)[0]),
                         live=il(order),joint=s.parents(q,order)['joint'],
                         past=channels['context'],mixed=channels['joint'])
            previous.append(q)
            ranks={name:min([v.index(x)+1 for x in ids if x in v] or [None])
                   for name,v in results.items()}
            out.append(dict(query=k,labels=ids,rank=ranks,first=results['live'][:5]))
    return dict(cut=commit,end=end,old_il=len(g['nodes']),n=len(out),rows=out,top5={
        name:sum(1 for r in out if (r['rank'][name] or 99999)<=5) for name in results})


def source_match():
    goal=basis.dual([[1,0],[0,1],[0,0]])
    sites=0
    hits=[]
    for name,raw in archive(Q['archive'],'experiments','x','tools'):
        if not name.endswith('.py'):
            continue
        for r in basis.literals(corpus.parse(raw,name)):
            sites+=1
            change=basis.match(goal['matrix'],r['matrix'])
            if change:
                a=basis.substitute(r['matrix'],change['perm'],change['flip'])
                assert [a[j] for j in change['rows']]==goal['matrix']
                hits.append([name,r,change])
    return dict(cut=Q['archive'],goal=goal,sites=sites,hits=hits)


def batch(with_scope):
    result={
       'edits':replay(Q['baseline'],Q['probes'],with_scope=with_scope),
       'old_alias':replay(Q['archive'],Q['earlier'],with_scope=with_scope),
       'later':replay(Q['archive'],future=True,with_scope=with_scope),
       'earlier':replay('7c94a63d21f4b4304e8d29bb7a3b5d9cb5c99309',future=True,end=Q['archive'],with_scope=with_scope),
       'first':replay('5148ef7aa4d2c3a1fa540d221e714978712f23ca',future=True,
                      end='7c94a63d21f4b4304e8d29bb7a3b5d9cb5c99309',with_scope=with_scope),
    }
    for k,v in result.items():
        print(k,v['n'],v['top5'])
        if k=='old_alias':
            print(v['rows'])
    result['source']=source_match()
    print('source',result['source']['sites'],[x[0] for x in result['source']['hits']])
    return result


if __name__=='__main__':
    write('history',batch(False))
    write('history-scope',batch(True))
