"""A local materialization of the term language over the atlas and the checkout.
Nothing indexed here is imported or executed. Inspectable content stays in its
source. The content digest, complete file spans and node digests tie the two.
"""
import ast
from collections import Counter
from contextlib import closing
import hashlib
import os
from pathlib import Path
import re
import sqlite3
import subprocess
import sys
import tempfile

import atlas
import basis
import conclusion
import terms
from terms import code, decode, digest

VERSION = 2
BINARY = {'.b64','.pem','.png','.bin','.z','.svg'}
CODE = {'.gp','.sh','.c','.cpp','.hpp','.mjs','.py'}
FILE_REF = re.compile(r'(?<![a-zA-Z0-9_./-])(?:experiments|x|notes|refs|proofs|tools|logs|codex-tasks)/[\w.+/-]+\.[a-zA-Z0-9]+')
BAD = ('il.x','rev.x','find.dead','fact.rejected','reject')
STOPS = {'rev.e','rev.n'}


def names(root):
    try:
        listing = subprocess.check_output(['git','ls-files','-z'],cwd=root,stderr=subprocess.DEVNULL)
        tracked = {s for s in listing.decode().split('\0') if s}
    except (OSError,subprocess.CalledProcessError):
        tracked = {p.relative_to(root).as_posix() for p in root.rglob('*')
                   if not {'.git','.cache','__pycache__'}.intersection(p.relative_to(root).parts)
                   and p.is_file()}
    # Changes to active graph sheets are visible even before staging.
    active = {p.relative_to(root).as_posix() for pat in atlas.PATTERNS for p in root.glob(pat)}
    return sorted(tracked|active)


def source(root,name):
    p=root/name
    if p.is_symlink():
        return os.readlink(p).encode(),'link'
    if not p.is_file() or p.resolve()!=p:
        raise ValueError('missing or indirect source '+name)
    raw=p.read_bytes()
    return raw,('opaque' if p.suffix in BINARY or b'\0' in raw else 'text')


def sha(data):
    return hashlib.sha256(data).hexdigest()


def manifest(root):
    return [(name,sha(raw),len(raw),kind) for name in names(root)
            for raw,kind in [source(root,name)]]


def parts(raw, width=6400):
    """Gapless byte intervals, preferably at a newline, never bisect UTF-8."""
    a=0
    while a<len(raw):
        b=min(a+width,len(raw))
        if b<len(raw):
            k=raw.rfind(b'\n',a+width//2,b)
            if k>=0:
                b=k+1
            else:
                while b>a and raw[b]&192==128:
                    b-=1
        if b<=a:
            raise ValueError('chunk width too small')
        yield a,b
        a=b


def parse(raw,path):
    """Qualified Python definitions, also when a later definition hides one."""
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',SyntaxWarning)
        return ast.parse(raw,filename=path)


def functions(tree):
    seen=Counter()
    def visit(node,prefix):
        for f in ast.iter_child_nodes(node):
            if isinstance(f,(ast.FunctionDef,ast.AsyncFunctionDef,ast.ClassDef)):
                name=prefix+f.name
                seen[name]+=1
                tag=name if seen[name]==1 else name+'@'+str(f.lineno)
                core=ast.dump(f,include_attributes=False)
                doc=(ast.get_docstring(f,clean=False) or '').strip()
                calls=sorted({n.func.id if isinstance(n.func,ast.Name) else n.func.attr
                              for n in ast.walk(f) if isinstance(n,ast.Call)
                              and isinstance(n.func,(ast.Name,ast.Attribute))})
                start=min([f.lineno]+[a.lineno for a in f.decorator_list])
                keys=dict(symbol=tag,doc=doc[:320],calls=calls,
                          start=start,end=f.end_lineno,syntax=sha(core.encode()))
                if not isinstance(f,ast.ClassDef):
                    keys['params']=[a.arg for a in [*f.args.posonlyargs,*f.args.args,*f.args.kwonlyargs]]
                yield keys
                yield from visit(f,tag+'.')
            else:
                yield from visit(f,prefix)
    yield from visit(tree,'')


def flag(t):
    _,op,_,_,out,rival,_=t
    if op in BAD:
        return 'x'
    if op.endswith(('.miss','.mixed')) or op in STOPS:
        return '!'
    if op in ('ask','project','il.?','il.+','rev.o','fact.lead'):
        return '?'
    if op in ('world','adversary','fact.boundary','reading','il.~.skip'):
        return '~'
    return '.'


def shape(t):
    k,op,args,domain,out,rival,via=t
    if op.startswith('fact.') and isinstance(out,list):
        return 'expr:'+digest(conclusion.canonical(out[1]))
    if op=='matrix':
        return 'matrix:'+digest(out['matrix'])
    if op=='python':
        return 'ast:'+out['syntax']
    if op=='procedure':
        return 'proc:'+digest([domain,out])
    if op.startswith('il.'):
        return 'claim:'+digest(out)
    if op=='document':
        return 'file:'+out['sha256']
    if op=='rule':
        return 'rule:'+digest([sorted(set(args)),out])
    return None


def search_text(value):
    if isinstance(value,str):
        return value
    return code(value) if value is not None else ''


def words(text):
    # Reuse the atlas tokenizer. Suppress long lists of unrelated numeric literals.
    return ' '.join(s for s in atlas.tokenize(text).split() if len(s)>1 and len(s)<=54)


def store(db,t,kind,label,path,rawhash,detail='',origin='atlas'):
    k,op,needs,domain,out,rival,via=t
    content=search_text(out)
    scope=search_text(domain)+' '+search_text(rival)
    sig=shape(t)
    if op=='python':
        content=' '.join([out['symbol'],out['doc'],*out.get('params',[]),*out['calls']])
    # Exact statement fingerprints include domain and polarity. Syntactic
    # candidates have separate keys and never merge the records.
    db.execute('insert into unit values(?,?,?,?,?,?,?,?,?,?)',
               (k,kind,flag(t),code(t),path,rawhash,sig,digest(t[1:6]),label,origin))
    db.execute('insert into idx values(?,?,?,?,?)',
               (k,kind,words(k+' '+label),words(content[:4000]+' '+scope[:1800]),words(detail[:8000])))


def schema(db):
    db.executescript("""
    create table meta(stamp text);
    create table compiled(engine text);
    create table files(path text primary key,sha text,n integer,kind text);
    create table spans(path text,lo integer,hi integer,hash text,primary key(path,lo));
    create table unit(id text primary key,kind text,sign text,t text,path text,hash text,
                      shape text,meaning text,title text,origin text);
    create table link(a text,r text,b text,primary key(a,r,b)) without rowid;
    create virtual table idx using fts5(id unindexed,kind unindexed,title,core,extra);
    """)


def add_file(db,root,entry):
    name,h,n,kind=entry
    raw,fmt=source(root,name)
    if sha(raw)!=h or fmt!=kind:
        raise ValueError('document changed during compilation '+name)
    file='file:'+name
    suff=Path(name).suffix
    text=''
    if kind=='text':
        try:
            text=raw.decode('utf8')
        except UnicodeError:
            kind='opaque'
    meta=dict(sha256=h,bytes=n,format=kind)
    symbols=[]
    mats=[]
    if suff=='.py' and kind=='text':
        try:
            tree=parse(raw,name)
            symbols=list(functions(tree))
            mats=list(basis.literals(tree))
        except (SyntaxError,ValueError) as e:
            meta['parse_error']=str(e)
    db.execute('insert into files values(?,?,?,?)',(name,h,n,kind))
    op='code' if suff in CODE else 'file'
    title=name+' '+(text.split('\n',1)[0][:155] if text else kind)
    store(db,[file,'document',[],name,meta,None,[]],op,title,name,h,origin='file')
    for a,b in parts(raw) if text else [(0,n)]:
        db.execute('insert into spans values(?,?,?,?)',(name,a,b,sha(raw[a:b])))
        if text:
            doc=raw[a:b].decode()
            # Each chunk is a search address, never a mathematical assertion.
            db.execute('insert into idx values(?,?,?,?,?)',
                       (file+'@'+str(a),'text','',words(doc),''))
    for item in mats:
        key='mat:'+name+'@'+str(item['line'])+'.'+str(item['column'])
        loc=name+'#L'+str(item['line'])
        store(db,[key,'matrix',[],name,item,None,[file]],'matrix',item['name'],loc,digest(item),origin='code')
        db.execute("insert into link values(?,'defines',?)",(file,key))
    if symbols:
        lines=text.splitlines(keepends=True)
        for item in symbols:
            key='fn:'+name+'#'+item['symbol']
            chunk=''.join(lines[item['start']-1:item['end']])
            loc=name+'#L'+str(item['start'])+'-L'+str(item['end'])
            t=[key,'python',[],name,item,None,[file]]
            store(db,t,'python',item['symbol'],loc,sha(chunk.encode()),chunk[:1500],'code')
            db.execute("insert into link values(?,'defines',?)",(file,key))


def compiler():
    """Projection code and AST version must agree for unchanged files to carry over."""
    paths=[atlas.HOME/(m+'.py') for m in ('atlas','corpus','basis','terms','conclusion')]
    paths.append(atlas.ROOT/'x/il/il.py')
    return digest([VERSION,sys.implementation.cache_tag,sqlite3.sqlite_version,
                   [sha(p.read_bytes()) for p in paths]])


def build(db,graph,root,entries,stamp,old=None):
    """Reuse only unchanged source/graph rows. Rebuild all relations every time."""
    engine=compiler()
    files={r[0]:r[1] for r in entries}
    projected={}
    removed=set()
    if old is None:
        schema(db)
        db.execute('insert into compiled values(?)',(engine,))
        before={}
    else:
        old.backup(db)
        before=dict(db.execute('select path,sha from files'))
        projected=dict(db.execute("select id,hash from unit where origin='atlas'"))
        db.execute('delete from meta')
    db.execute('insert into meta values(?)',(stamp,))
    touched=[f for f,h in before.items() if files.get(f)!=h]
    for f in touched:
        k='file:'+f
        removed.add(k)
        removed.update(row[0] for row in db.execute("select b from link where a=? and r='defines'",(k,)))
        removed.update(k+'@'+str(a) for a, in db.execute('select lo from spans where path=?',(f,)))
        db.execute('delete from files where path=?',(f,))
        db.execute('delete from spans where path=?',(f,))
    db.execute('delete from link')
    changed=[]
    for row in graph.execute('select id,kind,title,body,path from node order by id'):
        k,kind,title,body,path=row
        h=digest(row)
        old_hash=projected.pop(k,None)
        if old_hash!=h:
            if old_hash:
                removed.add(k)
            changed.append((row,h))
        refs=set(FILE_REF.findall(body))
        refs.add(path.split('#')[0])
        db.executemany("insert or ignore into link values(?,'source-file',?)",
                       ((k,'file:'+name) for name in sorted(refs&files.keys())))
    removed.update(projected)
    if removed:
        stale=[(i,) for i,k in db.execute('select rowid,id from idx') if k in removed]
        db.executemany('delete from idx where rowid=?',stale)
        db.executemany('delete from unit where id=?',[(k,) for k in sorted(removed)])
    for row,h in changed:
        k,kind,title,body,path=row
        store(db,terms.project(row),kind,title,path,h,body)
    db.executemany('insert or ignore into link values(?,?,?)',graph.execute('select a,rel,b from edge'))
    if old is not None:
        db.executemany("insert into link values(?,'defines',?)",
            [('file:'+path.rsplit('#L',1)[0],k) for k,path in db.execute("select id,path from unit where origin='code'")])
    for entry in entries:
        if before.get(entry[0])!=entry[1]:
            add_file(db,root,entry)
    if old is None:
        db.executescript("""
        create index links_to on link(b);
        create index by_shape on unit(shape);
        create index by_digest on unit(meaning);
        create index by_kind on unit(kind);
        """)
    db.commit()


def connect(graph,root=atlas.ROOT,cache=None,force=False):
    root=root.resolve()
    base=graph.execute('select hash from meta').fetchone()[0]
    if root==atlas.ROOT and base!=atlas.digest():
        raise ValueError('atlas changed before compilation')
    entries=manifest(root)
    engine=compiler()
    stamp=digest([engine,base,entries])
    cache=Path(cache or atlas.HOME/'.cache')
    cache.mkdir(parents=True,exist_ok=True)
    target=cache/('terms-'+sys.implementation.cache_tag+'.db')
    old=None
    if target.is_file() and not force:
        candidate=None
        try:
            candidate=sqlite3.connect(target)
            if candidate.execute('select stamp from meta').fetchone()==(stamp,):
                return candidate
            if candidate.execute('select engine from compiled').fetchone()==(engine,):
                old=candidate
        except sqlite3.Error:
            pass
        if candidate is not None and old is None:
            candidate.close()
    fd,tmp=tempfile.mkstemp(dir=cache)
    os.close(fd)
    try:
        with closing(sqlite3.connect(tmp)) as db:
            build(db,graph,root,entries,stamp,old)
        if engine!=compiler() or entries!=manifest(root) or (root==atlas.ROOT and base!=atlas.digest()):
            raise ValueError('checkout changed during compilation')
        os.replace(tmp,target)
        db=sqlite3.connect(target)
        if db.execute('select stamp from meta').fetchone()!=(stamp,):
            db.close()
            raise ValueError('concurrent checkout change')
        return db
    finally:
        if old is not None:
            old.close()
        if os.path.exists(tmp):
            os.unlink(tmp)


def get(db,k):
    row=db.execute('select t from unit where id=?',(k,)).fetchone()
    if not row:
        raise ValueError('unknown unit '+k)
    return decode(row[0])


def show(db,k):
    t=get(db,k)
    path,h,sig,fp=db.execute('select path,hash,shape,meaning from unit where id=?',(k,)).fetchone()
    def aliases(column,value):
        if not value:
            return []
        return [i for i, in db.execute('select id from unit where '+column+'=? and id<>? order by id',(value,k))]
    return dict(term=t,path=path,sha256=h,shape=aliases('shape',sig),same_fields=aliases('meaning',fp),
                refs=list(db.execute('select r,b from link where a=? order by r,b',(k,))),
                used_by=list(db.execute('select r,a from link where b=? order by r,a',(k,))))


def audit(db,graph,root=atlas.ROOT):
    """Read the independent original inputs again. Fail closed on a missing unit."""
    errors=[]
    def check(ok,*why):
        if not ok:
            errors.append(list(why))
    indexed={k:(decode(t),h) for k,t,h in db.execute('select id,t,hash from unit')}
    keys=set()
    for row in graph.execute('select id,kind,title,body,path from node'):
        k=row[0]
        keys.add(k)
        t=terms.project(row)
        check(indexed.get(k)==(t,digest(row)),'node',k)
        for ref in t[2]+t[6]:
            check(ref in indexed,'dangling',k,ref)
    links=set(db.execute('select a,r,b from link'))
    edges=set(graph.execute('select a,rel,b from edge'))
    check(not edges-links,'edges',len(edges-links))
    check(all(a in indexed and b in indexed for a,_,b in links),'dangling links')
    frows={name:(h,n,fmt) for name,h,n,fmt in db.execute('select * from files')}
    catalog=names(root)
    check(set(catalog)==set(frows),'inventory',sorted(set(catalog)^set(frows)))
    failures=[]
    indexed_text=set()
    expected_links=set(edges)
    for key,body,path in graph.execute('select id,body,path from node'):
        refs=set(FILE_REF.findall(body))|{path.split('#')[0]}
        expected_links.update((key,'source-file','file:'+f) for f in refs if f in frows)
    for name in catalog:
        raw,fmt=source(root,name)
        if fmt=='text':
            try:
                raw.decode('utf8')
            except UnicodeError:
                fmt='opaque'
        check((sha(raw),len(raw),fmt)==frows.get(name),'content',name)
        k='file:'+name
        keys.add(k)
        check(k in indexed and indexed[k][1]==sha(raw) and
              indexed[k][0][4]['sha256']==sha(raw),'file',name)
        cursor=0
        for a,b,h in db.execute('select lo,hi,hash from spans where path=? order by lo',(name,)):
            check(a==cursor and b>=a and sha(raw[a:b])==h,'span',name,a)
            if fmt=='text' and raw:
                indexed_text.add(k+'@'+str(a))
            cursor=b
        check(cursor==len(raw),'tail',name)
        check(raw or db.execute('select 1 from spans where path=?',(name,)).fetchone(),'empty',name)
        if name.endswith('.py') and fmt=='text':
            try:
                tree=parse(raw,name)
                for mat in basis.literals(tree):
                    key='mat:'+name+'@'+str(mat['line'])+'.'+str(mat['column'])
                    keys.add(key)
                    expected_links.add((k,'defines',key))
                    check(key in indexed and indexed[key][0][4]==mat and indexed[key][1]==digest(mat),'matrix',key)
                lines=raw.decode().splitlines(keepends=True)
                for sym in functions(tree):
                    key='fn:'+name+'#'+sym['symbol']
                    keys.add(key)
                    expected_links.add((k,'defines',key))
                    chunk=''.join(lines[sym['start']-1:sym['end']])
                    check(key in indexed and indexed[key][0][4]==sym and indexed[key][1]==sha(chunk.encode()),
                          'definition',key)
            except (SyntaxError,ValueError):
                failures.append(name)
    check(not failures,'unparsed_python',failures)
    check(links==expected_links,'relations',len(links^expected_links))
    hits=[k for k, in db.execute('select id from idx')]
    check(len(hits)==len(set(hits)) and set(hits)==keys|indexed_text,'search',len(set(hits)^(keys|indexed_text)))
    check(set(indexed)==keys,'units',len(set(indexed)^keys))
    # Independent ledgers catch an adapter silently skipping a source row.
    ledgers={}
    for file,prefix in [('instruments','tool:'),('procedures','proc:'),('literature','paper:'),
                        ('findings','find:'),('projects','task:'),('coords','coord:')]:
        path=root/('x/kg/'+file+'.jsonl')
        ids=[prefix+decode(s)['id'] for s in path.read_text().splitlines() if s.strip()]
        check(len(set(ids))==len(ids) and set(ids)<=keys,'ledger',file)
        ledgers[file]=len(ids)
    docs=[decode(f.read_text()) for f in sorted((root/'x/kg/surveys').glob('*.json'))]
    facts=['fact:'+s['id']+'.'+r['id'] for s in docs for r in s['facts']]
    check(set(facts)=={k for k in keys if k.startswith('fact:')} and len(set(facts))==len(facts),'fact ledger')
    ledgers['facts']=len(facts)
    native=[decode(s) for f in sorted((root/'x/kg/terms').glob('*.jsonl')) for s in f.read_text().splitlines() if s.strip()]
    check({t[0] for t in native}=={k for k in keys if k.startswith('term:')},'term ledger')
    for t in native:
        if t[1]=='json':
            try:
                terms.artifact(t[4])
            except (ValueError,OSError) as error:
                check(False,'artifact',t[0],str(error))
    ledgers['terms']=len(native)
    il=terms.parser()
    old=list(il.lines(sorted((root/'x/il').glob('*.il'))))
    locs={(r['file'],r['n']) for r in old}
    actual={(Path(p.split('#')[0]).name,int(p.split('#L')[1]))
            for p, in graph.execute("select path from node where kind='il'")}
    check(locs==actual,'il',len(locs^actual))
    ledgers['il']=len(old)
    ledgers['il_repeated']=len(old)-len({r['id'] for r in old})
    collision=[k for k,n in Counter(r['id'] for r in old).items()
               if n>1 and len({r['claim'] for r in old if r['id']==k})>1]
    check(not collision,'short id collision',collision)
    return dict(units=len(keys),atlas=graph.execute('select count(*) from node').fetchone()[0],
                edges=len(edges),links=len(links),ledgers=ledgers,files=len(frows),
                formats=dict(Counter(f for h,n,f in frows.values())),
                bytes=sum(n for h,n,f in frows.values()),spans=db.execute('select count(*) from spans').fetchone()[0],
                definitions=sum(k.startswith('fn:') for k in keys),matrices=sum(k.startswith('mat:') for k in keys),parse_errors=failures,
                duplicates=dict(db.execute("select substr(shape,1,instr(shape,':')-1),sum(n-1) from "
                    "(select shape,count(*) n from unit where shape is not null group by shape) group by 1")),
                errors=errors,ok=not errors)
