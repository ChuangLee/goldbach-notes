"""Offline prior-work search. Evidence and comparisons never become proof rules."""
from collections import defaultdict
from datetime import date
import hashlib
import json
from pathlib import Path
import re
import subprocess
import growth
import conclusion
from urllib.parse import urlsplit, unquote, parse_qsl, urlencode


# Retain a per-occurrence locator even when several editions have one work ID.
ARXIV = r'(?:[0-9]{4}\.[0-9]{4,5}|[a-z][a-z.-]*/[0-9]{7})(?:v[0-9]+)?'
ID = re.compile(r'https?://[a-z0-9][a-z0-9.-]*\.[a-z]{2,}(?::\d+)?(?:[/?#][^\s\x00-\x20"<>|`\\\]\[，。、；（）《》：！？\u3400-\u9fff]*)?'
                r'|(?:arxiv\s*[:：]?\s*'+ARXIV+r')'
                r'|(?<![\w./])10\.\d{4,9}/[-._;()/:a-z0-9]+',re.I)
AX = re.compile(r'^(?:arxiv\s*[:：]?\s*|(?:https?://)?(?:(?:www|export)\.)?arxiv\.org/'
                r'(?:pdf|abs|html|ps|src)/|(?:https?://(?:dx\.)?doi\.org/)?10\.48550/arxiv\.)?'
                r'('+ARXIV+r')(?:\.pdf)?(?:[?#/].*)?$',re.I)
DOI = re.compile(r'^(?:doi:\s*|https?://(?:dx\.)?doi\.org/)?(10\.\d{4,9}/\S+)$',re.I)
TEXT = {'.md','.txt','.bib','.tex','.json','.jsonl','.il','.rst','.py'}
DROP = {'x/kg/prior.py','x/kg/test_prior.py'}
RELATIONS = conclusion.RELATIONS


def documents(root):
    """Only public tracked records, plus the active reading sheets before staging."""
    try:
        paths = subprocess.check_output(['git','ls-files','-z'],cwd=root,stderr=subprocess.DEVNULL)
        files = {Path(p) for p in paths.decode().split('\0') if p}
    except (OSError,subprocess.CalledProcessError):
        # A plain source archive still has the research records.
        files = {p.relative_to(root) for d in ('notes','proofs','x','experiments','codex-tasks','refs')
                 for p in (root/d).rglob('*') if not any(s.startswith('.') for s in p.relative_to(root).parts)}
    files.update(p.relative_to(root) for p in (root/'x/kg/surveys').glob('*.json'))
    return sorted(root/p for p in files if p.suffix in TEXT and str(p) not in DROP
                  and not str(p).startswith(('x/net/','x/kg/.cache/'))
                  and (root/p).is_file() and not (root/p).is_symlink())


def clean(value):
    value=value.strip().rstrip('.,;:!*\'／')
    while value.endswith(')') and value.count(')')>value.count('('):
        value=value[:-1].rstrip('.,;:')
    return value


def canonical(value):
    """Group versions. Do not equate unrelated URLs by title or by host."""
    raw=clean(value)
    if re.fullmatch(r'hexagon:\d{4}\.\d{4,5}',raw,re.I):return raw.lower()
    ax=AX.fullmatch(re.sub('^doi:\\s*','',raw,flags=re.I))
    if ax:
        return 'arxiv:'+re.sub(r'v\d+$','',ax[1].lower())
    d=DOI.fullmatch(raw.split('#')[0].split('?')[0])
    if d:
        return 'doi:'+unquote(d[1]).lower()
    if not raw.lower().startswith(('https://','http://')):
        return None
    u=urlsplit(raw)
    if not u.hostname or u.username or u.password:return None
    host=u.netloc.lower()
    path=u.path.rstrip('/')
    if host=='onlinelibrary.wiley.com':
        paper=re.fullmatch(r'/doi/(?:abs/|full/|pdf/)?(10\.\d{4,9}/\S+)',path)
        if paper:return 'doi:'+unquote(paper[1]).lower()
    if host in ('hexagonmath.org','www.hexagonmath.org'):
        paper=re.fullmatch(r'/(?:pdf/|abs/)?(\d{4}\.\d{4,5})(?:v\d+)?(?:\.pdf)?',path)
        if paper:return 'hexagon:'+paper[1]
    if host in ('github.com','raw.githubusercontent.com'):
        # The named preprint directory is the work. Keep README, TeX, revision
        # and page/line fragment in the individual citation records.
        name=re.match(r'/openai/math/(?:blob/|tree/)?[^/]+/preprints/([^/]+)',path,re.I)
        if name:return 'openai:'+name[1].lower()
    query=urlencode([(k,v) for k,v in parse_qsl(u.query,keep_blank_values=True)
                     if not k.lower().startswith('utm_')])
    return 'url:'+host+path+('?' + query if query else '')


def mentions(line):
    for match in ID.finditer(line):
        raw=clean(match[0])
        key=canonical(raw)
        if key:
            yield key,raw,match.start()


def workid(key):
    if key.startswith(('arxiv:','doi:')):return 'work:'+key
    return 'work:'+hashlib.sha256(key.encode()).hexdigest()[:16]


def load_sheets(root,node,link):
    """One append-only survey per topic/round. A correction points to its predecessor."""
    corrections={}
    for path in sorted((root/'x/kg/surveys').glob('*.json')):
        src=str(path.relative_to(root))
        doc=json.loads(path.read_text(encoding='utf-8'))
        key='survey:'+doc['id']
        date.fromisoformat(doc['date'])
        for field in ('question','aliases','queries','scope','next','targets','facts'):
            if not doc.get(field): raise ValueError(f'{src}: missing {field}')
        for field in ('aliases','queries','targets','facts'):
            if not isinstance(doc[field],list):raise ValueError(f'{src}: expected list {field}')
        node(key,'survey',doc['question'],{k:v for k,v in doc.items() if k!='facts'},src)
        for t in doc['targets']:link(t,'surveyed',key)
        for record in doc['facts']:
            fid,f = conclusion.normalize(doc,record)
            node(fid,'knowledge',f['statement'],f,src)
            link(key,'records',fid)
            link(fid,'documented-by',*f['sources'])
            link(fid,'map-input',*f['basis'])
            for step in growth.validate(fid,f.get('steps',[])):
                link(step['from'],'grow:'+step['kind'],fid)
            if f.get('supersedes'):
                old=f['supersedes']
                if not old.startswith('fact:'):raise ValueError('expected fact '+fid)
                corrections[fid]=old
                link(fid,'supersedes',old)
            for t in f['targets']:link(t,'compares',fid)
    for start in corrections:
        k=start
        seen=set()
        while k in corrections:
            if k in seen:raise ValueError('cyclic correction '+k)
            seen.add(k)
            k=corrections[k]


def index(db,root,node,link):
    load_sheets(root,node,link)
    db.executescript("""
        create table citation(work text, location text, spelling text, owner text, excerpt text,
                              primary key(work,location,spelling,owner));
        create index by_owner on citation(owner);
        create table work_alias(key text primary key, work text);
    """)
    owners=defaultdict(list)
    for k,kind,path in db.execute('select id,kind,path from node'):
        if kind in ('proof','experiment','kg','memo','note','source','il','bus','construction','survey'):
            owners[path].append(k)
    refs=defaultdict(list)
    titles={}
    aliases={}
    # Bibliographic cards can share a work, while their use and access levels differ.
    for table,field,prefix in [('literature','url','paper:'),('findings','src','find:')]:
        src='x/kg/'+table+'.jsonl'
        for i,line in enumerate((root/src).read_text().splitlines(),1):
            if not line.strip():continue
            row=json.loads(line)
            if table=='literature' and row.get('aliases'):
                key=canonical(row['url'])
                for url in row['aliases']:
                    alias=canonical(url)
                    if not alias or aliases.setdefault(alias,key)!=key:
                        raise ValueError('conflicting source alias '+url)
                    refs[key].append((src+'#L'+str(i),url,prefix+row['id'],row['title']))
            found=list(mentions(row[field]))
            if not found and table=='findings' and row.get('kind')=='lit' and not row[field].startswith('x/'):
                found=[('inventory:'+row[field],row[field],0)]
            for key,raw,_ in found:
                owner=prefix+row['id']
                if table=='literature' and key==canonical(row[field]):titles.setdefault(key,row['title'])
                refs[key].append((src+'#L'+str(i),raw,owner,row.get('title',row.get('read',''))))
    experiments={k for k, in db.execute("select id from node where kind='experiment'")}
    for p in documents(root):
        path=str(p.relative_to(root))
        if path in ('x/kg/literature.jsonl','x/kg/findings.jsonl'):continue
        text=p.read_text(encoding='utf-8',errors='replace')
        if path.startswith('refs/') and path.endswith('.txt'):
            rid='ref:'+p.stem
            node(rid,'reference',p.stem,text,path)
            owners[path].append(rid)
        elif (not owners[path] and path.endswith(('.md','.txt'))
              and path.startswith(('experiments/','codex-tasks/','logs/','refs/','notes/'))):
            # Keep earlier literature comparisons and findings even without URLs.
            rid='ref:'+path
            node(rid,'reference',text.partition('\n')[0][:125] or p.stem,text,path)
            owners[path].append(rid)
            parts=Path(path).parts
            if parts[0]=='experiments' and parts[1] in experiments:
                link(parts[1],'reading-note' if p.stem.upper()=='PRIOR' else 'research-note',rid)
        if not re.search(r'https?://|arxiv|10\.\d{4,9}/',text,re.I) and not path.startswith('refs/'):continue
        owner=owners[path]
        for i,line in enumerate(text.splitlines(),1):
            loc=path+'#L'+str(i)
            if path=='x/ideas/SOURCES.md' and (mark:=re.search(r'<a id="([^"]+)"></a>',line)):
                owner=owners[path+'#'+mark[1]]
            keys=owners[loc] or owner
            if path=='x/rev/tree.jsonl':keys=['rev:'+json.loads(line)['id']]
            if path=='refs/README.md' and line.startswith('| ') and i>5:
                # The local inventory includes named sources with no persistent URL.
                names=line.split('|')[1].strip().split('、')
                resolved=[k for k,_,_ in mentions(line)]
                for n,name in enumerate(names):
                    key=resolved[n] if len(resolved)==len(names) else 'inventory:'+name
                    refs[key].append((loc,name,'',line[:250]))
            for key,raw,pos in mentions(line):
                sample=line[max(0,pos-85):pos+len(raw)+90].strip()[:420]
                for k in keys or ['']:
                    refs[key].append((loc,raw,k,sample))
    for alias,key in aliases.items():
        if alias==key:continue
        if key in aliases:raise ValueError('use direct bibliographic aliases '+key)
        refs[key].extend(refs.pop(alias,[]))
        db.execute('insert into work_alias values(?,?)',(alias,workid(key)))
    for key,rows in sorted(refs.items()):
        wid=workid(key)
        cards=sorted(set(k for _,_,k,_ in rows if k.startswith('paper:')))
        title=titles.get(key,key)
        first=rows[0]
        body=dict(key=key,cards=cards,spellings=sorted(set(r[1] for r in rows)),
                  excerpts=list(dict.fromkeys(r[3] for r in rows))[:5])
        node(wid,'work',title,body,first[0])
        db.executemany('insert or ignore into citation values(?,?,?,?,?)',((wid,*r) for r in rows))
        for _,_,owner,_ in rows:
            if owner:link(owner,'edition-of' if owner in cards else 'mentions-work',wid)


def counts(db):
    n=lambda q: db.execute(q).fetchone()[0]
    return dict(works=n("select count(*) from node where kind='work'"),
                locations=n('select count(*) from (select distinct work,location from citation)'),
                cards=n("select count(*) from node where kind='paper'"),
                surveys=n("select count(*) from node where kind='survey'"),
                facts=n("select count(*) from node where kind='knowledge'"),
                local_findings=n("select count(*) from node where kind='finding'"),
                reference_notes=n("select count(*) from node where kind='reference'"))


def catalogue(db,wid,limit=3):
    body=db.execute("select body from node where id=? and kind='work'",(wid,)).fetchone()
    if not body:return None
    item=json.loads(body[0])
    item.pop('excerpts')
    query='select distinct location,spelling from citation where work=? order by location,spelling'
    matches=db.execute(query,(wid,)).fetchall()
    item.update(id=wid,locations=len({p for p,v in matches}),
                traces=[dict(at=p,as_seen=v) for p,v in matches[:limit]])
    return item


def export(db):
    """Relocatable evidence snapshot. Historical notes stay at their original paths."""
    data=dict(counts=counts(db),hash=db.execute('select hash from meta').fetchone()[0])
    data['works']=[catalogue(db,k,None) for k, in db.execute(
        "select id from node where kind='work' order by id")]
    for group,kind in [('readings','paper'),('surveys','survey'),('facts','knowledge'),('findings','finding')]:
        data[group]=[dict(json.loads(b),id=k,path=p) for k,b,p in db.execute(
            "select id,body,path from node where kind=? order by id",(kind,))]
    data['links']=db.execute("""select a,rel,b from edge where rel in
        ('compares','surveyed','records','documented-by','mentions-work','edition-of','supersedes',
         'lands','reading-note','research-note','map-input') or rel like 'grow:%'
        or (rel='cites' and b like 'fact:%')
        order by a,rel,b""").fetchall()
    return data


def direct(db,key):
    """Immediate comparisons, exact sources and explicit citations. No keyword hits."""
    ids = {key} if key.startswith('fact:') else set()
    ids.update(f for f, in db.execute("""select b from edge where a=?
        and rel in ('compares','records','cites') and b like 'fact:%'
        union select a from edge where rel='documented-by' and (b=? or b in
            (select a from edge where b=? and rel='edition-of'))""",(key,key,key)))
    return sorted(ids)


def current(db,keys):
    """Replace retired entries with all live successors, preserving branch order."""
    seen = set()
    todo = list(keys)
    for key in todo:
        if key in seen:continue
        seen.add(key)
        newer = [v for v, in db.execute(
            "select a from edge where b=? and rel='supersedes' order by a",(key,))]
        if newer:
            todo.extend(newer)
        else:
            yield key


def lookup(db,query,limit=5,seeds=(),*,live=False):
    from atlas import tokenize
    query=query.strip()
    if not query:raise ValueError('empty prior search')
    if limit<1:raise ValueError('positive limit required')
    group=canonical(query)
    key=workid(group) if group else query
    if query.startswith(('openai:','url:','inventory:')):key=workid(query)
    if group:
        alias=db.execute("select work from work_alias where key=?",(group,)).fetchone()
        if alias:key=alias[0]
    exact=db.execute('select id from node where id=?',(key,)).fetchone()
    if not exact and re.fullmatch('[a-f0-9]{6}',query):
        exact=db.execute('select id from node where id=?',('il:'+query,)).fetchone()
    if not exact and not group:
        for prefix in ('rev:','paper:','survey:','task:'):
            exact=db.execute('select id from node where id=?',(prefix+query,)).fetchone()
            if exact:break
    if exact:key=exact[0]
    start=list(dict.fromkeys(([key] if exact else [])+list(seeds)))
    mode='id' if start else 'miss'
    direct_cards=[c for c, in db.execute(
        "select a from edge where b=? and rel='edition-of' order by a",(key,))]
    if not start and not group:
        tokens=list(dict.fromkeys(tokenize(query).split()))[:20]
        if tokens:
            for sep in (' AND ',' OR '):
                expr=sep.join('"'+x+'"' for x in tokens)
                hits=db.execute("""select n.id from ft join node n on ft.id=n.id
                  where ft match ? and n.kind in ('knowledge','survey','work','paper','finding',
                    'source','il','proof','kg','experiment','note','memo','reference')
                  order by case n.kind when 'knowledge' then 0 when 'survey' then 1
                      when 'paper' then 2 when 'work' then 3 else 4 end,bm25(ft),n.id limit ?""",
                      (expr,limit*3)).fetchall()
                if hits:
                    mode='all-terms' if sep==' AND ' else 'some-terms'
                    start=[h[0] for h in hits]
                    break
    groups=defaultdict(list)
    seen={}
    # Follow evidence edges only. General graph neighbourhoods belong to "find".
    task_nodes=set()
    immediate = direct(db,key) if exact else []
    active = set(current(db,immediate))
    todo=[(s,0) for s in start]+[(s,1) for s in immediate]
    for k,depth in todo:
        if k in seen:continue
        seen[k]=depth
        row=db.execute('select kind,title,body,path from node where id=?',(k,)).fetchone()
        if not row:continue
        kind,title,body,path=row
        if kind=='work':
            groups[kind].append(k)
        elif kind in ('knowledge','survey','paper'):
            record=dict(json.loads(body),id=k,path=path)
            if kind=='knowledge':
                replaced=db.execute("select a from edge where rel='supersedes' and b=? order by a",(k,)).fetchall()
                if replaced:
                    record['superseded_by']=[r[0] for r in replaced]
                    todo.extend((v,depth) for v, in replaced)
            groups[kind].append(record)
        elif kind in ('finding','source','il','proof','kg','experiment','note','memo','reference','construction','reverse') and len(groups['local'])<limit:
            cite=db.execute("""select location,excerpt from citation where work=? and owner=?
                         order by location limit 1""",(key,k)).fetchone()
            at,context=cite if cite else (path,body[:240])
            groups['local'].append(dict(id=k,title=title,at=at,context=context))
        if depth>=4:continue
        if depth and kind not in ('work','paper','knowledge'):
            # A local citation is evidence of use only. Traversing the citing
            # document's other topics would attach unrelated facts to a paper.
            if not (depth==1 and k in task_nodes):continue
        if kind=='project':
            for v, in db.execute("""select b from edge where a=?
                    and rel in ('target','uses') order by rel,b""",(k,)):
                task_nodes.add(v)
                todo.append((v,depth+1))
        if depth==0 and kind=='survey':
            todo.extend((v,1) for v, in db.execute(
                "select b from edge where a=? and rel='records' order by b",(k,)))
        if kind=='experiment':
            todo.extend((v,depth+1) for v, in db.execute("""select b from edge where a=?
                and rel in ('reading-note','research-note') order by rel,b""",(k,)))
        if depth==0 and kind in ('work','reverse','experiment','construction','instrument'):
            back=db.execute("""select a from edge where b=? and rel in ('mentions-work','lands','about')
                   order by case when a like 'find:%' then 0 when a like 'src:%' then 1
                                 when a like 'il:%' then 2 else 3 end,a""",(k,))
            todo.extend((v,1) for v, in back)
        out=db.execute("""select b from edge where a=? and rel in
             ('compares','surveyed','documented-by','edition-of','mentions-work','cites')
             order by case rel when 'compares' then 0 when 'surveyed' then 1 else 2 end,b""",(k,))
        todo.extend((v,depth+1) for v, in out)
        if kind=='knowledge' or (kind in ('paper','work','finding','source') and depth<=1):
            back=db.execute("""select a from edge where b=? and rel in
                     ('edition-of','documented-by','records') order by a""",(k,))
            todo.extend((v,depth+1) for v, in back)
    # Keep a question's direct comparisons ahead of broad topical reading lists.
    # An explicit identifier still opens the original, including any correction.
    def rank(r):
        return (r['id']!=key, bool(r.get('superseded_by')), r['id'] not in active,
                key not in r['basis'], seen[r['id']], RELATIONS.index(r['relation']))
    facts=sorted((r for r in groups['knowledge'] if not (live and r.get('superseded_by'))),
                 key=rank)[:limit]
    def preferred(items,ids):
        order=list(dict.fromkeys([key]+ids))
        priority={k:i for i,k in enumerate(order)}
        return sorted(items,key=lambda r:priority.get(r['id'],len(order)))[:limit]
    surveys=preferred(groups['survey'],[r['survey'] for r in facts])
    # At k=1 return the locator that supports this comparison, even if another
    # section of the same publication is also cited.
    evidence=[s for r in facts for s in r['basis']+r['sources']]
    readings=preferred(groups['paper'],direct_cards+evidence)
    top={w for r in readings for w, in db.execute(
        "select b from edge where a=? and rel='edition-of'",(r['id'],))}
    works=sorted(groups['work'],key=lambda w:(w!=key,w not in top))[:limit]
    result=dict(query=query,matched=bool(start),mode=mode,hits=start[:limit],direct=sorted(active),
                surveys=surveys,facts=facts,readings=readings,
                works=[catalogue(db,w,limit) for w in works],local=groups['local'])
    if facts and key==facts[0]['id'] and 'form' in facts[0]:
        result['candidates']=conclusion.candidates(db,key,limit)['candidates']
    return result


def brief(db,task,limit):
    result=lookup(db,task['target'],limit,task['uses'],live=True)
    return dict(search='python3 x/kg prior '+task['target'],
                surveys=[dict(id=r['id'],date=r['date'],next=r['next']) for r in result['surveys']],
                facts=[dict(id=r['id'],**conclusion.view(r)) for r in result['facts']],
                papers=[r['id'] for r in result['readings']])
