"""Reproducible local graph. No imports or execution of indexed source code."""
import hashlib
import importlib.util
import json
import os
import re
import sqlite3
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

from logic import program
import prior
import fibers
import price
import relay

HOME = Path(__file__).resolve().parent
ROOT = HOME.parents[1]
PATTERNS = (
    'x/kg/terms/*.jsonl', 'x/kg/fibers/*.json', 'x/kg/*.py', 'x/kg/*.json*', 'x/kg/*.md', 'x/bus.jsonl', 'x/goldbach-proofs.json',
    'x/ideas/index.jsonl', 'x/ideas/forks.json', 'x/ideas/SOURCES.md', 'x/ideas/notes/*.md',
    'x/rev/tree.jsonl', 'x/rev/laws.jsonl', 'x/rev/cuts.jsonl', 'x/rev/final.json',
    'x/rev/adversary.json', 'x/rev/proposed.json', 'x/rev/gen/X20/r19.json',
    'x/rev/gen/*/nodes.jsonl', 'x/rev/gen/*/graph.jsonl',
    'x/rev/gen/R11/x01*.json','x/rev/gen/R6/table.json','x/rev/kill.json', 'x/rev/meta.json', 'x/rev/worlds.json', 'x/rev/pred/worlds/cheap_*.json',
    'notes/*.md', 'proofs/*.md', 'experiments/M*/RESULTS.md', 'x/il/*.il', 'x/il/il.py',
)


def read(path):
    return (ROOT / path).read_text(encoding='utf-8')


def obj(path):
    return json.loads(read(path))


def records(path):
    return [json.loads(s) for s in read(path).splitlines() if s.strip()]


def dump(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'))


def digest():
    h = hashlib.sha256()
    paths = {p for pat in PATTERNS for p in ROOT.glob(pat)}
    paths.update(price.case_path(rec) for rec in records('x/kg/cases.jsonl'))
    for p in sorted(paths.union(prior.documents(ROOT))):
        h.update(str(p.relative_to(ROOT)).encode() + b'\0')
        h.update(hashlib.sha256(p.read_bytes()).digest())
    return h.hexdigest()


def tokenize(text):
    out = []
    for token in re.findall(r'[\u3400-\u9fff]+|[a-z0-9]+|[α-ω]', text.lower()):
        if '\u3400' <= token[0] <= '\u9fff':
            out.extend(token[i:i+2] for i in range(max(len(token)-1, 1)))
        else:
            out.append(token)
    return ' '.join(out)


def dataset():
    rev = {n['id']: n for n in records('x/rev/tree.jsonl')}
    return obj('x/kg/model.json'), rev, records('x/rev/cuts.jsonl')


def il_parser():
    """Use the IL parser itself. Only the bundled parser is code, *.il stays data."""
    spec = importlib.util.spec_from_file_location("goldbach_il", ROOT / "x/il/il.py")
    parser = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(parser)
    return parser


def il_graph(db=None):
    parser = il_parser()
    if db is not None:
        # Insertion order is the parser's file/line order, including repeated
        # claims. A file appended after connect() belongs to the next snapshot.
        rows = []
        for raw,path in db.execute("select body,path from node where kind='il' order by rowid"):
            name,number = path.rsplit('#L',1)
            rows.append(dict(parser.parse(raw),file=Path(name).name,n=int(number)))
        return parser.graph(rows)
    return parser.graph(list(parser.lines(parser.files([]))))


def populate(db, fingerprint):
    db.executescript("""
        create table meta(hash text);
        create table node(id text primary key,kind text,title text,body text,path text);
        create table edge(a text,rel text,b text,primary key(a,rel,b));
        create index incoming on edge(b);
        create virtual table ft using fts5(id unindexed,title,body);
    """)
    db.execute("insert into meta values(?)", (fingerprint,))
    ids = set()
    edges = set()

    def node(key, kind, title, content, path):
        body = content if isinstance(content, str) else dump(content)
        db.execute("insert into node values(?,?,?,?,?)", (key, kind, title, body, path))
        db.execute("insert into ft values(?,?,?)", (key, tokenize(key+' '+title), tokenize(body)))
        ids.add(key)

    def link(src, rel, *dst):
        edges.update((src, rel, k) for k in dst if k != src)

    cards = records('x/ideas/index.jsonl')
    for c in cards:
        key = c['id']
        node(key, 'card', c['title'], {k: c[k] for k in ('claim','boundary','next','terms','grade')},
             'x/ideas/'+c['path'])
        for e in c['edges']:
            link(key, 'card:'+e['relation'], e['to'])
        link(key, 'cites', *('src:'+x for x in c['sources']))
        link(key, 'detail', *('memo:'+Path(p).stem for p in c['notes']))
    src = 'x/ideas/SOURCES.md'
    for block in re.split(r'<a id="[^"]+"></a>', read(src))[1:]:
        title, body = block.strip().split('\n', 1)
        key = title.split()[1]
        node('src:'+key, 'source', title, body.strip(), src+'#'+key.lower())
    # Sources describe how an estimate could be used. Only logic.program adds rules.
    for paper in records('x/kg/literature.jsonl'):
        name = 'paper:'+paper['id']
        if paper['access'] not in {'text','abstract','preprint','secondary'}:
            raise ValueError('unknown reading status '+name)
        if not paper['url'].startswith('https://') or not paper['gap'].strip():
            raise ValueError('missing source or applicability limit '+name)
        node(name,'paper',paper['title'],paper,paper['url'])
        for role, targets in paper['links'].items():
            if role not in {'input','method','countermodel','limit','lead'}:
                raise ValueError('unknown source role '+role)
            for target in targets:
                link(target,'cites',name)
                link(target,'source:'+role,name)
    for fork in obj('x/ideas/forks.json'):
        key = fork['id']
        node(key, 'fork', fork['title'], fork, 'x/ideas/forks.json')
        link(key, 'branch', *fork['cards'])
        link(key, 'from', *fork['parents'])
        link(key, 'cites', *('src:'+x for x in fork['sources']))

    for pat, prefix in [('x/ideas/notes/*.md','memo:'),('proofs/*.md','proof:'),
                        ('notes/*.md','note:'),('experiments/M*/RESULTS.md',''),
                        ('x/kg/research*.md','kg:')]:
        for path in sorted(ROOT.glob(pat)):
            if path.name == 'log.md':
                continue
            text = path.read_text(encoding='utf-8').strip()
            key = prefix + (path.stem if prefix else path.parent.name)
            node(key, prefix.rstrip(':') or 'experiment', text.split('\n')[0][:130], text,
                 str(path.relative_to(ROOT)))

    upstream = 'x/goldbach-proofs.json'
    info = obj(upstream)
    for row in info['inputs']:
        unit = 'updir:'+str(Path(row['path']).parent)
        if unit not in ids:
            node(unit,'upstream-folder',unit[6:],info['repo'],upstream)
        link('up:'+row['id'],'in-folder',unit)
        node('up:'+row['id'], 'upstream', row['id'], row,
             'https://github.com/'+info['repo']+'/blob/'+row['commit']+'/'+row['path'])

    model, rev, cuts = dataset()
    for key, row in rev.items():
        name = 'rev:'+key
        node(name, 'reverse', row['stmt'][:112], row, 'x/rev/tree.jsonl')
        link(name,'parent', *('rev:'+p for p in row['parents']))
        link(name,'related', *('rev:'+p for p in row.get('related', {})))
        if '.lean' in row['src']:
            for item in info['inputs']:
                filename = Path(item['path']).name
                if filename in row['src']:
                    link(name,'same-filename','up:'+item['id'])
        for m in re.findall(r'[\w.]+\.[\w.]+', row['src']):
            if 'up:'+m in ids:
                link(name,'cites','up:'+m)
    relay.index(ROOT,rev,node,link)
    for row in records('x/rev/laws.jsonl'):
        node('law:'+row['id'], 'law', row['kind'], row, 'x/rev/laws.jsonl')
    final = obj('x/rev/final.json')
    for row in final['cuts']:
        key = 'cut:'+row['id']
        node(key, 'selected', row['cls'], row, 'x/rev/final.json')
        link(key,'open', *('rev:'+p for p in row['leaves']))
        link(key,'conditional', *('rev:'+p.split()[0] for p in row.get('conditional_known', [])))
        near = (row.get('nearest') or {}).get('program', '')
        if near.startswith('cheap_'):
            link(key,'challenge','world:'+near)
    for w in obj('x/rev/worlds.json')['led']:
        key = 'world:'+w['id']
        node(key,'world',w['id'],w,w['file'])
        for rel in ('holds','breaks','cut'):
            link(key,rel,*('rev:'+x for x in w.get(rel) or []))
    for row in final['handoff']:
        key = 'handoff:'+row['id']
        node(key,'handoff',row['leaf'],row,'x/rev/final.json')
        link(key,'target','rev:'+row['leaf'])
    latest = max(row[0] for row in cuts)
    for i, (round_id, leaves, cost, note) in enumerate(cuts,1):
        if round_id == latest:
            name = 'candidate:'+str(i)
            node(name,'candidate',' + '.join(leaves),[cost,note],'x/rev/cuts.jsonl')
            link(name,'open',*('rev:'+x for x in leaves))
    meta = obj('x/rev/meta.json')
    for i, row in enumerate(meta['yield_table'],1):
        node('method:'+str(i),'method',row['op'],row,'x/rev/meta.json')
    bus_links = []
    for line_no, raw_record in enumerate(read('x/bus.jsonl').splitlines(), 1):
        if not raw_record.strip():
            continue
        seq, host, kind, ref, body = json.loads(raw_record)
        name = 'bus:'+str(seq)
        node(name,'bus',host+' '+kind+' '+ref,body,'x/bus.jsonl#L'+str(line_no))
        bus_links.append((name,kind,ref))
        if kind == 'res' and isinstance(body,list) and isinstance(body[-1],dict):
            prev = body[-1].get('from', [])
            for num in prev if isinstance(prev,list) else [prev]:
                if isinstance(num,int) and 'bus:'+str(num) in ids:
                    link(name,'responds','bus:'+str(num))

    for key in ('X03','X05','X06'):
        node(key,'construction',key,read('x/kg/research.md').split('## '+key,1)[1].split('## ',1)[0],
             'x/kg/research.md')
        link(key,'detail','kg:research')
        link(key,'refines',{'X03':'X02','X05':'X04','X06':'X05'}[key])
    for code in ('X01','X02','X04'):
        node(code,'hypothesis',code,model['notes'][code],'x/kg/research.md')
        link(code,'detail','kg:research')
    shift = 'x/kg/research-shift.md'
    sheet = read(shift)
    refs = {'X07':['X06','M43'], 'X08':['X07','M42'], 'X09':['X07','M43','M44'],
            'X10':['X01','X04','X08'], 'X11':['M44','G16'], 'X12':['X11','F01','G02'],
            'X13':['X12','M39','N10']}
    refs.update({'X14':['bus:168','M45','F01','X01','rev:MLB','X08'],
                 'X15':['X14','X08','M45','R11:split']})
    node('R11:split','archive','Real and adversarial roughness split',
         obj('x/rev/gen/R11/x01all.json'),'x/rev/gen/R11/x01all.json')
    link('R11:split','from','bus:168')
    for code,parents in refs.items():
        chunk = sheet.split('## '+code,1)[1].split('## ',1)[0].strip()
        node(code,'hypothesis' if code in model['notes'] else 'construction',
             chunk.splitlines()[0],chunk,shift)
        link(code,'detail','kg:research-shift')
        link(code,'uses',*parents)
    cover = 'x/kg/research-cover.md'
    node('X16','construction','X16 · 多视角共同覆盖',read(cover),cover)
    link('X16','detail','kg:research-cover')
    link('X16','uses','X08','X14','X15','M42','M49','bus:195')
    link('X16','proposes','rev:CV16')
    link('X16','related','rev:REFL','rev:DENh','rev:ATG')
    comb = 'x/kg/research-comb.md'
    node('X17','construction','X17 · 可选择的平移与正超额',read(comb),comb)
    link('X17','detail','kg:research-comb','kg:research-gram-X17')
    link('X17','uses','X16','X14','bus:198','bus:201','bus:202')
    link('X17','proposes','rev:HC17')
    link('X17','related','rev:DCH','rev:MVr')
    link('X17','related','rev:HCforced','rev:HCgram','rev:HCsign','rev:HCswap','rev:DHL','rev:CV1')
    short = 'x/kg/research-short.md'
    node('X18','construction','X18 · 固定窗口与单个截止点',read(short),short)
    link('X18','detail','kg:research-short','kg:research-middle','kg:research-hinge')
    link('X18','uses','X17','bus:206','bus:211','note:14-long-quotient')
    link('X18','proposes','rev:SH18')
    link('X18','related','rev:HLmu','rev:EHf','rev:HCsign','rev:SHwall','rev:SHdrop')
    even = 'x/kg/research-even.md'
    node('X19','construction','X19 · 偶数层与固定区域的异常',read(even),even)
    link('X19','detail','kg:research-even','kg:research-even-bounds','kg:research-even-box')
    link('X19','uses','X01','X18','bus:212','bus:213')
    link('X19','proposes','rev:EV19')
    link('X19','related','rev:SHdrop','rev:EVbox','rev:EVfake')
    link('X19','related','rev:EVtwobox','rev:EVmix')
    mark = 'x/kg/research-mark.md'
    node('X20','construction','X20 · 标记后的同层比较与奇偶参数',read(mark),mark)
    link('X20','detail','kg:research-mark','kg:research-mark-limit','kg:research-mark-step')
    link('X20','detail','kg:research-mark-r19')
    link('X20','related','bus:219','bus:220','rev:ZP','rev:HLCN','rev:RAT19')
    link('rev:RAT19','related','rev:RAT','rev:RATc')
    link('rev:ZP','related','rev:EVanalytic','rev:MKlinear')
    link('rev:HLCN','related','rev:SHJ','rev:MKjump')
    link('X20','uses','X19','X18','bus:214','bus:215','note:15-trajectory')
    link('X20','proposes','rev:MK20')
    link('X20','related','rev:EVtwobox','rev:EVmix','rev:MKrigid','rev:MKjump','rev:MKforced')
    link('rev:MKcenter','related','rev:EVcenter','rev:SHmid')
    link('rev:MKtail','related','rev:EVtail')
    link('rev:MKmacro','related','rev:SHmid','rev:EVcap')
    link('rev:MKlambda','related','rev:FI')
    link('rev:MKrigid','related','rev:EVmix','rev:EVbox')
    link('rev:MKjump','related','rev:SHdrop','rev:EVfake')
    link('rev:MKper','related','rev:EVbias','rev:EVtwobox')
    link('rev:MKlinear','related','rev:MKmove','rev:MKper','rev:MKabs')
    link('rev:MKwitness','related','rev:MKforced','rev:MKjump')
    rows = 'x/kg/research-rows.md'
    node('X21','construction','X21 · 最小因子、稀有余因子与短除数投影',read(rows),rows)
    link('X21','detail','kg:research-rows','kg:research-rows-sieve','kg:research-interval')
    link('X21','uses','X17','X19','X20','M46','M50','bus:221','bus:223','bus:226')
    link('X21','proposes','rev:RF21')
    link('X21','related','rev:LDpp','rev:RFdual','rev:RFrare','rev:RFinterval')
    link('rev:LDpp','related','rev:DHL','rev:RFplain','rev:EVratio')
    link('rev:RFinterval','related','rev:MKcenter','rev:MKtail','rev:ZP')
    link('rev:RFfit','related','rev:RFdual','rev:MNinfo')
    precedent = 'x/kg/research-prior.md'
    node('X23','construction','X23 · 秩响应与有限标记的泊松平滑',read(precedent),precedent)
    link('X23','detail','kg:research-prior')
    link('X23','uses','M53','bus:233','bus:238','tool:X23-prior','tool:X23-poisson')
    link('X23','related','rev:MXpower','rev:MXtrade')
    growth = 'x/kg/research-growth.md'
    node('X24','construction','X24 · 因子首次跨网格复用与换边代价',read(growth),growth)
    link('X24','detail','kg:research-growth')
    link('X24','uses','M55','X16','X22','X23','bus:243','tool:X24-grow',
         'tool:X24-cover','tool:X24-grid','tool:X24-first','tool:X24-orient')
    link('X24','related','rev:CVmix','rev:SCinverse','rev:RFrough','task:witness-change')
    mirror = 'x/kg/research-mirror.md'
    node('X22','construction','X22 · 非最小素因子与同一个 N 下的合数反射',read(mirror),mirror)
    link('X22','detail','kg:research-shell','kg:research-shell-pair','kg:research-mirror','kg:research-inverse')
    link('rev:SCinverse','related','rev:SCbalanced','rev:SCraw','rev:SCparity','rev:SCrect')
    link('rev:SCrect','related','rev:MXtrade','M54','rev:SCcommon')
    link('X22','uses','X21','M50','M53','M54','bus:231','bus:233','bus:235','bus:236')
    link('X22','proposes','rev:SC22')
    link('X22','related','rev:SCpolar','rev:SCparity','rev:SCforced','rev:SCcommon','rev:SClayer')
    link('rev:SCsilent','related','rev:RFdual','rev:RFrough')
    link('rev:SCparity','related','rev:MXtrade','rev:MKrigid','rev:SCdist','rev:SCbalanced')
    link('rev:SCdist','related','rev:SCflip','rev:SCscreen','rev:EVcap')
    link('rev:SClayer','related','rev:SCboth','rev:EVtail')
    rectangle = 'x/kg/research-rectangle.md'
    node('X25','construction','X25 · 固定和的四边形、奇环和指定割',read(rectangle),rectangle)
    link('X25','detail','kg:research-rectangle','kg:research-rectangle-lift','kg:research-rectangle-cost','kg:research-rectangle-odd','kg:research-rectangle-cut')
    link('X25','uses','X22','X23','rev:SCrect','rev:SCinverse','bus:237','bus:242','bus:244')
    link('X25','related','rev:RXzero','rev:RXgcd','rev:RXsign','rev:RXlift','rev:RXcost','rev:RXlong','rev:RXtrim')
    link('X25','proposes','rev:RXcut')
    link('X25','related','rev:RXodd','rev:RXtri','rev:RXmany','rev:RXpsd','rev:RX196')
    link('rev:RXodd','related','rev:RXgcd','rev:SCparity','rev:RXtri','rev:RXmany','M56')
    link('rev:RXfreeze','related','rev:RXsign','rev:RXtrim','rev:SCinverse')
    link('rev:RXmc','related','rev:RXpsd','rev:RX196','rev:SCbalanced','rev:RXodd')
    link('rev:RXzero','related','rev:SCrect','rev:RXlift','rev:RXcost')
    link('rev:RXsign','related','rev:SCparity','rev:RXlift')
    link('rev:RXgcd','related','rev:RXlong','rev:SCinverse')
    link('rev:RXtrim','related','rev:RXcost','rev:RXlong','rev:SCbalanced')
    for i, (head, tail) in enumerate(program(model, rev)):
        name = 'rule:'+str(i)
        loc = 'x/rev/tree.jsonl' if head.startswith('rev:') else 'x/kg/model.json'
        node(name,'rule',head,[head,tail],loc)
        for atom in [head]+tail:
            if atom not in ids:
                node(atom,'atom',atom,model['notes'].get(atom,''),loc)
            if atom.startswith(('o:','c:','k:')):
                link(atom,'premise-of','rev:'+atom[2:])
        link(name,'requires',*tail)
        link(name,'concludes',head)

    for group in obj('x/kg/equations.json'):
        node('eq:'+group['scope'],'equality',group['scope'],group,'x/kg/equations.json')
        link('eq:'+group['scope'],'based-on',*group['refs'])
    # A finite certificate is evidence for its stated table only. Indexing
    # verifies saved algebra, never imports or runs the experiment that made it.
    for case in records('x/kg/cases.jsonl'):
        key = 'case:'+case['id']
        p,cert = price.read_case(case)
        result = price.verify(p,cert)
        evidence = dict(case, status=result['status'],value=result.get('value'),
                        sha256=result['sha256'],supports=sorted(cert['certificate'].get('uses',{})))
        node(key,'certificate',case['title'],evidence,case['src'])
        for source in case['uses']:
            link(key,'uses',source)
        for target in case['targets']:
            link(target,'checks',key)
    # Inspect typed syntax and links without running a stored procedure.
    import procedure
    for name,item in procedure.catalog().items():
        key = 'proc:'+name
        node(key,'procedure',item['title'],item,'x/kg/procedures.jsonl')
        link(key,'uses',*item['uses'])
        for step in item.get('recipe',[]):
            if step[0]=='call':
                link(key,'calls','proc:'+step[1])
        for target in item['targets']:
            link(target,'replay',key)
    for row in records('x/kg/projects.jsonl'):
        key = 'task:'+row['id']
        node(key,'project',row['question'],row,'x/kg/projects.jsonl')
        link(key,'uses',*row['uses'])
        link(key,'target',row['target'])
    # Only explicitly selected task inputs may form a comparison set.
    inputs = {t['id']:set(t['uses']) for t in records('x/kg/projects.jsonl')}
    grouped = set()
    for row in records('x/kg/controls.jsonl'):
        name,controls = row['task'],row['ids']
        if (name in grouped or name not in inputs or not isinstance(controls,list)
                or len(controls)<2 or not all(isinstance(k,str) and k.startswith(('fiber:','case:','proc:'))
                                          and k in inputs[name] for k in controls)
                or len(set(controls))!=len(controls)):
            raise ValueError('invalid comparison group '+name)
        grouped.add(name)
        link('task:'+name,'control',*controls)
    for i, row in enumerate(records('x/kg/events.jsonl'),1):
        key = 'event:'+str(i)
        node(key,'event',row['event'],row,'x/kg/events.jsonl')
        link(key,'updates','task:'+row['id'])
        link(key,'evidence',row['evidence'])
    for row in records('x/kg/ports.jsonl'):
        for rel in ['offers','needs']:
            for tag in row.get(rel,[]):
                tag_id = 'type:'+tag
                if tag_id not in ids:
                    node(tag_id,'interface',tag,tag,'x/kg/ports.jsonl')
                link(row['id'],rel,tag_id)
    gp_tracks = ROOT / 'x/kg/gp/tracks.json'
    if gp_tracks.exists():
        gp = json.loads(gp_tracks.read_text(encoding='utf-8'))
        for t in gp['tracks']:
            node('gp:'+t['id'],'upstream-track',t['title'],t,'x/kg/gp/tracks.json')
        for t in gp['tracks']:
            link('gp:'+t['id'],'feeds',*('gp:'+f for f in t['feeds']))
    for path, kind, pre in (('x/kg/instruments.jsonl','instrument','tool:'),('x/kg/findings.jsonl','finding','find:')):
        if (ROOT / path).exists():
            for row in records(path):
                key = pre + row['id']
                if key in ids:
                    continue
                node(key, kind, (row.get('cls') or row.get('verdict') or '')+' '+row['id'], row, path)
    if (ROOT / 'x/kg/findings.jsonl').exists():
        for row in records('x/kg/findings.jsonl'):
            key = 'find:'+row['id']
            link(key,'lands',*(k for k in ['rev:'+row.get('node','')] if k in ids))
            link(key,'uses',*(k for k in ('tool:'+t for t in row.get('tool','').split()) if k in ids))
            if row['id'].startswith('gp:') and row['id'] in ids:
                link(key,'judges',row['id'])
    coords = records('x/kg/coords.jsonl')
    for row in coords:
        # Opt-in research anchors let a new experiment register without editing atlas.
        if 'anchor' in row:
            anchor = row['anchor']
            name = row['id']
            if not re.fullmatch(r'X\d+',name) or name in ids:
                raise ValueError('invalid research anchor '+name)
            doc = anchor['doc']
            if not re.fullmatch(r'x/kg/research-[\w-]+\.md',doc):
                raise ValueError('invalid research document '+doc)
            node(name,'construction',row['form'],read(doc),doc)
            link(name,'detail','kg:'+Path(doc).stem)
            link(name,'uses',*anchor['uses'])
        key = 'coord:'+row['id']
        node(key,'coord',row.get('cls','')+' '+row['id'],row,'x/kg/coords.jsonl')
        if row['id'] in ids:
            link(key,'locates',row['id'])
        link(key,'exit',*(e for e in row.get('exits',[]) if e in ids))
    il = il_graph()
    raw = {p.name: p.read_text(encoding='utf-8').splitlines() for p in ROOT.glob('x/il/*.il')}
    for key, row in il['nodes'].items():
        line = raw[row['file']][row['n'] - 1]
        node(key,'il',line[:2].strip()+' '+row['claim'][:110],line,
             'x/il/'+row['file']+'#L'+str(row['n']))
        for label in set(re.findall(r'(?<![:\w])(?:[FGNX]\d{2}|M\d{2,3})(?![:\w])|rev:\w+|bus:\d+',line)):
            if label in ids:
                link(key,'about',label)
    for row in coords:
        link('coord:'+row['id'],'evidence',*(e for e in row.get('ev',[]) if e in ids))
    for key, kind, body in db.execute("select id,kind,body from node"):
        if kind in ('memo','note','experiment','source','bus','kg','law','proof'):
            for label in set(re.findall(r'(?<!\w)(?:[FGN]\d{2}|M\d{2,3})(?!\w)',body)):
                if label in ids:
                    link(key,'mentions',label)
            if kind in ('law','kg','memo','note'):
                for label in set(re.findall(r'\b[A-Za-z][A-Za-z0-9_]{2,}\b',body)) & rev.keys():
                    link(key,'mentions','rev:'+label)
    for name, kind, ref in bus_links:
        if ref in ids:
            link(name,kind,ref)
    prior.index(db,ROOT,node,link)
    for a, rel, b in il['edges']:
        if b in ids or rel=='cites':
            link(a, rel, b)
    fibers.index(ROOT,node,link)
    import terms
    terms.index(ROOT,ids,node,link)
    invalid = {x for a,_,b in edges for x in (a,b) if x not in ids}
    if invalid:
        raise ValueError('图中缺少节点 '+str(sorted(invalid)))
    db.executemany('insert into edge values(?,?,?)',sorted(edges))
    db.commit()


def connect(force=False, cache=None):
    # Staging new research changes the tracked document list. Recompute a fresh
    # snapshot once on concurrent edits. Schema and data errors still propagate.
    for _ in range(2):
        db = _snapshot(force,cache)
        if db is not None:
            return db
    raise ValueError('索引输入在两次构建期间均有变化，请重试')


def _snapshot(force,cache):
    cache = Path(cache or HOME / '.cache')
    cache.mkdir(exist_ok=True,parents=True)
    path = cache / 'atlas.db'
    key = digest()
    if not force and path.is_file():
        db = sqlite3.connect(path)
        if db.execute('select hash from meta').fetchone()[0] == key:
            return db
        db.close()
    fd, tmp = tempfile.mkstemp(dir=cache)
    os.close(fd)
    try:
        db = sqlite3.connect(tmp)
        try:
            populate(db,key)
        finally:
            db.close()
        if key != digest():
            return None
        os.replace(tmp,path)
    finally:
        Path(tmp).unlink(missing_ok=True)
    return sqlite3.connect(path)


def source_map(db, key):
    """Report sources at each open premise. Never grant a premise by citation."""
    from logic import Context
    if not db.execute('select 1 from node where id=?',(key,)).fetchone():
        raise ValueError('unknown graph node '+key)
    routes = []
    if key.startswith('rev:'):
        ctx = Context(*dataset())
        if key in ctx.labels:
            routes = [[('rev:'+atom[2:]) if atom[1:2]==':' else atom
                       for atom in sorted(path)] for path in ctx.missing(key)]
    targets = {key} | {k for route in routes for k in route}
    evidence, papers = {}, {}
    for target in sorted(targets):
        hits = []
        for rel,pid,body in db.execute(
                "select e.rel,n.id,n.body from edge e join node n on n.id=e.b "
                "where e.a=? and e.rel like 'source:%' order by e.rel,n.id",(target,)):
            row = json.loads(body)
            hits.append(dict(paper=pid,role=rel.split(':',1)[1]))
            papers[pid] = {k:v for k,v in row.items() if k not in ('links','id')}
        evidence[target] = hits
    comparisons = {t:[v for v, in db.execute(
        "select b from edge where a=? and rel in ('compares','surveyed') order by b",(t,))]
        for t in sorted(targets)}
    return dict(goal=key, missing_routes=routes, evidence=evidence, papers=papers,
                comparisons={t:v for t,v in comparisons.items() if v},
                without_paper=sorted(t for t in targets-{key} if not evidence[t]))


def stats(db):
    return dict(hash=db.execute('select hash from meta').fetchone()[0],
                nodes=db.execute('select count(*) from node').fetchone()[0],
                edges=db.execute('select count(*) from edge').fetchone()[0],
                kinds=dict(db.execute('select kind,count(*) from node group by kind')))


def retrieve(db, query, limit, hops):
    exact = db.execute('select id from node where id=?',(query,)).fetchone()
    if not exact:
        exact = db.execute('select id from node where id=?',('rev:'+query,)).fetchone()
    terms = sorted(set(tokenize(query).split()))
    if exact:
        seeds = [exact[0]]
    elif terms:
        sql = 'select id from ft where ft match ? order by bm25(ft,0,4,1),id limit 16'
        seeds = [v[0] for v in db.execute(sql, (' OR '.join('"'+t+'"' for t in terms),))]
    else:
        return []
    adj = defaultdict(list)
    for a,rel,b in db.execute('select a,rel,b from edge order by a,rel,b'):
        adj[a].append((b,rel))
        adj[b].append((a,'^'+rel))
    scores = Counter({k:1/(i+1) for i,k in enumerate(seeds)})
    paths = {k:[k] for k in seeds}
    strength = dict(scores)
    wave = dict(scores)
    for _ in range(hops):
        future = Counter()
        for k,v in wave.items():
            for z,rel in adj[k]:
                if z in paths[k][::2]:
                    continue
                w = {'mentions':.28,'parent':.65,'cites':.8,'detail':1.35,
                     'target':1.3,'uses':1.2}.get(rel.lstrip('^'),1)
                score = v*.60*w / max(1,len(adj[k]))**.55
                future[z] += score
                if score > strength.get(z,0):
                    paths[z] = paths[k]+[rel,z]
                    strength[z] = score
        scores.update(future)
        wave = future
    results = []
    for k,score in scores.most_common(limit):
        kind,title,body,path = db.execute('select kind,title,body,path from node where id=?',(k,)).fetchone()
        if kind in ('card','fork','project'):
            brief = json.loads(body)
        else:
            pos = max(0,body.lower().find(query.lower())-90)
            brief = body[pos:pos+560]
        results.append(dict(id=k,kind=kind,title=title,via=paths[k],score=round(score,5),
                            path=path,context=brief))
    return results
