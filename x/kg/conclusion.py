"""One survey fact, several views. No comparison or search result is a proof rule."""
import json
import re

RELATIONS = ('same','implied','local','component','boundary','analogy','rejected','lead')
GRADES = ('灵感','数值','推过','证过')


def canonical(term):
    """Ordered prefix terms. Rename variables by first use and compose integer matrices."""
    names = {}

    def visit(x):
        if type(x) is int:
            return x
        if isinstance(x,str) and x.strip() and x!='$':
            return names.setdefault(x,'$'+str(len(names))) if x.startswith('$') else x
        if (not isinstance(x,list) or len(x)<2 or not isinstance(x[0],str)
                or not x[0].strip() or x[0].startswith('$')):
            raise ValueError('invalid form term')
        op,*args = x
        if op=='mat':
            if (len(args)!=1 or not isinstance(args[0],list) or not args[0]
                    or not all(isinstance(r,list) and r and len(r)==len(args[0][0])
                               and all(type(v) is int for v in r) for r in args[0])):
                raise ValueError('expected rectangular integer matrix')
            return x
        parts = [visit(a) for a in args]
        if op=='compose' and all(isinstance(a,list) and a[0]=='mat' for a in parts):
            if len(parts)<2:
                raise ValueError('expected at least two matrices')
            matrix = parts[0][1]
            for _,right in parts[1:]:
                if len(matrix[0])!=len(right):
                    raise ValueError('incompatible matrix dimensions')
                matrix = [[sum(i*j for i,j in zip(r,c)) for c in zip(*right)] for r in matrix]
            return ['mat',matrix]
        return [op,*parts]

    if not isinstance(term,list):
        raise ValueError('expected prefix form')
    return visit(term)


def normalize(doc,record):
    """Compile inherited context and comparison inputs once at atlas build time."""
    fid = 'fact:'+doc['id']+'.'+record['id']
    f = dict(scope=doc['scope'],targets=doc['targets'])
    f.update(record)
    if f.get('relation') not in RELATIONS:
        raise ValueError('unknown relation '+fid)
    for field in ('statement','scope','locator'):
        if not isinstance(f.get(field),str) or not f[field].strip():
            raise ValueError(f'{fid}: missing {field}')
    prefix = re.match(r'^\[('+'|'.join(GRADES)+r')(?:\]|[ ，])',f['statement'])
    grade = f.get('grade',prefix[1] if prefix else None)
    if (grade is not None and grade not in GRADES) or (prefix and grade!=prefix[1]):
        raise ValueError('invalid or conflicting grade '+fid)
    f['grade'] = grade
    mapping = f.get('map')
    basis = []
    if isinstance(mapping,dict):
        if set(mapping)!={'from','via'} or not mapping['from']:
            raise ValueError('expected map.from and map.via '+fid)
        basis,mapping = mapping['from'],mapping['via']
        f['map'] = mapping
    if f['relation'] in ('same','implied'):
        if not isinstance(mapping,str) or not mapping.strip():
            raise ValueError('missing variable map '+fid)
    elif 'map' in f:
        raise ValueError('map requires same or implied '+fid)
    sources = f.get('sources',[])
    if 'contrast' in f:
        c = f['contrast']
        if (f['relation'] in ('same','implied') or not isinstance(c,dict)
            or set(c)!={'from','via','delta','test'} or not isinstance(c['from'],list)
            or not c['from'] or not all(isinstance(x,str) and x.startswith('paper:') and x[6:].strip()
                                        for x in c['from'])
            or not all(isinstance(c[k],str) and c[k].strip() for k in ('via','delta','test'))
            or not isinstance(sources,list)):
            raise ValueError('expected contrast.from (papers), via, delta and test '+fid)
        sources = sources+c['from']
    for refs in (sources,basis,f['targets']):
        if not isinstance(refs,list) or not all(isinstance(k,str) and k.strip() for k in refs):
            raise ValueError('expected lists of graph IDs '+fid)
    if fid in basis or fid in sources or not (sources or basis) or not f['targets']:
        raise ValueError('missing or self-referential evidence or targets '+fid)
    if 'basis' in f:
        raise ValueError('use map.from to bind comparison inputs '+fid)
    f['basis'] = list(dict.fromkeys(basis))
    f['sources'] = list(dict.fromkeys(sources+basis))
    if 'form' in f:
        canonical(f['form'])
    return fid,dict(f,date=doc['date'],survey='survey:'+doc['id'])


def view(f):
    return {k:f[k] for k in ('date','survey','grade','relation','statement','scope','locator',
                             'sources','targets','map','basis','form','contrast') if k in f}


def compact(f):
    """Keep the five legacy positions, including scope at index 3 for measurements."""
    row = [f[k] for k in ('date','relation','statement','scope','sources')]
    if 'map' in f:
        row.extend([f['map'],f['basis']])
    if f['grade'] and not f['statement'].startswith('['+f['grade']):
        row[2] = '['+f['grade']+'] '+row[2]
    return row


def candidates(db,query,limit=5):
    """Compare full canonical forms, never scopes. Exclude retired records and self."""
    if limit<1:
        raise ValueError('positive limit required')
    origin = None
    source = None
    if isinstance(query,str) and query.startswith('fact:'):
        origin = query
        row = db.execute("select body from node where id=? and kind='knowledge'",(query,)).fetchone()
        item = json.loads(row[0]) if row else {}
        if 'form' not in item:
            raise ValueError('no form for '+query)
        source = dict(id=origin,**view(item))
        query = item['form']
    key = canonical(query)
    hits = []
    for k,raw in db.execute("""select id,body from node where kind='knowledge'
            and id not in (select b from edge where rel='supersedes') order by id"""):
        if k==origin:
            continue
        f = json.loads(raw)
        if 'form' in f and canonical(f['form'])==key:
            hits.append(dict(id=k,**view(f)))
    return dict(mode='form',source=source,canonical=key,total=len(hits),candidates=hits[:limit])
