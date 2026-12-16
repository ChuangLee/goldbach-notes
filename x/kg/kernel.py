"""Context format for exact decision fields, linked to stable original addresses.

IDs and conditions remain text. Only the namespace, repeated labels and
cross-references are shortened. A row number is local to this particular
packet. Decode before looking up a number in another version.
"""
from collections import Counter,defaultdict
from pathlib import Path
import json
import re

import pack
import terms

KINDS=dict(il='il:',knowledge='fact:',paper='paper:',instrument='tool:',
           procedure='proc:',law='law:',term='term:')
GRADE={None:'-', '灵感':'i', '数值':'n','推过':'d','证过':'p'}
REL={'local':'l','boundary':'b','component':'c','rejected':'x','same':'s',
     'implied':'i','lead':'h','analogy':'a'}
ACCESS={'text':'t','abstract':'a','secondary':'s','preprint':'p'}
PAPERS={'all':set(ACCESS),'primary':{'text','preprint','abstract'},
        'text':{'text','preprint'},'none':set()}
STATUS={'new':'n','combo':'c','incremental':'i','unclear':'u'}
GUARD={'by':'b','if':'i','N':'N','tol':'t','scale':'s','dep':'d','was':'w','outcome':'o','verdict':'v'}
STEPS={'derive':'d','branch':'b','translate':'t','break':'x','repair':'r','test':'e',
       'via':'v','source':'s','reply':'a','cites':'c'}


def flip(d):
    return {v:k for k,v in d.items()}


def esc(s):
    return s.replace('\\','\\\\').replace('\r','\\r').replace('\t','\\t').replace('\n','\\n')


def unesc(s):
    return re.sub(r'\\([\\rtn])',lambda m:{'r':'\r','t':'\t','n':'\n','\\':'\\'}[m[1]],s)


def projection(graph,papers='all'):
    """An independent, untruncated set of fields and directed relations."""
    if papers not in PAPERS:
        raise ValueError('unknown paper selection')
    raw=list(graph.execute('select id,kind,body,path from node'))
    inside={k for k,kind,body,path in raw if kind in KINDS
            and (kind!='paper' or json.loads(body)['access'] in PAPERS[papers])}
    groups=defaultdict(list)
    for k,kind,body,path in raw:
        if k not in inside:
            continue
        prefix=KINDS[kind]
        if not k.startswith(prefix):
            raise ValueError('unexpected namespace '+k)
        suffix=k[len(prefix):]
        strip=''
        edges=[]
        order=k
        if kind=='paper':
            obj=json.loads(body)
            val=[obj[a] for a in ('access','borrow','gap')]
        else:
            val=pack.decision(body,kind)
        if kind=='il':
            fields=val[2]
            val[2]={a:v for a,v in fields.items() if a in pack.GUARDS}
            edges=[['via','il:'+u] for u in fields.get('via','').split()]
            edges.extend(['reply','il:'+u] for u in fields.get('re','').split())
            edges.extend(['cites','fact:'+u] for u in fields.get('fact','').split())
            name,at=path.rsplit('#L',1)
            strip=Path(name).stem+' '
            order=int(at)
        elif kind=='knowledge':
            obj=json.loads(body)
            prefix=obj['survey'].replace('survey:','fact:',1)+'.'
            edges=[[s['kind'],s['from']] for s in obj.get('steps',[]) if s['from'] in inside]
            edges.extend(['source',v] for v in obj['sources'] if v in inside)
        elif kind in ('paper','instrument'):
            code=re.match(r'^[MRX]\d+-',suffix)
            if code:
                prefix+=code[0]
        if not k.startswith(prefix) or any(v not in inside for r,v in edges):
            raise ValueError('incomplete projection '+k)
        groups[(kind,prefix,strip)].append((order,k,val,edges))
    return {group:[[k,val,edges] for _,k,val,edges in sorted(groups[group],key=lambda a:a[:2])]
            for group in sorted(groups,key=lambda g:(list(KINDS).index(g[0]),g[1:]))}


def encode_body(kind,val,strip):
    if kind=='il':
        g,s,meta=val
        claim=esc(s[len(strip):]) if s.startswith(strip) else '!'+esc(s)
        if s.startswith(strip) and claim.startswith('!'):
            claim='!'+esc(s)
        return [g+' '+claim]+[GUARD[k]+esc(v) for k,v in sorted(meta.items())]
    if kind=='knowledge':
        grade,rel,claim,scope,retired=val
        out=[GRADE[grade]+REL[rel]+' '+esc(claim),esc(scope)]
        return out+[terms.code(retired)] if retired is not None else out
    if kind=='paper':
        return [ACCESS[val[0]]+' '+esc(val[1]),esc(val[2])]
    if kind=='instrument':
        return [STATUS[val[0]]+' '+esc(val[1])]+([esc(val[2])] if val[2] is not None else [])
    return [terms.code(val)]


def decode_body(kind,body,strip):
    if kind=='il':
        g,s=body[0].split(' ',1)
        return [g,unesc(s[1:]) if s.startswith('!') else strip+unesc(s),
                {flip(GUARD)[v[0]]:unesc(v[1:]) for v in body[1:]}]
    if kind=='knowledge':
        return [flip(GRADE)[body[0][0]],flip(REL)[body[0][1]],unesc(body[0][3:]),unesc(body[1]),
                json.loads(body[2]) if len(body)==3 else None]
    if kind=='paper':
        return [flip(ACCESS)[body[0][0]],unesc(body[0][2:]),unesc(body[1])]
    if kind=='instrument':
        return [flip(STATUS)[body[0][0]],unesc(body[0][2:]),unesc(body[1]) if len(body)==2 else None]
    return json.loads(body[0])


def scope_key(value,seen,slot):
    """A leading '=' escapes itself. Only scopes are interned here."""
    first=seen.setdefault(value,slot)
    if first!=slot and len(value.encode())>len(str(first))+1:
        return '='+str(first)
    return '='+value if value.startswith('=') else value


def expand_scope(value,slots):
    if not value.startswith('='):
        return value
    if value.startswith('=='):
        return value[1:]
    if not re.fullmatch(r'=(0|[1-9]\d*)',value) or int(value[1:]) not in slots:
        raise ValueError('unknown fact scope')
    return slots[int(value[1:])]


def heading(rows,papers='all',reuse=False,scopes=False):
    meta=dict(tier='mind',id=terms.digest(rows),rows=len(rows),
                counts=dict(Counter(flip(KINDS)[k.split(':')[0]+':'] for k,v,e in rows)),
                edges=dict(Counter(r for k,v,edges in rows for r,u in edges)),
                schema='>first0 namespace [IL claim prefix]. suffix SP fields TAB @kind+slot... . IL begins slot+grade, ! skips prefix, w uses slots. slots local. think unpack SLOT < packet, think get ID --raw',
                columns='il grade claim guards. fact grade+rel claim scope [supersedes]. paper access borrow gap. tool status does [src]. proc title scope signature. law g kind law. term op inputs domain out rival evidence',
              grade=flip(GRADE),rel=flip(REL),access=flip(ACCESS),status=flip(STATUS),guard=flip(GUARD),edge=flip(STEPS))
    if reuse:
        meta['same_paper_fields']='=slot copies access, borrow and gap only. ID and edges stay local.'
    if scopes:
        meta['same_scope']='A fact scope =slot copies that earlier scope. == escapes a leading =.'
    if papers!='all':
        if papers not in PAPERS or any(k.startswith('paper:') and v[0] not in PAPERS[papers]
                                       for k,v,_ in rows):
            raise ValueError('wrong paper selection')
        meta.update(papers=papers,omitted=sorted(PAPERS['all']-PAPERS[papers]),
                    expand='Only links inside this selection. think get fact:ID --raw to recover other sources.')
        meta['id']=terms.digest([papers,rows])
    return meta


def render(graph,budget=900000,papers='all'):
    groups=projection(graph,papers)
    rows=[r for block in groups.values() for r in block]
    ordinal={k:i for i,(k,v,e) in enumerate(rows)}
    if len(ordinal)!=len(rows):
        raise ValueError('overlapping original keys')
    # Large bibliographic searches can have thousands of different titles
    # with the same pending verdict. Keep every address and every source edge.
    seen={}
    scopes={}
    header=heading(rows,papers,True,True)
    lines=['#'+terms.code(header)]
    for (kind,prefix,strip),block in groups.items():
        for i,(k,val,edges) in enumerate(block):
            if i%20==0:
                lines.append('>'+str(ordinal[k])+' '+prefix+(' '+strip[:-1] if strip else ''))
            sub=k[len(prefix):]
            if re.search(r'\s',sub) or not sub:
                raise ValueError('unsupported address '+k)
            if kind=='il':
                g,claim,guards=val
                if 'was' in guards:
                    guards=dict(guards,was=' '.join(str(ordinal['il:'+u]) for u in guards['was'].split()))
                # The archive already provides a deterministic content ID. Retain
                # every disambiguating occurrence suffix, not a duplicate hash.
                fields=encode_body(kind,[g,claim,guards],strip)
                fields[0]=str(ordinal[k])+sub[6:]+fields[0]
            else:
                fields=encode_body(kind,val,strip)
                if kind=='knowledge':
                    fields[1]=scope_key(fields[1],scopes,ordinal[k])
                if kind=='paper':
                    first=seen.setdefault(tuple(fields),ordinal[k])
                    if first!=ordinal[k]:
                        fields=['='+str(first)]
                fields[0]=sub+' '+fields[0]
            tail=''.join(STEPS[r]+str(ordinal[v]) for r,v in edges)
            if tail:
                fields.append('@'+tail)
            elif fields[-1].startswith('@'):
                fields.append('@')
            lines.append('\t'.join(fields))
    data='\n'.join(lines)+'\n'
    if len(data.encode())>budget:
        import lexicon
        data=lexicon.shrink(data,protect=True)
    used=len(data.encode())
    if used>budget:
        raise ValueError('mind projection needs '+str(used)+' bytes')
    if parse(data)[1]!=rows:
        raise ValueError('changed decision fields')
    return data


def parse(data):
    try:
        # A token-priced packet can wrap the byte-budgeted projection once.
        for _ in range(2):
            if not data.startswith('!'):
                break
            import lexicon
            data=lexicon.expand(data)
        rows=[]
        scopes={}
        lines=data.split('\n')
        if not lines[0].startswith('#') or lines[-1]:
            raise ValueError('missing packet boundary')
        meta=json.loads(lines[0][1:])
        prefix=None
        if meta['tier']!='mind':
            raise ValueError('wrong schema')
        for line in lines[1:-1]:
            if line.startswith('>') and re.match(r'^>\d+ (?:il|fact|paper|tool|proc|law|term):',line):
                at,prefix,*rest=line[1:].split(' ',2)
                if int(at)!=len(rows):
                    raise ValueError('section index mismatch')
                kind=flip(KINDS)[prefix.split(':')[0]+':']
                strip=rest[0]+' ' if rest else ''
                continue
            if prefix is None:
                raise ValueError('missing namespace')
            if kind=='il':
                match=re.fullmatch(r'(\d+)(@[^ ]+:\d+)?([?+~x!>][0-9]? .+)',line)
                if not match or int(match[1])!=len(rows):
                    raise ValueError('invalid IL slot')
                suffix,s=match[2] or '',match[3]
            else:
                sub,s=line.split(' ',1)
            body=s.split('\t')
            links=[]
            if body[-1].startswith('@'):
                tail=body.pop()[1:]
                parts=re.findall(r'([a-z])([0-9]+)',tail)
                if ''.join(k+i for k,i in parts)!=tail:
                    raise ValueError('invalid short edge')
                links=[[flip(STEPS)[k],int(i)] for k,i in parts]
            if kind=='knowledge' and 'same_scope' in meta:
                body[1]=expand_scope(body[1],scopes)
                scopes[len(rows)]=body[1]
            if kind=='paper' and 'same_paper_fields' in meta and body[0].startswith('='):
                if len(body)!=1 or not re.fullmatch(r'=(0|[1-9]\d*)',body[0]):
                    raise ValueError('invalid paper field reference')
                ref=rows[int(body[0][1:])]
                if not ref[0].startswith('paper:'):
                    raise ValueError('wrong reference kind')
                body=encode_body(kind,ref[1],strip)
            val=decode_body(kind,body,strip)
            if encode_body(kind,val,strip)!=body:
                raise ValueError('noncanonical row')
            if kind=='il':
                sub=terms.parser().lid(val[1])+suffix
            rows.append([prefix+sub,val,links])
        for k,v,edges in rows:
            if k.startswith('il:') and 'was' in v[2]:
                refs=[rows[int(slot)][0] for slot in v[2]['was'].split()]
                if any(not re.fullmatch('il:[0-9a-f]{6}',s) for s in refs):
                    raise ValueError('expected original IL addresses')
                v[2]['was']=' '.join(s[3:] for s in refs)
            for e in edges:
                e[1]=rows[e[1]][0]
        if len({r[0] for r in rows})!=len(rows) or heading(
                rows,meta.get('papers','all'),'same_paper_fields' in meta,'same_scope' in meta)!=meta:
            raise ValueError('missing or modified decision or address')
        return meta,rows
    except (IndexError,KeyError,TypeError,AttributeError) as exc:
        raise ValueError('invalid packet') from exc
