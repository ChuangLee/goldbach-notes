"""Bounded UTF-8 working set. Each line keeps its own expandable source ID.
Spending a fixed number of bytes on *each* record favors long bibliographies.
Here we reserve one handle per record, then allocate expression bytes jointly.
"""
from collections import Counter
import re
from string import ascii_letters

import attention
from terms import code,decode

CORE = set('adversary atom card certificate construction coord equality experiment fiber finding '
           'hypothesis il instrument knowledge law method paper procedure project proof reading '
           'reverse rule selected survey term world'.split())
FRONT = set('adversary construction coord experiment instrument law procedure project selected term'.split())
WEIGHT = {'knowledge':6,'il':5,'project':6,'instrument':4,'card':4,'reverse':5,
          'rule':2,'paper':3,'term':5,'coord':4,'procedure':3,'world':3}


def clean(s):
    return re.sub(r'\s+',' ',s).strip()


def line(t):
    k,op,args,domain,out,against,via=t
    s=attention.brief(t,650)
    if op.startswith('il.'):
        s=re.sub(r'^\w\d{2,3}\s*:?\s+','',s)
    if op=='atom':
        s=attention.clip(domain,200)
    if op=='paper':
        s=out[1]
    if op in ('project','survey'):
        s=out[0] if isinstance(out,list) else out
    if op=='rule':
        return s,''
    if op.startswith('il.') and isinstance(against,dict):
        against=next((against[a] for a in ('by','was','need','why','settle') if a in against),'')
    note=against or domain
    return clean(s),attention.clip(note,200) if note else ''


def shorten(s,w):
    if len(s.encode())<=w:
        return s
    if w<=2:
        return '~' if w else ''
    return s.encode()[:w-1].decode(errors='ignore').rstrip()+'~'


def excerpt(s,r,w,sign):
    if r and w>=42 and (sign in ('x','!','~') or len(s.encode())+14<w):
        b=w*2//5 if sign in ('x','!','~') else max(0,w-len(s.encode())-1)
        if b>=10:
            return shorten(s,w-b-1)+'|'+shorten(r,b)
    return shorten(s,w)


def render(db,budget=256000,tier='core'):
    """No lossless claim for the synopsis. A too-small request never drops IDs."""
    if tier not in ('front','core','atlas','all'):
        raise ValueError('unknown pack tier')
    rows=[]
    counts=Counter()
    seen=Counter()
    for k,kind,sign,raw,origin in db.execute(
            'select id,kind,sign,t,origin from unit order by kind,id'):
        counts[kind]+=1
        if tier=='front' and kind not in FRONT:
            continue
        if tier=='core' and kind not in CORE:
            continue
        if tier=='atlas' and origin!='atlas':
            continue
        t=decode(raw)
        s,r=line(t)
        if s==k:
            s=''
        seen[kind]+=1
        weight=WEIGHT.get(kind,2)+(3 if sign in ('x','!') else 0)
        if '\t' in k or '\n' in k:
            raise ValueError('pack id contains a record delimiter')
        rows.append((sign+k+'\t',s,r,weight))
    stamp=db.execute('select stamp from meta').fetchone()[0]
    header='#'+code(dict(tier=tier,id=stamp,fields='sign+id TAB text | condition/rival, ~suffix=clipped',
        signs={'x':'rejection','!':'miss/near/equivalent','?':'question','~':'control or limit','.':'other'},
        expand='python3 x/kg think get ID',counts=dict(seen),outside=dict(counts-seen)))+'\n'
    available=budget-len(header.encode())-sum(len(k.encode())+1 for k,*_ in rows)
    minimum=sum(min(8,len(s.encode())) for _,s,r,w in rows)
    if available<minimum:
        # Preserve the whole address of every item. An integer prefix length
        # counts Unicode characters of the previous ID, without its sign.
        from os.path import commonprefix
        meta=decode(header[1:])
        meta['prefix']='sign + prefix length in previous ID + space + suffix TAB excerpt'
        header='#'+code(meta)+'\n'
        compact=[]
        prev=''
        for key,s,r,w in rows:
            k=key[1:-1]
            n=len(commonprefix([prev,k]))
            compact.append((key[0]+str(n)+' '+k[n:]+'\t',s,r,w))
            prev=k
        rows=compact
        available=budget-len(header.encode())-sum(len(k.encode())+1 for k,*_ in rows)
        if available<minimum:
            raise ValueError('not enough room even for handles, minimum '+str(budget-available+minimum))
    # Saturated records pay no further cost. Allocate the surplus proportionally.
    caps=[len(s.encode())+min(200,len(r.encode())+1) if r else len(s.encode()) for _,s,r,_ in rows]
    lo,hi=0,100000
    def lengths(q):
        return [min(c,min(8,len(s.encode()))+w*q//100) for c,(_,s,r,w) in zip(caps,rows)]
    while hi-lo>1:
        p=(lo+hi)//2
        if sum(lengths(p))<=available:
            lo=p
        else:
            hi=p
    text=header+''.join(key+excerpt(s,r,n,key[0])+'\n'
                         for (key,s,r,_),n in zip(rows,lengths(lo)))
    if len(text.encode())>budget:
        raise ValueError('pack overflow')
    return text


def parse(text):
    lines=text.split('\n')
    if not lines[0].startswith('#') or lines[-1]:
        raise ValueError('pack header or tail')
    head=decode(lines[0][1:])
    data={}
    prev=''
    for l in lines[1:-1]:
        k,sep,value=l[1:].partition('\t')
        if not sep:
            raise ValueError('missing record delimiter')
        if 'prefix' in head:
            length,rest=k.split(' ',1)
            n=int(length)
            if str(n)!=length or not 0<=n<=len(prev):
                raise ValueError('invalid common prefix length')
            k=prev=prev[:n]+rest
        if not k or k in data or l[0] not in head['signs']:
            raise ValueError('ambiguous pack record')
        data[k]=(l[0],value)
    if len(data)!=sum(head['counts'].values()):
        raise ValueError('truncated pack')
    return head,data

# A complete, round-trippable projection. It can refuse a byte budget but never
# clips a claim or a falsifier. Source IDs, grades and scopes remain attached.
DECISIONS={'il','knowledge','term','instrument','project','procedure','law','coord'}
CLAIMS={'il','knowledge','instrument','term','procedure','law'}
GUARDS={'by','if','N','tol','scale','dep','was','outcome','verdict'}


def decision(raw,kind):
    import terms
    if kind=='il':
        row=terms.parser().parse(raw)
        f=row['kv']
        return [row['g']+(str(row['bet']) if row['bet'] is not None else ''),
                row['claim'],{k:v for k,v in f.items() if k not in ('src','ev','expect')}]
    r=decode(raw)
    if kind=='knowledge':
        return [r['grade'],r['relation'],r['statement'],r['scope'],r.get('supersedes')]
    if kind=='instrument':
        return [r.get('verdict'),r.get('does'),r.get('src')]
    if kind=='project':
        return [r['target'],r['question'],r['success'],r['stop'],r['reopen']]
    if kind=='procedure':
        return [r['title'],r.get('scope'),r['signature']]
    if kind=='term':
        return r[1:]
    if kind=='coord':
        return [next((r[k] for k in ('form','stmt','why','made','same','real') if k in r),None),r.get('fake')]
    if kind=='law':
        return [r.get('g'),r.get('kind'),r.get('law')]
    raise ValueError('unknown projection '+kind)


def decisions(db,graph,budget,tier='decisions'):
    if tier not in ('claims','decisions'):
        raise ValueError('unknown full-line projection')
    labels=dict(il='grade claim fields_except_src_ev_expect',knowledge='grade relation statement scope supersedes',
                instrument='verdict does src',project='target question success stop reopen',procedure='title scope signature',
                term='op inputs domain out rival evidence',coord='form fake',law='g kind law')
    prefix={'il':'il:','knowledge':'fact:','instrument':'tool:','term':'term:',
            'project':'task:','coord':'coord:','procedure':'proc:','law':'law:'}
    if tier=='claims':
        prefix={k:p for k,p in prefix.items() if k in CLAIMS}
        labels['il']='grade claim '+','.join(sorted(GUARDS))
    data={}
    for k,kind,raw in graph.execute('select id,kind,body from node order by kind,id'):
        if kind in prefix:
            data[k]=decision(raw,kind)
            if tier=='claims' and kind=='il':
                data[k][2]={a:v for a,v in data[k][2].items() if a in GUARDS}
    counts=Counter()
    parts=[]
    for kind,p in prefix.items():
        group=[(k[len(p):],v) for k,v in data.items() if k.startswith(p)]
        counts[kind]=len(group)
        parts.append('>'+p+'\t'+labels[kind])
        parts.extend(key+'\t'+code(v) for key,v in group)
    stamp=db.execute('select stamp from meta').fetchone()[0]
    header=dict(tier=tier,id=stamp,counts=counts,expand='python3 x/kg think get ID --raw',
                fields='>prefix TAB columns, suffix TAB JSON, prefix+suffix restores unit ID',
                other_units=db.execute('select count(*) from unit').fetchone()[0]-len(data))
    text='#'+code(header)+'\n'+'\n'.join(parts)+'\n'
    if len(text.encode())>budget:
        text=fold_decisions(header,prefix,labels,data)
    if len(text.encode())>budget:
        import lexicon
        text=lexicon.shrink(text)
    if len(text.encode())>budget:
        raise ValueError('uncut decisions need '+str(len(text.encode()))+' bytes')
    if read_decisions(text)[1]!=data:
        raise ValueError('decision projection changed during encoding')
    return text


def fold_decisions(header,names,labels,data):
    """Keep the literal format when it fits. Factor repeated labels otherwise.

    Unlike the mind projection, preserve all the requested IL fields, including
    free-form notes, and the full source suffix even for duplicated claims.
    """
    import kernel
    import terms
    keys=sorted({key for k,v in data.items() if k.startswith('il:') for key in v[2]})
    if len(keys)>len(ascii_letters):
        raise ValueError('too many IL keys to fold')
    field=dict(zip(keys,ascii_letters))
    scopes={}
    info=dict(header,fold=1,grade=kernel.flip(kernel.GRADE),rel=kernel.flip(kernel.REL),
              keys=kernel.flip(field),check=terms.digest(data),
              same_scope='Fact scope =N repeats scope at zero-based data row N. == escapes leading =.',
              fields='>prefix TAB columns, suffix TAB body. IL grade SP claim then TAB key+value. '
                     'fact grade+rel SP statement TAB scope [TAB supersedes]. Escaped as in JSON '
                     'for backslash/tab/CR/LF. Other bodies JSON.')
    parts=['#'+code(info)]
    slot=0
    for kind,p in names.items():
        prefix=None
        for k,v in data.items():
            if not k.startswith(p):
                continue
            group=p
            if kind=='knowledge' and '.' in k:
                group=k[:k.rindex('.')+1]
            if prefix!=group:
                parts.append('>'+group+'\t'+labels[kind])
                prefix=group
            if kind=='il':
                g,s,f=v
                body=g+' '+kernel.esc(s)+''.join('\t'+field[key]+kernel.esc(a) for key,a in sorted(f.items()))
            elif kind=='knowledge':
                columns=kernel.encode_body(kind,v,'')
                columns[1]=kernel.scope_key(columns[1],scopes,slot)
                body='\t'.join(columns)
            else:
                body=code(v)
            parts.append(k[len(prefix):]+'\t'+body)
            slot+=1
    return '\n'.join(parts)+'\n'


def unfold_decision(prefix,body,head,scopes,slot):
    import kernel
    if prefix=='il:':
        row,*meta=body.split('\t')
        g,s=row.split(' ',1)
        fields={}
        for pair in meta:
            key=head['keys'].get(pair[:1])
            if not key or key in fields:
                raise ValueError('unknown or repeated IL field')
            fields[key]=kernel.unesc(pair[1:])
        return [g,kernel.unesc(s),fields]
    if prefix.startswith('fact:'):
        fields=body.split('\t')
        if len(fields) not in (2,3):
            raise ValueError('missing fact scope')
        if 'same_scope' in head:
            fields[1]=kernel.expand_scope(fields[1],scopes)
            scopes[slot]=fields[1]
        result=kernel.decode_body('knowledge',fields,'')
        if fields!=kernel.encode_body('knowledge',result,''):
            raise ValueError('invalid fact')
        return result
    return decode(body)


def read_decisions(text):
    if text.startswith('!'):
        import lexicon
        text=lexicon.expand(text)
    lines=text.split('\n')
    if not lines[0].startswith('#') or lines[-1]:
        raise ValueError('missing decision frame')
    head=decode(lines[0][1:])
    if head['tier'] not in ('claims','decisions'):
        raise ValueError('expected decisions')
    entries={}
    scopes={}
    prefix=None
    for line in lines[1:-1]:
        k,body=line.split('\t',1)
        if k.startswith('>'):
            prefix=k[1:]
            continue
        if not prefix or not k or prefix+k in entries:
            raise ValueError('bad or repeated decision')
        row=unfold_decision(prefix,body,head,scopes,len(entries)) if head.get('fold')==1 else decode(body)
        if not isinstance(row,list):
            raise ValueError('malformed decision')
        entries[prefix+k]=row
    if len(entries)!=sum(head['counts'].values()):
        raise ValueError('missing decisions')
    if 'fold' in head:
        import terms
        if head['fold']!=1 or head['check']!=terms.digest(entries):
            raise ValueError('modified decision contents')
    return head,entries
