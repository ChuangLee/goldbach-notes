"""Reversible token dictionaries for decision packets. Decode needs no tokenizer."""
from collections import defaultdict
import hashlib
import re
import unicodedata

import terms


def addresses():
    """One role letter also carries the thousands part of an absolute slot."""
    from kernel import STEPS
    base=''.join(sorted(STEPS.values()))
    extra=''.join(x for x in 'abcdefghijklmnopqrstuvwxyz' if x not in base)
    n=len(base)
    return [base,base.upper(),extra[:n],extra[:n].upper()]


def recode(data,decode=False,*,wide=False):
    """Leave a whole edge field literal when a destination exceeds the alphabet.

    The compact mapping only produces up to three digits per edge. After
    undoing runs the two field formats are consequently disjoint.
    """
    abc=addresses()
    def change(m):
        r,s=m.groups()
        if decode:
            j=next((i for i,v in enumerate(abc) if r in v),None)
            if j is None or len(s)>3 or (j and len(s)!=3):
                raise ValueError('invalid extended address')
            return abc[0][abc[j].index(r)]+str(1000*j+int(s))
        j=int(s)//1000
        if j>=len(abc):
            raise ValueError('too many slots for short addressing')
        return abc[j][abc[0].index(r)]+s[-3:]
    lines=[]
    for row in data.split('\n'):
        a,v,b=split(row)
        if b and not (wide and wide_field(b)):
            b=re.sub(r'([a-zA-Z])([0-9]+)',change,b)
        lines.append(a+v+b)
    return '\n'.join(lines)


def wide_field(tail):
    return bool(re.search(r'[a-zA-Z](?:[4-9][0-9]{3}|[1-9][0-9]{4})',tail))


def run_field(tail):
    """A token for TAB+role, then one three-digit token per target."""
    if not tail or tail=='\t@' or wide_field(tail):
        return tail
    out=['\t']
    last=None
    for role,num in re.findall('([a-zA-Z])([0-9]+)',tail[2:]):
        if role!=last:
            out.append(role)
            last=role
        out.append(num.zfill(3))
    return ''.join(out)


def run_pattern():
    return re.compile(r'\t(?:['+''.join(addresses())+r'](?:[0-9]{3})+)+$')


def unrun(body,skip):
    """Exceptions point to ordinary final fields resembling a packed edge."""
    if not isinstance(skip,list) or not all(type(k) is int and k>=0 for k in skip):
        raise ValueError('bad edge exceptions')
    pattern=run_pattern()
    low=addresses()[0]
    ignore=set(skip)
    def plain(line,i):
        m=pattern.search(line)
        if not m or i in ignore:
            return line
        out=[line[:m.start()],'\t@']
        for r,nums in re.findall(r'([a-zA-Z])([0-9]+)',m.group()):
            for j in range(0,len(nums),3):
                s=nums[j:j+3]
                out.append(r+(str(int(s)) if r in low else s))
        return ''.join(out)
    return '\n'.join(plain(row,i) for i,row in enumerate(body.split('\n')))


def split(line):
    """Never reassign a slot, edit an address prefix or hide an edge list."""
    head,space,body=line.partition(' ')
    if not space or line.startswith(('#','>')):
        return line,'',''
    text,sep,tail=body.rpartition('\t@')
    return (head+space,text,sep+tail) if sep else (head+space,body,'')


def glyphs(text,tok,mode):
    used=set(text)
    if mode=='number':
        for sep in '§¶¤℃※∆★♪':
            if sep not in used and len(tok.encode_ordinary(sep))==1:
                for i in range(1000):
                    yield sep+str(i).zfill(3)
                return
    if mode!='glyph':
        raise ValueError('expected number or glyph')
    for a,b in [(0x2100,0x2800),(0x3001,0x3100),(0xac00,0xd7a4),(0x4e00,0xa000)]:
        for i in range(a,b):
            c=chr(i)
            if c not in used and unicodedata.category(c)[0] in 'LSN' and len(tok.encode_ordinary(c))==1:
                yield c


def candidates(ids,cost,pairs=False):
    """A repeated span must have a repeated prefix. Extend only surviving spans."""
    width=2 if pairs else 3
    places=defaultdict(list)
    for i,row in enumerate(ids):
        for j in range(len(row)-width+1):
            places[tuple(row[j:j+width])].append((i,j))
    for n in range(width,33):
        later=defaultdict(list)
        for key,at in places.items():
            if len(at)<=1:
                continue
            gain=len(at)*(n-cost)-n-cost-1
            if gain>0:
                yield gain,n,key,at
            for i,j in at:
                if j+n<len(ids[i]):
                    later[key+(ids[i][j+n],)].append((i,j))
        if not later:
            return
        places=later


def segments(lines,protect):
    kind=''
    for line in lines:
        if line.startswith('>'):
            kind=line.split(' ')[1].split(':')[0]
        a,v,b=split(line)
        if protect and kind in ('il','fact') and v:
            claim,tab,v=v.partition('\t')
            a+=claim+tab
        yield a,v,b


def ordinals(body,decode=False):
    """Keep every block origin. Within an IL block infer the next local slot."""
    from kernel import KINDS
    head=re.compile(r'^>([0-9]+) ('+'|'.join(map(re.escape,KINDS.values()))+r')')
    out=[]
    slot=None
    for line in body.split('\n'):
        m=head.match(line)
        if m:
            slot=int(m[1]) if m[2]=='il:' else None
        elif slot is not None and line:
            if decode:
                line=str(slot)+line
            else:
                if not line.startswith(str(slot)):
                    raise ValueError('unexpected IL slot')
                line=line[len(str(slot)):]
                if head.match(line):
                    raise ValueError('IL grade collides with header')
            slot+=1
        out.append(line)
    return '\n'.join(out)


def train(data,tok,mode='glyph',protect=False,edges=False,runs=False,pairs=False,implicit=False):
    """Fit a non-overlapping dictionary on this input, charging its own wire size."""
    wide=edges and any(wide_field(split(line)[2]) for line in data.split('\n'))
    lines=(recode(data,wide=wide) if edges else data).split('\n')
    parts=list(segments(lines,protect))
    rows=[tok.encode_ordinary(v) for a,v,b in parts]
    counts=list(map(len,rows))
    price={'number':2,'glyph':1}[mode]
    codes=glyphs(data,tok,mode)
    marker=next(codes,None)
    choices=sorted(candidates(rows,price,pairs),key=lambda x:(-x[0],-x[1],x[2]))
    replacements=defaultdict(dict)
    occupied=[bytearray(len(v)) for v in rows]
    cache={}
    def raw(z):
        if z not in cache:
            cache[z]=tok.decode_single_token_bytes(z)
        return cache[z]
    def render(i):
        bb=[]
        pos=0
        for j,(n,s) in sorted(replacements[i].items()):
            bb.extend(raw(z) for z in rows[i][pos:j])
            bb.append(s.encode())
            pos=j+n
        bb.extend(raw(z) for z in rows[i][pos:])
        return b''.join(bb).decode()
    table=[]
    for gain,n,key,places in choices:
        if marker is None:
            break
        try:
            phrase=b''.join(map(raw,key)).decode()
        except UnicodeDecodeError:
            continue
        if not phrase.strip():
            continue
        applied=[]
        touched=set()
        for i,j in places:
            if not any(occupied[i][j:j+n]):
                replacements[i][j]=n,marker
                occupied[i][j:j+n]=bytes([1])*n
                applied.append((i,j))
                touched.add(i)
        overhead=len(tok.encode_ordinary(marker+phrase+'\n'))
        accept=False
        if len(applied)*(n-price)>overhead:
            changed={i:len(tok.encode_ordinary(render(i))) for i in touched}
            accept=sum(counts[i]-new for i,new in changed.items())>overhead
        if accept:
            for i,v in changed.items():
                counts[i]=v
            table.append((marker,phrase))
            marker=next(codes,None)
        else:
            for i,j in applied:
                del replacements[i][j]
                occupied[i][j:j+n]=bytes(n)
    if runs and not edges:
        raise ValueError('edge runs need short addresses')
    body='\n'.join(a+render(i)+(run_field(b) if runs else b) for i,(a,v,b) in enumerate(parts))
    head=dict(format='mind-dict/1',size=len(table),width=1 if mode=='glyph' else 4,
              decode='Replace first width chars of each dictionary row in packet by remainder. One pass.',
              sha256=hashlib.sha256(data.encode()).hexdigest())
    if edges:
        head.update(edge_k=addresses(),edge_rule='At @ edges letter column gives original role in row 0, row index adds thousands to slot.')
    if runs:
        pattern=run_pattern()
        skip=[i for i,(a,v,b) in enumerate(parts) if not b and pattern.search(lines[i])]
        head.update(edge_runs=skip,edge_rule='Last TAB field matching (letter (3 digits)+)+ except body lines edge_runs (0-based). Each group repeats role from row 0, letter row adds thousands to each slot.')
    if wide:
        head.update(wide_edges='An @ field with a destination >=4000 is entirely literal.')
    if implicit:
        body=ordinals(body)
        head.update(implicit='IL row slots implicit from >N il: header, increment one per row. Keep grades and @occurrences.')
    packed='!'+terms.code(head)+'\n'+''.join(c+s+'\n' for c,s in table)+body
    if expand(packed)!=data:
        raise ValueError('dictionary failed roundtrip')
    return packed


def sections(text,restore=True):
    first,sep,rest=text.partition('\n')
    if not first.startswith('!') or not sep:
        raise ValueError('missing dictionary header')
    meta=terms.decode(first[1:])
    if not isinstance(meta,dict) or meta.get('format')!='mind-dict/1':
        raise ValueError('invalid dictionary format')
    n,w=meta['size'],meta['width']
    if type(n) is not int or not 0<=n<=10000 or type(w) is not int or w not in (1,4):
        raise ValueError('bad dictionary size')
    data=rest.split('\n',n)
    table={s[:w]:s[w:] for s in data[:-1]}
    if len(table)!=n or any(not s or len(s)>1024 for s in table.values()):
        raise ValueError('invalid dictionary')
    body=data[-1]
    if restore and 'implicit' in meta:
        body=ordinals(body,True)
    return meta,table,body


def expand(text):
    meta,table,body=sections(text)
    if table:
        take=re.compile('|'.join(map(re.escape,table)))
        if any(take.search(s) for s in table.values()):
            raise ValueError('recursive dictionary')
        out=[]
        end=0
        budget=8_000_000
        for m in take.finditer(body):
            piece=table[m[0]]
            budget-=m.start()-end+len(piece)
            if budget<0:
                raise ValueError('packet too large')
            out.extend((body[end:m.start()],piece))
            end=m.end()
        out.append(body[end:])
        body=''.join(out)
    if 'edge_k' in meta:
        if meta['edge_k']!=addresses():
            raise ValueError('invalid address map')
        if 'edge_runs' in meta:
            body=unrun(body,meta['edge_runs'])
        body=recode(body,True,wide='wide_edges' in meta)
    if hashlib.sha256(body.encode()).hexdigest()!=meta['sha256']:
        raise ValueError('dictionary changed decoded data')
    return body


def prefix(text,k):
    """Undo all but the first k entries of a nonrecursive dictionary."""
    info,table,body=sections(text,restore=False)
    if not 0<=k<=len(table):
        raise ValueError('invalid prefix')
    if k==0 and 'edge_k' not in info and 'implicit' not in info:
        return expand(text)
    pairs=list(table.items())
    undo=dict(pairs[k:])
    if undo:
        if info['width']==1:
            body=body.translate(str.maketrans(undo))
        else:
            rule=re.compile('|'.join(map(re.escape,undo)))
            body=rule.sub(lambda m:undo[m[0]],body)
    return ('!'+terms.code(dict(info,size=k))+'\n'+
            ''.join(c+s+'\n' for c,s in pairs[:k])+body)


def short_edges(source):
    """The four groups of short slots price edge destinations, not line numbers.

    A namespace header does not allocate a slot. A packet can also have
    terminal rows past slot 3999 that no encoded relation refers to.
    """
    if source.count('\n')<1000:
        return False
    stop=1000*len(addresses())
    return all(int(index)<stop for line in source.split('\n')
               for index in re.findall(r'[a-z]([0-9]+)',split(line)[2]))


def fit(source,tok,tokens,budget=900000,protect=False):
    """Use the literal input when possible, then preserve complete claim fields.
    Retest the actual serialized cost. Token boundaries change at substitutions.
    """
    if type(tokens) is not int or tokens<1 or budget<1:
        raise ValueError('positive token and byte limits required')
    def fits(data):
        return len(data.encode())<=budget and len(tok.encode_ordinary(data))<=tokens
    if fits(source):
        return source
    tried=[]
    use_edges=source.count('\n')>=1000
    # Prefer short dictionaries and explicit local slots while there is room.
    variants=[(True,False,False),(True,True,False)]
    if use_edges:
        variants.append((True,True,True))
    if not protect:
        variants.append((False,True,use_edges))
    for fixed,pairs,implicit in variants:
        full=train(source,tok,'glyph',fixed,use_edges,runs=use_edges,pairs=pairs,implicit=implicit)
        tried.append([len(tok.encode_ordinary(full)),len(full.encode())])
        if not fits(full):
            continue
        lo=-1
        hi=sections(full)[0]['size']
        best=full
        # An actually feasible upper endpoint is maintained even if substitutions
        # have nonmonotone costs when re-tokenized with the surrounding text.
        while lo+1<hi:
            mid=(lo+hi)//2
            test=prefix(full,mid)
            if fits(test):
                best=test
                hi=mid
            else:
                lo=mid
        if expand(best)!=source or not fits(best):
            raise ValueError('budget or expansion mismatch')
        return best
    raise ValueError('no complete variant fits. Tried [o200k tokens,bytes] '+str(tried)+
                     '. Increase allowance or explicitly select --papers primary, text or none.')


def encoder():
    try:
        import tiktoken
    except ImportError as exc:
        raise ValueError('token pricing requires tiktoken and o200k_base. Plain think pack and unpack use the standard library.') from exc
    return tiktoken.get_encoding('o200k_base')


def shrink(data, protect=False):
    """Byte-only fallback for full packets. Use the existing one-pass dictionary."""
    from collections import Counter
    # Keys absent from the source make the substitution reversible even when a
    # literal contains tabs, punctuation or an address-looking string.
    used = set(data)
    glyphs = (chr(c) for lo,hi in ((0x100,0x800),(0x3400,0x4dc0))
              for c in range(lo,hi) if chr(c) not in used and unicodedata.bidirectional(chr(c)) == 'L'
              and unicodedata.category(chr(c))[0] in 'LN')
    table = []
    protected = list(segments(data.split('\n'), True)) if protect else None
    body = '\n'.join(v for a,v,b in protected) if protect else data
    for width, slots in [(32, 320), (18, 640), (9, 1060), (5, 1360), (3, 1560), (2, 1500)]:
        counts = Counter(body[i:i+width] for i in range(len(body)-width+1))
        candidates = []
        for word, n in counts.items():
            if n < 3 or '\n' in word or any(c not in used for c in word):
                continue
            size = len(word.encode())
            gain = (size-3)*n-size-4
            if gain > 0:
                candidates.append((-gain, word))
        if not candidates:
            continue
        words = {w for _,w in sorted(candidates)[:slots]}
        # Count the non-overlapping occurrences before paying for each symbol.
        def parts():
            i = 0
            while i+width <= len(body):
                w = body[i:i+width]
                if w in words:
                    yield i, w
                    i += width
                else:
                    i += 1
        count = Counter(w for i,w in parts())
        sub = {}
        for w,n in count.items():
            size = len(w.encode())
            if (size-3)*n > size+4:
                marker = next(glyphs, None)
                if not marker:
                    break
                sub[w] = marker
                table.append((marker,w))
        out = []
        start = 0
        for i,w in parts():
            if w in sub:
                out.extend((body[start:i],sub[w]))
                start = i+width
        body = ''.join(out)+body[start:]
    if protected is not None:
        body = '\n'.join(a+v+b for (a,_,b),v in zip(protected,body.split('\n')))
    head = dict(format='mind-dict/1', size=len(table), width=1,
                decode='Replace the first character by the remaining text, once, for every key.',
                sha256=hashlib.sha256(data.encode()).hexdigest())
    packed = '!'+terms.code(head)+'\n'+''.join(c+s+'\n' for c,s in table)+body
    if expand(packed) != data:
        raise ValueError('byte dictionary failed roundtrip')
    return packed if len(packed.encode()) < len(data.encode()) else data
