"""Closed, typed programs over finite observation tables. No dynamic code evaluation."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

import adjacent
import reflection
import price
import weigh
import moments


def encode(value):
    return json.dumps(value,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False)


def digest(value):
    return sha256(encode(value).encode()).hexdigest()


# (input sort, output sort, argument sorts). Only the arithmetic input uses NumPy.
OPS = {
    'bands': ('rows','trial',('sides','reserve','bound','lag','world')),
    'sectors': ('rows','sector_reports',('thresholds','preserve')),
    'binary': ('sector_reports','reading',('mask',)),
    'layers': ('eligible','reading',()),
    **adjacent.OPS,
    **reflection.OPS,
    'panel': ('start','rows',('even',)),
    'key': ('rows','groups',('count',)),
    'split': ('groups','marked',('bound','bound')),
    'flip': ('marked','marked',('eighths',)),
    'control': ('marked','trial',('world',)),
    'forget': ('trial','reports',()),
    'case': ('start','reports',('id',)),
    'filter': ('reports','eligible',('floor',)),
    'couple': ('eligible','costs',()),
    'price': ('costs','reading',()),
    'table': ('start','table',('id',)),
    'drop': ('table','table',('id',)),
    'solve': ('table','reading',()),
    'fiber': ('start','samples',('id',)),
    'project': ('samples','samples',('columns',)),
    'balance': ('samples','pool',()),
    'span': ('pool','pool',('count','stride')),
    'arms': ('pool','reading',('pair',)),
    'invert': ('pool','reading',()),
    'nohit': ('pool','reading',('columns',)),
    'match': ('pool','reading',('count',)),
    'separate': ('samples','reading',()),
}
OPS.update(moments.OPS)
WORLDS = ('real','global','right','avoid')


def accepts(kind,x):
    if kind=='pair':
        return (isinstance(x,list) and len(x)==2 and all(accepts('columns',a) for a in x)
                and 0<len(x[0])==len(x[1]) and set(x[0]).isdisjoint(x[1]))
    if kind in moments.KINDS:
        return moments.accepts(kind,x)
    if kind=='thresholds':
        return isinstance(x,list) and 1<=len(x)<=256 and all(accepts('bound',v) for v in x)
    if kind=='preserve':
        return x in ('real','right','avoid')
    if kind=='mask':
        return isinstance(x,str) and (x=='auto' or (1<=len(x)<=256 and not set(x)-set('01?')))
    if kind in ('sides','reserve','lag'):
        lo,hi = {'sides':(2,16),'reserve':(1,2**20),'lag':(0,2048)}[kind]
        return type(x)==int and lo<=x<=hi
    if kind=='reflectionN':
        return type(x)==int and 4096<=x<=2**25 and x%2==0
    if kind=='roughness':
        return type(x)==int and x in (6,8)
    if kind=='crossbase':
        return type(x)==int and 1<=x<=32768
    if kind=='modulus':
        return type(x)==int and 1<=x<=2**18
    if kind=='width':
        return type(x)==int and 3<=x<=12
    if kind=='period':
        return type(x)==int and 0<=x<=65536
    if kind=='columns':
        return (isinstance(x,list) and all(isinstance(k,str) and k for k in x)
                and len(set(x))==len(x))
    if kind=='id':
        return isinstance(x,str) and bool(x.strip())
    if kind=='world':
        return x in WORLDS
    if type(x)!=int:
        return False
    return {'even':2**23<=x<=2**27 and x%2==0,'count':1<=x<=256,'stride':1<=x<=2**63,
            'bound':13<=x<=4095,'floor':x>=0,'eighths':1<=x<=7}[kind]


def signature(code):
    if not isinstance(code,list) or not 1<=len(code)<=64:
        raise ValueError('expected 1..64 instructions')
    start = previous = None
    for i,instruction in enumerate(code):
        if (not isinstance(instruction,list) or not instruction or
                not isinstance(instruction[0],str) or instruction[0] not in OPS):
            raise ValueError('unknown opcode at '+str(i))
        op,*args = instruction
        src,dst,kinds = OPS[op]
        if len(args)!=len(kinds) or not all(accepts(k,x) for k,x in zip(kinds,args)):
            raise ValueError('invalid arguments to '+op)
        if previous and previous!=src:
            raise ValueError(f'{op} expects {src}, received {previous}')
        start = start or src
        previous = dst
    return [start,previous]


def expand(code,library=None):
    if not isinstance(code,list) or not 1<=len(code)<=64:
        raise ValueError('invalid program size')
    out = []
    for step in code:
        if isinstance(step,list) and step[:1]==['call']:
            if len(step)!=2 or not isinstance(step[1],str) or step[1] not in (library or {}):
                raise ValueError('unknown procedure')
            # Stored procedures are flat. This also rules out cycles.
            body = library[step[1]]
            signature(body)
            out.extend(body)
        else:
            out.append(step)
    if signature(out)!=['start','reading']:
        raise ValueError('expected a complete program from start to reading')
    return out


def substitute(code,fragment,name):
    out = []
    i = 0
    while i<len(code):
        if code[i:i+len(fragment)]==fragment:
            out.append(['call',name])
            i += len(fragment)
        else:
            out.append(code[i])
            i += 1
    return out


def learn(corpus,name='p'):
    """Find a repeated contiguous procedure by actual UTF-8 savings including definition."""
    if not isinstance(corpus,list) or not corpus:
        raise ValueError('need example programs')
    def size(value):
        return len(encode(value).encode())
    original = size(dict(defs={},programs=corpus))
    seen = Counter()
    for code in corpus:
        expand(code)
        seen.update({encode(code[i:j]) for i in range(len(code))
                     for j in range(i+2,len(code)+1) if OPS[code[i][0]][0]!='start'})
    best = dict(defs={},programs=corpus)
    score = original
    for key,count in sorted(seen.items()):
        if count<2:
            continue
        body = json.loads(key)
        result = dict(defs={name:body},programs=[substitute(c,body,name) for c in corpus])
        if size(result)<score:
            best,score = result,size(result)
    if [expand(c,best['defs']) for c in best['programs']]!=corpus:
        raise ValueError('lossy procedure')
    return dict(best,before=original,after=score)


def catalog():
    import atlas
    items = atlas.records('x/kg/procedures.jsonl')
    lib = {}
    for item in items:
        name,body = item['id'],item['body']
        if not accepts('id',name) or name in lib or item['signature']!=signature(body):
            raise ValueError('invalid library item '+str(name))
        if digest(body)!=item['sha256']:
            raise ValueError('changed procedure '+name)
        lib[name] = item
    bodies = {k:v['body'] for k,v in lib.items()}
    for item in items:
        if not item['scope'].strip() or not item['uses']:
            raise ValueError('missing scope or inputs for '+item['id'])
        if 'recipe' in item and expand(item['recipe'],bodies)!=item['body']:
            raise ValueError('recipe and bytecode differ for '+item['id'])
    return lib


def library():
    return {k:r['body'] for k,r in catalog().items()}


def registered(name):
    import atlas
    rec = next((c for c in atlas.records('x/kg/cases.jsonl') if c['id']==name),None)
    if rec is None:
        raise ValueError('missing case '+name)
    problem,cert = price.read_case(rec)
    price.verify(problem,cert)
    return problem


def price_reports(rows,screened=False):
    """Only the two margins and the capacities cross this boundary."""
    out = []
    for key,report in rows:
        if screened:
            # Both marks force their endpoint composite. D11=m11 and
            # D11-D00=row1-col0. On individually feasible reports only
            # D00 can be negative. No search or joint prime flag is needed.
            value = max(0,report['row'][1]-report['col'][0]-report['m'][1][1])
        elif len(report['row'])==len(report['col'])==2:
            value = weigh.margins(report)['pairs']
        else:
            answer = price.solve(report)
            checked = price.verify(report,answer)
            if checked['status']!='optimal':
                raise ValueError('infeasible report')
            amount = Fraction(checked['value'])
            if amount.denominator!=1:
                raise ValueError('nonintegral optimum')
            value = int(amount)
        out.append([key,value])
    return out


def execute(program,lib=None,panels=None,trace=True,specialize=True):
    code = expand(program,lib)
    if code[0][0] in ('hitgrid','middle'):
        return moments.run(code,digest,trace)
    banded = False
    receipt = dict(program=digest(code),world='recorded')
    # No step name or payload is interpreted as Python or as an arbitrary path.
    records = []
    screened = False
    data = None
    for op,*args in code:
        if op in reflection.OPS:
            data = reflection.step(op,args,data,receipt)
        elif op in adjacent.OPS:
            data = adjacent.step(op,args,data,receipt,digest,trace)
            screened = False
        elif op=='panel':
            if panels is None:
                import panels as module
                panels = module.Source(args[0])
            data = panels.rows(args[0])
            receipt['input'] = data.fingerprint
        elif op=='sectors':
            import sectors
            data = sectors.flags(data,*args).reports()
            receipt.update(world=args[-1],reports=digest(data))
        elif op=='binary':
            import sectors
            receipt.update(sectors.binary(data,*args))
            if trace:
                receipt['sectors'] = data
        elif op=='bands':
            import bands
            data = bands.make(panels,data,*args)
            receipt['world'] = args[-1]
            banded = True
        elif op=='key':
            data = data.group(args[0])
        elif op=='split':
            data = data.mark(*args)
            screened = True
        elif op=='flip':
            data = data.flip(args[0])
            screened = False
        elif op=='control':
            receipt['world'] = args[0]
            data = data.rotate(args[0])
            screened = screened and args[0] in ('real','right','avoid')
        elif op=='forget':
            data = data.reports()
            if trace:
                receipt['reports'] = digest(data)
        elif op in ('case','table'):
            p = registered(args[0])
            if p.get('mode','table')!=('margins' if op=='case' else 'table'):
                raise ValueError('wrong case type')
            receipt['input'] = digest(p)
            data = [(0,p)] if op=='case' else p
        elif op=='filter':
            data = [(k,d) for k,d in data if min(d['row']+d['col'])>=0
                    and min(min(row) for row in d['m'])>=args[0]]
            if trace:
                records = data
        elif op=='layers' or (op=='couple' and banded):
            import layers
            priced = [(k,p,layers.solve(p)) for k,p in data]
            data = [(k,out['verified']['value']) for k,p,out in priced]
            receipt['reduction'] = 'layers'
            if op=='layers':
                receipt.update(eligible=len(data),value=sum(v for k,v in data),
                               hits=sum(v>0 for k,v in data),
                               curves=[[k,out['verified']] for k,p,out in priced])
                if trace:
                    receipt['proofs'] = [[k,p,out['certificate']] for k,p,out in priced]
        elif op=='couple':
            receipt['reduction'] = 'screen00' if screened and specialize else 'general'
            data = price_reports(data,screened and specialize)
        elif op=='price':
            receipt.update(eligible=len(data),hits=sum(v>0 for k,v in data),
                           value=sum(v for k,v in data))
            if trace and data:
                i = max(range(len(data)),key=lambda i:data[i][1])
                receipt['example'] = dict(group=data[i][0],problem=records[i][1],value=data[i][1])
        elif op=='drop':
            remaining = [r for r in data['bounds'] if r.get('id')!=args[0]]
            if len(remaining)+1!=len(data['bounds']):
                raise ValueError('expected one matching row')
            data = dict(data,bounds=remaining)
        elif op=='solve':
            s = price.solve(data)
            receipt['verified'] = price.verify(data,s)
            if trace:
                receipt['solution'] = s
        elif op=='fiber':
            data = (args[0],None)
        elif op=='project':
            name,cols = data
            if cols is not None and not set(args[0])<=set(cols):
                raise ValueError('projection cannot restore erased columns')
            data = (name,args[0])
        elif op=='balance':
            from contextlib import closing
            import atlas, fibers, trade
            name,cols = data
            with closing(atlas.connect()) as db:
                panel,receipt['input'] = fibers.load_panel(db,name)
            receipt['panel'] = panel['id']
            data = trade.Pool(panel,cols)
        elif op=='span':
            data.restrict(*args)
        elif op=='arms':
            receipt['verified'] = data.check(args[0])
        elif op in ('nohit','invert'):
            receipt['verified'] = data.nohit(args[0] if args else list(data.rows))
        elif op=='match':
            receipt['verified'] = data.match(args[0])
        elif op=='separate':
            from contextlib import closing
            import atlas
            import fibers
            with closing(atlas.connect()) as db:
                name,cols = data
                receipt['verified'] = fibers.query(db,name,only=cols,minimum=True)
                key = name if name.startswith('fiber:') else 'fiber:'+name
                receipt['input'] = json.loads(db.execute('select body from node where id=?',(key,)).fetchone()[0])['sha256']
    return receipt


def command(source,check=None,induce=False,index=None):
    lib = library()
    if source.startswith('@'):
        if source[1:] not in lib:
            raise ValueError('unknown saved program')
        doc = lib[source[1:]]
        if signature(doc)!=['start','reading']:
            raise ValueError('partial procedure, compose with call before execution')
    else:
        doc = json.load(sys.stdin) if source=='-' else json.loads(Path(source).read_text(encoding='utf-8'))
    if induce:
        if index is not None:
            raise ValueError('select a program after learning')
        return learn(doc)
    if index is not None:
        if (not isinstance(doc,dict) or not isinstance(doc.get('defs'),dict)
                or not isinstance(doc.get('programs'),list) or type(index)!=int
                or not 0<=index<len(doc['programs'])):
            raise ValueError('expected a learned library and a valid zero-based index')
        # The learned bundle is self-contained. Never resolve a missing definition
        # against a similarly named program in a later catalog.
        lib = doc['defs']
        for name,body in lib.items():
            if not accepts('id',name):
                raise ValueError('invalid local name')
            signature(body)
        doc = doc['programs'][index]
    result = execute(doc,lib)
    if check:
        expected = json.loads(Path(check).read_text(encoding='utf-8'))
        if encode(expected)!=encode(result):
            raise ValueError('reading or procedure changed')
        return dict(verified=digest(result))
    return result
