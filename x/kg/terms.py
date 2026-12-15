"""One seven-place term for a stored assertion, a question or a finite action.

[id, op, inputs, domain, output-or-parameters, rival, evidence]
inputs are ordered and used together. Evidence is a separate set. Only the
finite, explicitly requested operators below can run. The atlas keeps originals.
"""
import hashlib
import json
import re
from functools import lru_cache

import conclusion
import delta
import dilate

KEYS = ('id','op','inputs','domain','out','rival','evidence')
ARITY = {'branches':1,'layer':1,'encode':1,'revise':1,'balance':0,'recover':2,'channel':1,'stop':1,'circuit':1,'inquire':1,'future':1,'challenge':2,'twins':0,'json':0,'learn':2,'predict':2,'spectrum':1,'fill':1,'basis':1,'literal':0,'assert':0,'reject':0,'ask':0,'bits':0,'take':1,'join':None,
         'exchange':1,'section':1,'activate':2,'congruent':1,'certify':1,'induce':1,'forecast':2,
         'law':1,'repeat':1,'swaplaw':2,'probe':2,'substitute':2,'depth':1,'accepts':1,
         'cues':1,'options':1,'lookup':1,'schedule':1,'select':2,'profile':1,'combine':2,'advance':1,
         'population':1,'order':1,'reply':1,'decode':1,'dilate':1,'minus':2,'dual':1,'effects':2,'separate':2,'distinguish':1,
         'transpose':1,'missing':1,'project':1,'canon':1,'call':1,'edits':1,
         'reach':1,'gap':2,'examine':None,'repair':1,'respond':2,
         'quotient':1,'support':2,'cheapest':1,'guard':2,
         'withdraw':1,'survival':2,'joint':1,
         'closure':1,'retest':2,'resolution':1,'freedom':1,'mixtures':2,
         'tilings':1,'sensor':1,'histogram':1,'continuation':1,'bounded':2,'tailspace':1,
         'intervene':1,'routes':2,'filters':1,'visibility':1,'uncover':2,'census':1,
         'stimulus':1,'identify':2,'copivot':1,'replica':1}


def code(v):
    return json.dumps(v,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False)


def digest(v):
    return hashlib.sha256(code(v).encode()).hexdigest()


def validate(t):
    if not isinstance(t,list) or len(t)!=7:
        raise ValueError('expected '+code(KEYS))
    k,op,inputs,dom,value,rival,via=t
    if not isinstance(k,str) or not re.fullmatch(r'term:[A-Za-z0-9][A-Za-z0-9._-]*',k):
        raise ValueError('invalid term id')
    if not isinstance(op,str) or op not in ARITY or not dom:
        raise ValueError('unknown operation or empty domain '+k)
    for seq in inputs,via:
        if not isinstance(seq,list) or not all(isinstance(x,str) and x and x!=k for x in seq):
            raise ValueError('expected references '+k)
    if len(via)!=len(set(via)):
        raise ValueError('duplicate evidence '+k)
    if (ARITY[op] not in (None,len(inputs)) or (op=='join' and not inputs)
            or (op=='examine' and len(inputs)<2)):
        raise ValueError('arity mismatch '+k)
    if op=='reject' and not rival:
        raise ValueError('missing rejection witness '+k)
    code(t)


def check(native, known):
    done,active=set(),set()
    def visit(k):
        if k in done:
            return
        if k in active:
            raise ValueError('cyclic program '+k)
        if k not in native:
            if k not in known:
                raise ValueError('unresolved term reference '+k)
            return
        active.add(k)
        t=native[k]
        validate(t)
        if k!=t[0]:
            raise ValueError('misbound term '+k)
        for ref in t[2]:
            visit(ref)
        for ref in t[6]:
            if ref not in native and ref not in known:
                raise ValueError('unresolved evidence '+ref)
        active.remove(k)
        done.add(k)
    for k in native:
        visit(k)


def index(root,known,node,link):
    native={}
    for path in sorted((root/'x/kg/terms').glob('*.jsonl')):
        for num,line in enumerate(path.read_text(encoding='utf8').splitlines(),1):
            if not line.strip():
                continue
            t=json.loads(line)
            validate(t)
            k=t[0]
            if k in native or k in known:
                raise ValueError('repeated term '+k)
            native[k]=t
            node(k,'term',t[1]+' '+code(t[3])[:130],t,path.relative_to(root).as_posix()+'#L'+str(num))
            link(k,'input',*t[2])
            link(k,'evidence',*t[6])
    check(native, known)


def decode(s):
    if isinstance(s,str) and s[:1] in ('[','{'):
        try:
            return json.loads(s)
        except ValueError:
            pass
    return s


@lru_cache(maxsize=1)
def parser():
    import atlas
    return atlas.il_parser()


def project(row):
    """Lossless source via id. Inputs never include a mere mention or reference."""
    k,kind,title,body,path = row
    v=decode(body)
    if kind=='term':
        return v
    r=v if isinstance(v,dict) else {}
    args,domain,out,rival,via=[],None,v,None,[]
    op=kind
    if kind=='knowledge':
        op='fact.'+r['relation']
        args,domain,out,via=r['basis'],r['scope'],r['statement'],r['sources']
        if 'form' in r:
            out=[out,r['form']]
        rival=r.get('supersedes')
    elif kind=='il':
        il=parser().parse(body)
        f=il['kv']
        op='il.'+il['g']+('.'+f['outcome'] if 'outcome' in f else '')
        domain={a:f[a] for a in ('if','N','scale','tol','dep') if a in f} or None
        out=il['claim']
        rival={a:f[a] for a in ('by','why','need','settle','verdict','was') if a in f} or None
        via=['fact:'+x for x in f.get('fact','').split()]+['il:'+x for x in f.get('via','').split()]
    elif kind=='paper':
        domain=[r['access'],r['locator']]
        out,rival=[r['title'],r['borrow']],r['gap']
    elif kind=='rule':
        out,args=v
        domain='logic.program'
    elif kind=='reverse':
        op='rev.'+r['st']
        domain=[r['kind'],r.get('pred')]
        out=r['stmt']
        rival=r.get('src') if r['st'] in ('x','n','e') else None
    elif kind in ('world','adversary'):
        domain=r.get('def',r.get('spec',r.get('N')))
        out=r.get('holds') or r.get('respects') or r.get('cut') or v
        rival=r.get('breaks') or r.get('drop')
    elif kind=='coord':
        out=next((r[a] for a in ('form','stmt','why','made','same') if a in r),v)
        domain,rival=r.get('price'),r.get('fake')
    elif kind=='instrument':
        domain,out=r.get('from'),r.get('does',title)
    elif kind=='procedure':
        domain,out,via=[r['signature'],r.get('scope')],r.get('body',r.get('recipe')),r['uses']
    elif kind=='project':
        domain,out=[r['target'],r['world']],r['question']
        rival=[r['stop'],r['reopen']]
        via=r['uses']
    elif kind=='finding':
        op='find.'+r['cls']
        out=r.get('read',title)
        domain=r.get('src')
    elif kind=='card':
        domain,out,rival=r['boundary'],r['claim'],r['next']
    elif kind=='survey':
        domain,out,rival=r['scope'],[r['question'],r['aliases']],r['next']
    elif kind=='work':
        out=r['key']
    elif kind in ('certificate','fiber'):
        domain=r.get('scope')
        out={a:w for a,w in r.items() if a not in ('scope','src','sources')}
    elif kind=='atom':
        out=title
        domain=body or None
    elif kind=='upstream':
        out=r.get('path',title)
    elif kind=='reading':
        domain=r.get('target')
        out=[r.get('label'),r.get('state'),r.get('report')]
        rival=r.get('world')
    elif kind=='law':
        out=r.get('law',v)
        domain=r.get('kind')
    elif kind in ('experiment','kg','reference','memo','note','proof','construction','source'):
        out=title
        domain=path
    return [k,op,args,domain,out,rival,list(dict.fromkeys(via))]


def load(db,k):
    row=db.execute('select id,kind,title,body,path from node where id=?',(k,)).fetchone()
    if not row:
        raise ValueError('unknown term '+k)
    return project(row)


def run_op(t, xs, db):
    name,op,inputs,domain,p,rival,via=t
    if op in ('literal','assert','ask','reject'):
        return p
    if op in ('reach','repair','respond','withdraw','survival','joint','closure','retest',
              'resolution','mixtures','tilings','sensor','histogram','continuation','bounded',
              'tailspace','routes','visibility','uncover','census','identify','replica') and p is not None:
        raise ValueError('unexpected parameter '+op)
    if op in ('copivot','replica'):
        import copivot
        if op=='replica':
            return copivot.replica(xs[0])
        if isinstance(xs[0],dict) and {'summary','tree','frontier'}<=xs[0].keys():
            return copivot.project(xs[0],p)
        return copivot.solve(xs[0],p)
    if op in ('stimulus','identify'):
        import stimulus
        return stimulus.solve(xs[0],p) if op=='stimulus' else stimulus.read(*xs)
    if op in ('visibility','uncover'):
        import visibility
        return (visibility.solve if op=='visibility' else visibility.decode)(*xs)
    if op=='census':
        import atlas,visibility
        if db is None or inputs!=['rev:R0']:
            raise ValueError('expected current rev:R0')
        return visibility.scan(atlas.dataset())
    if op=='filters':
        import filters
        return filters.solve(xs[0],p)
    if op=='routes' and isinstance(xs[0],dict) and 'panels' in xs[0]:
        import filters
        return filters.decode(*xs)
    if op in ('intervene','routes'):
        import intervene
        return intervene.plan(xs[0],p) if op=='intervene' else intervene.decode(*xs)
    if op=='tailspace':
        import tailspace
        return tailspace.solve(*xs)
    if op=='bounded':
        import bounded
        return bounded.solve(*xs)
    if op=='continuation':
        import continuation
        return continuation.solve(*xs)
    if op=='mixtures':
        import mixtures
        return mixtures.solve(*xs)
    if op=='tilings':
        import tilings
        return tilings.solve(*xs)
    if op=='sensor':
        import sensor
        return sensor.solve(*xs)
    if op=='histogram':
        import histogram
        return histogram.solve(*xs)
    if op in ('closure','retest'):
        import recombine
        return (recombine.generate if op=='closure' else recombine.evaluate)(*xs)
    if op=='resolution':
        import resolution
        return resolution.solve(*xs)
    if op=='freedom':
        import independent
        if p not in (None,'exact'):
            raise ValueError('expected null or exact')
        return (independent.solve if p is None else independent.exact)(*xs)
    if op in ('reach','gap','examine'):
        import ability
        if op=='examine':
            return ability.examine(xs,p)
        return ability.reach(xs[0]) if op=='reach' else ability.contrast(*xs,p)
    if op in ('repair','respond'):
        import repair
        return (repair.run if op=='repair' else repair.respond)(*xs)
    if op in ('withdraw','survival','joint'):
        import withdraw
        return {'withdraw':withdraw.solve,'survival':withdraw.play,'joint':withdraw.audit}[op](*xs)
    if op in ('quotient','support','cheapest','guard'):
        import quotient
        if op in ('cheapest','guard'):
            f=quotient.optimize if op=='cheapest' else quotient.guard
            return f(*xs) if p is None else f(*xs,p)
        return (quotient.run if op=='quotient' else quotient.observe)(*xs,p)
    if op=='exchange':
        import exchange
        return exchange.solve(xs[0],p)
    if op in ('section','activate'):
        import section
        return (section.solve if op=='section' else section.replay)(*xs,p)
    if op in ('congruent','certify'):
        import congruent
        return (congruent.solve if op=='congruent' else congruent.certify)(xs[0],p)
    if op in ('induce','forecast'):
        import induce
        if op=='induce':
            return induce.learn(xs[0],p)
        if p is not None or not isinstance(xs[0],dict) or 'program' not in xs[0]:
            raise ValueError('expected an induced program and an unseen projection')
        return induce.predict(xs[0]['program'],xs[1])
    if op in ('law','repeat','swaplaw','probe','substitute','depth','accepts'):
        import higher
        if op in ('swaplaw','probe','depth'):
            if p is not None:
                raise ValueError('unexpected parameter '+op)
            return {'swaplaw':higher.exchange,'depth':higher.report,'probe':higher.probe}[op](*xs)
        if op=='substitute':
            return higher.substitute(*xs,'shared' if p is None else p)
        return {'law':higher.convert,'repeat':higher.fold,'accepts':higher.evaluate}[op](xs[0],p)
    if op=='branches':
        import atlas
        import observer
        if db is None or inputs!=['rev:R0']:
            raise ValueError('expected current rev:R0')
        return observer.branches(atlas.dataset())
    if op=='decode':
        import decode as decoder
        return decoder.solve(xs[0],p)
    if op=='cues':
        import cue
        return cue.solve(xs[0],p)
    if op in ('options','lookup'):
        import options
        return (options.solve if op=='options' else options.lookup)(xs[0],p)
    if op in ('schedule','select','profile','combine','advance'):
        import schedule
        return {'schedule':schedule.solve,'select':schedule.select,'profile':schedule.profile,
                'combine':schedule.combine,'advance':schedule.advance}[op](*xs,p)
    if op in ('population','order','reply'):
        import ordered
        return {'population':ordered.population,'order':ordered.solve,'reply':ordered.reply}[op](xs[0],p)
    if op=='layer':
        import observer
        return observer.solve(xs[0],p)
    if op in ('revise','encode'):
        import pivotal
        if inputs[0]=='term:root':
            import atlas
            import logic
            active=pivotal.checked_context(logic.Context(*atlas.dataset()),'rev:R0')
            if xs[0]!=active:
                raise ValueError('root changed during evaluation')
        if op=='encode':
            import unioncode
            return unioncode.solve(xs[0],p)
        return pivotal.solve(xs[0],p)
    if op=='recover':
        import pivotal
        return pivotal.compare(*xs)
    if op=='balance':
        import balance
        return balance.solve(p)
    if op in ('channel','stop'):
        import channel
        return channel.partition(xs[0]) if op=='channel' else channel.policy(xs[0])
    if op=='circuit':
        import circuit
        return circuit.solve(xs[0])
    if op=='inquire':
        import inquire
        return inquire.solve(xs[0])
    if op=='future':
        import future
        return future.quotient(xs[0],p)
    if op=='twins':
        import spectrum
        return spectrum.twins(p)
    if op in ('spectrum','fill'):
        import spectrum
        if op=='fill':
            return [spectrum.witness(xs[0],q) for q in p]
        return spectrum.create(xs[0])
    if op=='basis':
        import basis
        return basis.dual(xs[0])
    if op=='json':
        return artifact(p)
    if op=='learn':
        return dict(delta.learn(*xs),domain=domain)
    if op=='predict':
        if xs[0].get('domain')!=domain:
            raise ValueError('prediction domain differs from training, use challenge')
        return delta.predict(*xs)
    if op=='challenge':
        return dict(trained=xs[0].get('domain'),target=domain,guesses=delta.predict(*xs))
    if op=='bits':
        return dilate.binary(p)
    if op=='dilate':
        return dilate.compile_changes(xs[0],p['total'],p['scale'])
    if op=='join':
        return xs
    if op=='take':
        x=xs[0]
        if not isinstance(p,list):
            raise ValueError('take expects path array')
        for n in p:
            if not isinstance(x,(list,dict)) or (isinstance(x,list) and
                    (type(n)!=int or not 0<=n<len(x))):
                raise ValueError('bad take path '+name)
            x=x[n]
        return x
    if op=='project':
        return [[r[i] for i in p] for r in xs[0]]
    if op=='canon':
        return conclusion.canonical(xs[0])
    if op=='minus':
        return delta.difference(*xs,limit=20000)
    if op=='dual':
        return [sorted(x) for x in delta.blocker(xs[0],limit=20000)]
    if op=='separate':
        return delta.separate(*xs)
    if op=='effects':
        return delta.effects(*xs)
    if op=='edits':
        return [delta.missing(b,p) for b in xs[0]]
    if op=='distinguish':
        return delta.distinguish(xs[0])
    if op=='transpose':
        if any(len(x)!=len(xs[0][0]) for x in xs[0]):
            raise ValueError('ragged transpose')
        return list(map(list,zip(*xs[0])))
    if op=='missing':
        import atlas
        import logic
        if db is None or not inputs[0].startswith('rev:'):
            raise ValueError('expected current reverse goal')
        return [sorted(s) for s in logic.Context(*atlas.dataset()).missing(inputs[0])]
    if op=='call':
        import procedure
        if db is None or not inputs[0].startswith('proc:'):
            raise ValueError('expected registered procedure')
        return procedure.command('@'+inputs[0][5:])
    raise ValueError('unknown op '+op)


def artifact(param):
    import atlas
    path=param['file']
    if not isinstance(path,str) or not re.fullmatch(
            r'(?:experiments/[A-Za-z0-9_-]+|x/kg/(?:fibers|surveys))/[A-Za-z0-9_.-]+[.]json',path):
        raise ValueError('expected an experiment or graph data file')
    file=atlas.ROOT/path
    if file.resolve()!=file or not file.is_file():
        raise ValueError('missing or indirect artifact '+path)
    data=file.read_bytes()
    if hashlib.sha256(data).hexdigest()!=param['sha256']:
        raise ValueError('changed artifact '+path)
    return json.loads(data)


def evaluate(db,key,extra=(),corpus=None):
    """Pure actions on declared in-edges. Guards and rivals remain on every trace.
    A stored assertion used as data never activates a proof rule.
    """
    local={}
    for t in extra:
        validate(t)
        k=t[0]
        if (k in local or (db is not None and db.execute('select 1 from node where id=?',(k,)).fetchone())
                or (corpus is not None and corpus.execute('select 1 from unit where id=?',(k,)).fetchone())):
            raise ValueError('term shadowing '+k)
        local[k]=t
    if local:
        known={k for k, in db.execute('select id from node')} if db is not None else set()
        if corpus is not None:
            known.update(k for k, in corpus.execute('select id from unit'))
        check(local,known)
    trace={}
    @lru_cache(None)
    def ev(k):
        if k in local:
            t=local[k]
        elif corpus is not None:
            row=corpus.execute('select t from unit where id=?',(k,)).fetchone()
            if not row:
                raise ValueError('unknown term '+k)
            t=decode(row[0])
        else:
            t=load(db,k)
        _,op,inputs,domain,p,rival,via=t
        if k==key and k.startswith('proc:') and op=='procedure':
            # Only an explicitly requested root invokes a saved program.
            # A procedure used as data still supplies its recipe to the parent.
            import procedure
            value=procedure.command('@'+k[5:])
        elif k.startswith('term:'):
            xs=[ev(a) for a in inputs]
            if op in ('learn','predict') and any(trace[i]['domain']!=domain for i in inputs):
                raise ValueError('input domain differs, declare a transfer using challenge')
            value=run_op(t,xs,db)
        else:
            value=p
        trace[k]=dict(op=op,inputs=inputs,domain=domain,rival=rival,evidence=via,
                      term=digest(t),result=digest(value))
        return value
    value=ev(key)
    return dict(id=key,value=value,trace=trace,sha256=digest(trace))


def revision(db,key):
    """Hash the transitive data inputs and interpreter without executing them."""
    import atlas
    inputs={}
    modules={'terms','delta','logic','dilate','basis','future','spectrum','circuit','inquire','channel','pivotal','balance','observer','unioncode','conclusion','minimax','decode','ordered'}
    def include(k):
        if k in inputs:
            return
        t=load(db,k)
        inputs[k]=t
        if k.startswith('proc:'):
            modules.update(['procedure','reflection'])
        if not k.startswith('term:'):
            return
        if t[1]=='json':
            artifact(t[4])
        if t[1] in ('reach','gap','examine','repair','respond'):
            modules.add('ability')
        if t[1] in ('repair','respond'):
            modules.update(['repair','panel'])
        if t[1] in ('withdraw','survival','joint'):
            modules.update(['withdraw','panel'])
        if t[1] in ('intervene','routes','filters'):
            modules.update(['intervene','ability','withdraw','panel'])
        if t[1] in ('routes','filters'):
            modules.add('filters')
        if t[1] in ('closure','retest'):
            modules.update(['ability','recombine','repair','panel'])
        if t[1]=='resolution':
            modules.update(['resolution','quotient'])
        if t[1]=='freedom':
            modules.update(['ability','independent'])
        if t[1] in ('mixtures','continuation','tailspace'):
            modules.update(['ability','mixtures','quotient','panel'])
        if t[1] in ('continuation','tailspace'):
            modules.update(['continuation',t[1]])
        if t[1]=='bounded':
            modules.update(['bounded','ability','quotient'])
        if t[1] in ('tilings','sensor','histogram'):
            modules.update([t[1],'quotient'])
        if t[1]=='histogram':
            modules.update(['ability','tilings','mixtures','panel'])
        if t[1] in ('cheapest','quotient','support','guard'):
            modules.add('quotient')
        if t[1] in ('stimulus','identify'):
            modules.update(['stimulus','intervene','ability'])
        if t[1] in ('copivot','replica'):
            modules.add('copivot')
        if t[1] in ('visibility','census','uncover','stimulus','identify','copivot','replica'):
            modules.update(['visibility','withdraw','panel','observer','logic','pivotal'])
        if t[1] in ('missing','branches','census'):
            inputs['tree']=digest(atlas.dataset())
        if t[1]=='call':
            modules.update(['procedure','reflection'])
        if t[1] in ('schedule','select','profile','combine','advance'):
            modules.add('schedule')
        if t[1]=='cues':
            modules.add('cue')
        if t[1]=='exchange':
            modules.update(['exchange','layers'])
        if t[1] in ('section','activate'):
            modules.update(['section','layers'])
        if t[1] in ('congruent','certify','induce','forecast'):
            modules.add('congruent')
        if t[1] in ('induce','forecast'):
            modules.add('induce')
        if t[1] in ('law','repeat','swaplaw','probe','substitute','depth','accepts'):
            modules.add('higher')
            if t[1]=='probe':
                modules.add('panel')
        if t[1] in ('options','lookup'):
            modules.add('options')
        for a in t[2]:
            include(a)
    include(key)
    return digest([inputs,{mod:hashlib.sha256((atlas.HOME/(mod+'.py')).read_bytes()).hexdigest()
                           for mod in modules}])
