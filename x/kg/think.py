"""Machine interface for named research terms, observations, rivals and actions."""
import argparse
from contextlib import closing
import json
import sys

import atlas
import attention
import basis
import corpus
import delta
import pack
import terms


def arguments(argv):
    p=argparse.ArgumentParser(prog='python3 x/kg think',description=__doc__)
    p.add_argument('action',nargs='?',default='board',help='open, board, blind, horizon, laws, lift, panel, review, novelty, schema, audit, pack, unpack, get, compare, run, prepare, cues, match, idea, read, follow, search or a draft')
    p.add_argument('--turn',type=int,help='draw a different mix for open, before choosing a question')
    p.add_argument('items',nargs='*')
    p.add_argument('--tier',choices=['front','mind','core','claims','decisions','atlas','all'],default='mind')
    p.add_argument('--bytes',type=int)
    p.add_argument('--tokens',type=int,help='price the complete mind packet with o200k_base')
    p.add_argument('--papers',choices=('all','primary','text','none'),
                   help='mind only. primary omits secondary cards. text also omits abstracts. Keeps all IL and fact fields.')
    p.add_argument('--literal-claims',action='store_true',help='keep all IL and fact statements explicit in token mode')
    p.add_argument('--alias',action='append',default=[],help='also search this name, paper or graph ID in idea')
    p.add_argument('--like',help='attach exact change-of-variable candidates for this term, fact, matrix or JSON')
    p.add_argument('--work',help='use prior lines of this IL file as the working context')
    p.add_argument('--read',action='append',default=[],help='earlier il:ID or fact:ID, or an already seen row ID for open')
    p.add_argument('--peer',action='append',default=[],help='earlier uncited thought in this session')
    p.add_argument('-k',type=int,default=5)
    p.add_argument('--raw',action='store_true',help='include original records or the addressed text slice')
    p.add_argument('--program',type=argparse.FileType('r',encoding='utf8'),help='additional term array or -')
    p.add_argument('--compact',action='store_true',help='prepare a literal decision page for unpack')
    p.add_argument('--after',type=argparse.FileType('r',encoding='utf8'),help='prepare the next page after a previous one, or -')
    p.add_argument('--adjacent',action='store_true',help='after the last page include one step of linked judgments')
    p.add_argument('--force',action='store_true')
    return p.parse_args(argv)


def materialize(db,graph,key,raw):
    if '@' in key and key.startswith('file:') and not db.execute(
            'select 1 from files where path=?',(key[5:],)).fetchone():
        key,lo=key.rsplit('@',1)
        lo=int(lo)
    else:
        lo=0
    r=corpus.show(db,key)
    if not raw:
        return r
    source=graph.execute('select body from node where id=?',(key,)).fetchone()
    if source:
        r['raw']=source[0]
    else:
        name=r['path'].split('#L')[0]
        fp,fmt=db.execute('select sha,kind from files where path=?',(name,)).fetchone()
        src,_=corpus.source(atlas.ROOT,name)
        if corpus.sha(src)!=fp:
            raise ValueError('stale document '+name)
        if fmt!='text':
            r['raw']=None
        elif key.startswith('fn:'):
            f=r['term'][4]
            r['raw']=''.join(src.decode().splitlines(keepends=True)[f['start']-1:f['end']])
        elif key.startswith('mat:'):
            r['raw']=src.decode().splitlines()[r['term'][4]['line']-1]
        else:
            row=db.execute('select hi from spans where path=? and lo=?',(name,lo)).fetchone()
            if not row:
                raise ValueError('not a span boundary')
            r['raw']=src[lo:row[0]].decode()
            r['next']=key+'@'+str(row[0]) if row[0]<len(src) else None
    return r


def contrast(db,ids):
    if len(ids)<2 or len(ids)!=len(set(ids)):
        raise ValueError('compare at least two different IDs')
    rows=[corpus.get(db,k) for k in ids]
    vals=[list(map(terms.code,t[1:6])) for t in rows]
    on=delta.distinguish(vals)
    return dict(ids=ids,fields=terms.KEYS[1:6],same_fields=on['same'],
                tests=[[terms.KEYS[j+1] for j in u] for u in on['tests']],
                rivals=[delta.separate(v,[(ids[j],w) for j,w in enumerate(vals) if i!=j])
                        for i,v in enumerate(vals)],terms=rows)


def board(db,graph):
    import pulse
    view=pulse.frame(graph)
    header=view['header']
    count=dict(db.execute('select kind,count(*) from unit group by kind'))
    frontier=terms.evaluate(graph,'term:root')['value']
    negative=list(db.execute("select id from unit where sign='x' order by id"))
    return dict(agenda=header.get('agenda'),selected=header.get('focus'),
                open_routes=len(frontier),unit_counts=count,negative=len(negative),fields=terms.KEYS,
                entry=['think open','think horizon','think laws','think lift experiments/X46/example.json','think panel -','think review','think novelty ROUND','think idea DRAFT --work ROUND --alias NAME','think run proc:X30-join','think schema','think pack --tier front','think pack --tier mind','think pack --papers none --tokens 128000','think unpack SLOT < packet',
                       'think blind','think blind together','think blind visible','think blind force','think blind -','think pack --tier claims','think pack --tier core',
                       'think read DRAFT --work ROUND','think follow ID','think search DRAFT --work ROUND --peer PRIOR','think get ID --raw','think compare ID ID',
                       'think match term:inverse','think run term:root','think run term:refine',
                       'think run term:branch-summary','think run term:now','think run term:tree-state',
                       'think run term:paid','think run term:branch-question','think run term:branch-cost',
                       'think prepare --compact term:physical term:head-exception term:hierarchy',
                       'think prepare --after PAGE','think prepare --after LAST --adjacent',
                       'think cues term:physical term:head-exception','think run term:reader-keys',
                       'think run term:low-priority','think run term:borrow','think run term:query',
                       'state action-equivalence','think audit'])


def match(graph,db,subject):
    if subject.startswith('term:'):
        result=terms.evaluate(graph,subject,corpus=db)
        return dict(basis.search(db,result['value']),input=subject,trace=result['sha256'])
    if subject.startswith('fact:'):
        record=corpus.get(db,subject)
        if not isinstance(record[4],list):
            raise ValueError('fact has no structural form')
        return dict(basis.search(db,dict(form=record[4][1])),input=subject)
    if subject.startswith('mat:'):
        return dict(basis.search(db,corpus.get(db,subject)[4]),input=subject)
    return basis.search(db,json.loads(subject))


def main(argv):
    a=arguments(argv)
    if a.turn is not None and a.action!='open':
        raise ValueError('--turn is for open')
    if a.tokens is not None and (a.action!='pack' or a.tier!='mind'):
        raise ValueError('--tokens is for think pack --tier mind')
    if a.papers is not None and (a.action!='pack' or a.tier!='mind'):
        raise ValueError('--papers is for think pack --tier mind')
    if a.literal_claims and a.tokens is None:
        raise ValueError('--literal-claims requires --tokens')
    if a.program and a.action!='run':
        raise ValueError('--program is for run')
    if (a.compact or a.after) and a.action!='prepare':
        raise ValueError('--compact and --after are for prepare')
    if a.adjacent and not a.after:
        raise ValueError('--adjacent needs --after the last page of prepare')
    if (a.like or a.alias) and a.action!='idea':
        raise ValueError('--alias and --like are for think idea')
    if a.action=='review':
        import review
        card=review.main(a.items)
        if len(a.items)==1 or (len(a.items)==2 and a.items[0]!='-' and a.items[1]=='fuse'):
            import novelty
            with closing(atlas.connect()) as graph:
                card['novelty']=novelty.reports(graph,card['id'])
        return card
    if a.action=='blind':
        import blind
        return blind.main(a.items)
    if a.action=='panel':
        if len(a.items)!=1:
            raise ValueError('panel takes one JSON file or - for stdin')
        import panel
        return panel.main(a.items[0])
    if a.action=='lift':
        if len(a.items)!=1:
            raise ValueError('lift takes one measurement JSON file or - for stdin')
        import amplify
        return amplify.main(a.items[0])
    if a.action=='unpack':
        import kernel
        import pages
        text=sys.stdin.read()
        if text.startswith(pages.MAGIC):
            if a.items:
                raise ValueError('unpack the whole decision page to keep its corrections visible')
            return pages.unpack(text)
        head,rows=kernel.parse(text)
        if a.items:
            index={r[0]:i for i,r in enumerate(rows)}
            def resolve(s):
                i=int(s) if s.isdecimal() else index.get(s,-1)
                if not 0<=i<len(rows):
                    raise ValueError('unknown slot or key '+s)
                return [i,*rows[i]]
            return dict(id=head['id'],selected=[resolve(s) for s in a.items])
        return dict(header=head,rows=rows)
    if a.action=='schema':
        spec=json.loads((atlas.HOME/'operations.json').read_text())
        if set(spec['operations'])!=set(terms.ARITY):
            raise ValueError('incomplete operation registry')
        return dict(spec,arity=terms.ARITY)
    with closing(atlas.connect()) as graph:
        if a.action=='novelty':
            import novelty
            if len(a.items)!=1:
                raise ValueError('novelty expects a survey ID or round')
            return novelty.reports(graph,a.items[0])
        if a.action=='laws':
            import higher
            return higher.scan(graph,a.items)
        if a.action=='open':
            import opening
            if a.items:
                raise ValueError('open precedes the question. Use think idea DRAFT for a specific draft')
            return opening.render(graph,32000 if a.bytes is None else a.bytes,a.turn,a.read)
        if a.action=='horizon':
            import horizon
            if a.items:
                raise ValueError('use think idea for a specific draft')
            return horizon.board(graph)
        if a.action=='pack' and a.tier=='mind':
            import kernel
            budget=a.bytes if a.bytes is not None else 900000
            scope=a.papers or 'all'
            if a.tokens is not None:
                import lexicon
                return lexicon.fit(kernel.render(graph,8_000_000,scope),lexicon.encoder(),a.tokens,
                                   budget,a.literal_claims)
            return kernel.render(graph,budget,scope)
        if a.action in ('prepare','cues'):
            import briefing
            if a.compact or a.after:
                import pages
                last=a.after.read() if a.after else None
                decoded=pages.unpack(last) if last is not None else {}
                actions=a.items or decoded.get('use',[])
                expand=a.adjacent or decoded.get('adjacent',False)
                book=pages.Book(briefing.live(graph),actions,adjacent=expand)
                return book.page(a.bytes if a.bytes is not None else 4096,last)
            return briefing.live(graph).prepare(a.items,a.bytes if a.bytes is not None else 4096,a.action=='cues')
        if a.action in ('read','follow'):
            import reading
            if a.action=='read':
                return reading.spend(graph,' '.join(a.items),a.work,a.peer,a.read,
                                     a.bytes if a.bytes is not None else 6000,a.k)
            if not a.items or any(not graph.execute('select 1 from node where id=?',(k,)).fetchone() for k in a.items):
                raise ValueError('follow expects known graph addresses')
            return reading.expand(graph,a.items)
        if a.action=='run':
            if len(a.items)!=1:
                raise ValueError('run needs a term ID')
            extra=json.load(a.program) if a.program else []
            if extra or a.items[0].startswith(('file:','mat:','fn:')):
                with closing(corpus.connect(graph)) as db:
                    return terms.evaluate(graph,a.items[0],extra,db)
            return terms.evaluate(graph,a.items[0],extra)
        with closing(corpus.connect(graph,force=a.force)) as db:
            if a.action=='audit':
                return corpus.audit(db,graph)
            if a.action=='get':
                if not a.items:
                    raise ValueError('get needs IDs')
                return [materialize(db,graph,key,a.raw) for key in a.items]
            if a.action=='compare':
                return contrast(db,a.items)
            if a.action=='pack':
                if a.tier in ('decisions','claims'):
                    return pack.decisions(db,graph,a.bytes if a.bytes is not None else 640000,a.tier)
                limits=dict(front=32000,core=256000,atlas=600000,all=1800000)
                return pack.render(db,a.bytes if a.bytes is not None else limits[a.tier],a.tier)
            if a.action=='match':
                if len(a.items)!=1:
                    raise ValueError('expected a term, fact, matrix ID or a JSON object')
                return match(graph,db,a.items[0])
            if a.action=='idea':
                import idea
                shape=match(graph,db,a.like) if a.like else None
                return idea.compose(graph,db,' '.join(a.items),a.work,a.peer,a.read,a.alias,shape,
                                    a.bytes if a.bytes is not None else 10000,a.k)
            if a.action=='board':
                return board(db,graph)
            q=' '.join(([] if a.action=='search' else [a.action])+a.items)
            session=None
            if a.work or a.read:
                import experience
                session=experience.resume(graph,a.work,q,a.peer,a.read,min(5,a.k))
            return attention.Search(db).focus(q,a.bytes if a.bytes is not None else 6000,a.k,a.peer,session)


def command(argv):
    result=main(argv)
    if isinstance(result,str):
        sys.stdout.write(result)
    else:
        print(terms.code(result))
    if isinstance(result,dict) and result.get('ok') is False:
        return 1
    return 0
