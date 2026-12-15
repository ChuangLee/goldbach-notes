"""Measure and materialize the current live checkout; these outputs are local."""
from contextlib import closing
from hashlib import sha256
import json
import sys

from mine import atlas
import corpus
import kernel
import pack


def run(count=False):
    tok=None
    if count:
        import tiktoken
        tok=tiktoken.get_encoding('o200k_base')
    cache=atlas.HOME/'.cache'
    meta={}
    with closing(atlas.connect()) as graph,closing(corpus.connect(graph)) as db:
        for t,budget in [('front',32000),('core',256000),('claims',640000),('decisions',640000),
                         ('atlas',600000),('all',1800000)]:
            if t in ('claims','decisions'):
                data=pack.decisions(db,graph,budget,t)
                header,rows=pack.read_decisions(data)
            else:
                data=pack.render(db,budget,t)
                header,rows=pack.parse(data)
            raw=data.encode()
            name='X34-'+t+'.txt'
            (cache/name).write_bytes(raw)
            meta[t]=dict(stamp=header['id'],rows=len(rows),bytes=len(raw),sha256=sha256(raw).hexdigest(),
                         o200k_base=len(tok.encode_ordinary(data)) if tok else None)
            print(name,len(rows),len(raw),meta[t]['o200k_base'],flush=True)
        assert len({v['stamp'] for v in meta.values()})==1
        data=kernel.render(graph)
        header,rows=kernel.parse(data)
        raw=data.encode()
        name='X34-mind.txt'
        (cache/name).write_bytes(raw)
        meta['mind']=dict(projection=header['id'],rows=len(rows),bytes=len(raw),sha256=sha256(raw).hexdigest(),
                          counts=header['counts'],links=header['edges'],
                          o200k_base=len(tok.encode_ordinary(data)) if tok else None)
        print(name,len(rows),len(raw),meta['mind']['o200k_base'],flush=True)
        if tok:
            import lexicon
            # The full projection is always emitted above. A smaller reading
            # selection is a separate experiment. Never label it as the full one.
            scopes={'all':data}
            for mode,limit in [('direct',128000),('primary',128000),('tight',120000),('shortest',None)]:
                variants={'direct':['all','text','none'],'primary':['primary'],
                          'tight':['all','primary','text','none'],'shortest':['all']}[mode]
                for scope in variants:
                    if scope not in scopes:
                        scopes[scope]=kernel.render(graph,papers=scope)
                    source=scopes[scope]
                    try:
                        if limit:
                            v=lexicon.fit(source,tok,limit,protect=mode=='direct')
                        else:
                            edges=lexicon.short_edges(source)
                            v=lexicon.train(source,tok,edges=edges,runs=edges,pairs=True,implicit=True)
                    except ValueError as exc:
                        if not str(exc).startswith('no complete variant fits'):
                            raise
                        print(mode,scope,exc,flush=True)
                        continue
                    break
                else:
                    meta[mode]=dict(fits=False,limit=limit,attempts=variants)
                    continue
                selected,members=kernel.parse(source)
                assert kernel.parse(v)==(selected,members)
                body=lexicon.sections(v)[2] if v.startswith('!') else v
                before,after=source.split('\n'),body.split('\n')
                assert len(before)==len(after)
                changed=0
                protect=False
                for a,b in zip(before,after):
                    if a.startswith('>'):
                        protect=a.split()[1].startswith(('il:','fact:'))
                    elif protect and a.partition('\t')[0]!=b.partition('\t')[0]:
                        changed+=1
                raw=v.encode()
                name='X34-'+mode+'.txt'
                (cache/name).write_bytes(raw)
                size=lexicon.sections(v)[0]['size'] if v.startswith('!') else 0
                meta[mode]=dict(projection=selected['id'],papers=scope,counts=selected['counts'],
                                rows=len(members),bytes=len(raw),sha256=sha256(raw).hexdigest(),
                                o200k_base=len(tok.encode_ordinary(v)),dictionary=size,changed_claims=changed)
                print(name,scope,len(members),len(raw),meta[mode]['o200k_base'],size,'changed claims',changed,flush=True)
    (cache/'X34-context.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    run('--tokens' in sys.argv)
