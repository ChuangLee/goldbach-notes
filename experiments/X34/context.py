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
    (cache/'X34-context.json').write_text(json.dumps(meta,indent=2)+'\n')


if __name__=='__main__':
    run('--tokens' in sys.argv)
