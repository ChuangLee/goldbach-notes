"""Probe a separate snapshot of the atlas. No writes to tracked inputs."""
import json
from pathlib import Path
import sqlite3
import subprocess
import sys

queries = ['哥德巴赫＋二次特征', '任意指定符号', '二次特征', 'Legendre symbols',
           'prescribed patterns', 'Wright', '平方类', '把素数子集写入模数',
           'prescribed Legendre symbols', '给每个素数任取正负号']
root = Path(sys.argv[1]).resolve()


def kg(*args):
    out = subprocess.check_output([sys.executable, '-B', 'x/kg', *args], cwd=root)
    return json.loads(out)


def probe(q):
    prior = kg('prior', q)
    row = kg('think', 'idea', q)
    body = [r[0] for r in row['body']]
    return dict(q=q, hits=prior['hits'], mode=prior['mode'],
                body_size=len(body), selected={key: j+1 for j, key in enumerate(body)
                if key.startswith(('fact:X41-words.', 'fact:X44-audit.', 'paper:X44-wright'))})


def snapshot():
    with sqlite3.connect((root/'x/kg/.cache/atlas.db').as_uri()+'?mode=ro',uri=True) as db:
        def keys(query, *params):
            return [r[0] for r in db.execute(query,params)]
        cards = keys("select id from node where kind in ('paper','work') and "
                     "(body like '%1408.0235%' or title like '%1408.0235%') order by id")
        moves = [list(r) for r in db.execute(
            "select a,rel,b from edge where (a like 'fact:X41-words.%' or "
            "a like 'fact:X44-audit.%') and (rel like 'grow:%' or "
            "(rel='documented-by' and b in ('kg:research-X41-characters','paper:X44-wright'))) order by a,b,rel")]
        words = keys("select id from node where kind in ('survey','kg') and "
                     "(body like '%单独指定大素数上的符号%' or body like '%prescribed patterns Chebotarev%') order by id")
        cross = {}
        if keys("select id from node where id='fact:X41-words.quotient'"):
            cross['from_quotient'] = kg('grow','fact:X41-words.quotient')['reached']
            cross['from_id_to_R20'] = 'il:aca2fc' in json.dumps(kg('prior','X41'))
            cross['from_phrase_to_R20'] = 'il:aca2fc' in json.dumps(kg('think','idea',queries[0]))
        replies = sorted(p.parent.name for p in (root/'experiments').glob('*/team.json')
                         if {'forward','reverse','opponent'} <=
                         set(json.loads(p.read_text()).get('proposals',{})))
        return dict(wright=cards, clues=words, edges=moves, diagnostics=cross,
                    three_proposals=replies, probes=[probe(q) for q in queries])


if __name__=='__main__':
    print(json.dumps(snapshot(), ensure_ascii=False, indent=1))
