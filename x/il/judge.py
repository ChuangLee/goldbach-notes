"""Read-only adjudication of integer observations. A missing guard never earns a hit."""
import hashlib
import json
import operator
from pathlib import Path
import re

OPS={'=':operator.eq,'>=':operator.ge,'<=':operator.le,'>':operator.gt,'<':operator.lt}


def at(data,path):
    if not isinstance(path,list):
        raise ValueError('expected key path')
    for k in path:
        if isinstance(data,dict) and type(k)==str and k in data:
            data=data[k]
        elif isinstance(data,list) and type(k)==int and 0<=k<len(data):
            data=data[k]
        else:
            raise ValueError('missing observation '+repr(path))
    return data


def apply(data,rule):
    source=at(data,rule['path'])
    def clauses(items):
        if not isinstance(items,list) or not items:
            raise ValueError('empty test')
        tests=[]
        for path,op,bound in items:
            x=at(source,path)
            if op not in OPS or type(x)!=int or type(bound)!=int:
                raise ValueError('need integer comparison')
            tests.append([path,x,op,bound,OPS[op](x,bound)])
        return tests
    guard=clauses(rule['guard'])
    if not all(row[-1] for row in guard):
        return dict(guard=guard,expect=[],decision='skip')
    expect=clauses(rule['expect'])
    return dict(guard=guard,expect=expect,decision='hit' if all(r[-1] for r in expect) else 'miss')


def audit(root,name,rows):
    if not re.fullmatch('[XMR][0-9]+',name):
        raise ValueError('expected round name')
    base=Path(root).resolve()/'experiments'/name
    def read(leaf):
        if not re.fullmatch('[A-Za-z0-9_-]+[.]json',leaf) or (base/leaf).resolve()!=base/leaf:
            raise ValueError('expected direct JSON artifact')
        return (base/leaf).read_bytes()
    doc=json.loads(read('judge.json'))
    if doc.get('version')!=1 or not doc.get('rules'):
        raise ValueError('invalid rule set')
    hashes={}
    for file,expected in doc['files'].items():
        if hashlib.sha256(read(file)).hexdigest()!=expected:
            raise ValueError('changed plan '+file)
    out={}
    for rule in doc['rules']:
        k=rule['id']
        bets=[r for r in rows if r['id']==k and r['g']=='?']
        if len(bets)!=1 or k in out:
            raise ValueError('missing or duplicate bet '+k)
        r=bets[0]
        raw=json.dumps([r['bet'],r['claim'],r['kv']],sort_keys=True).encode()
        if hashlib.sha256(raw).hexdigest()!=rule['bet'] or not r['kv'].get('settle'):
            raise ValueError('changed bet or guard '+k)
        if rule['plan'] not in doc['files'] or ('experiments/'+name+'/'+rule['plan']) not in r['kv'].get('src','').split():
            raise ValueError('unbound plan '+k)
        f=rule['data']
        raw=read(f)
        hashes[f]=hashlib.sha256(raw).hexdigest()
        result=apply(json.loads(raw),rule)
        recorded=[r['kv'].get('outcome') for r in rows if k in r['kv'].get('was','').split()]
        if recorded and recorded!=[result['decision']]:
            raise ValueError('recorded outcome differs or is ambiguous '+k)
        out[k]=dict(result,recorded=bool(recorded),data=f)
    return dict(round=name,results=out,sha256=hashes)
