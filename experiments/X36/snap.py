"""Pinned data only. No commands, imports or dependencies from past trees."""
from collections import Counter
from functools import lru_cache
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT/'x/kg'))
sys.path.insert(1,str(HERE.parent/'X34'))
from history import graph
import address
import briefing
import conclusion
import terms


def read(k):
    return json.loads((HERE/(k+'.json')).read_text())


def emit(k,obj):
    f=HERE/(k+'.json')
    data=(terms.code(obj)+'\n').encode()
    if os.getenv('X36_CHECK')=='1':
        if f.read_bytes()!=data:
            raise ValueError('different output '+k)
        print('verified',k,sha256(data).hexdigest()[:16],flush=True)
    else:
        f.write_bytes(data)


def git(*args,stdin=None):
    return subprocess.check_output(['git',*args],input=stdin,cwd=ROOT)


def tree(commit):
    if not re.fullmatch('[0-9a-f]{7,40}',commit):
        raise ValueError('need pinned tree')
    paths=['x/il','x/kg/terms','x/kg/surveys','x/kg/projects.jsonl',
           'x/kg/procedures.jsonl','x/kg/instruments.jsonl']
    files=[]
    for row in git('ls-tree','-rz',commit,'--',*paths).split(b'\0'):
        if row:
            meta,path=row.decode().split('\t',1)
            mode,kind,key=meta.split()
            if kind=='blob' and path.endswith(('.il','.json','.jsonl')):
                files.append((path,key))
    stream=io.BytesIO(git('cat-file','--batch',stdin=''.join(k+'\n' for p,k in files).encode()))
    data={}
    for path,k in files:
        digest,kind,size=stream.readline().decode().strip().split()
        assert digest==k and kind=='blob'
        data[path]=stream.read(int(size)).decode()
        assert stream.read(1)==b'\n'
    assert not stream.read()
    return data


class Snapshot:
    def __init__(self,rev):
        data=tree(rev)
        self.rev=rev
        self.facts={}
        self.groups={}
        self.il=graph(data)['nodes']
        def readall(short,tag):
            return {tag+x['id']:x for x in map(json.loads,filter(str.strip,data.get(
                'x/kg/'+short+'.jsonl','').splitlines()))}
        self.tasks=readall('projects','task:')
        self.actions={**readall('procedures','proc:'),**readall('instruments','tool:')}
        self.owner={k:k.split(':')[1].split('-')[0] for k in self.actions}
        for path,raw in data.items():
            if path.startswith('x/kg/surveys/') and path.endswith('.json'):
                doc=json.loads(raw)
                self.groups[path]=[]
                for j,t in enumerate(doc['facts']):
                    k,f=conclusion.normalize(doc,t)
                    assert k not in self.facts
                    self.facts[k]=f
                    self.groups[path].append((k,address.as_fact(f,Path(path).name,j)))
            if path.startswith('x/kg/terms/') and path.endswith('.jsonl'):
                for s in raw.splitlines():
                    if s.strip():
                        t=json.loads(s)
                        self.actions[t[0]]=t
                        self.owner[t[0]]=Path(path).stem

    def index(self,exclude=None,omit=None):
        keep={k:v for k,v in self.facts.items() if v['survey'][7:].split('-')[0]!=exclude}
        il={k:r for k,r in self.il.items() if r['file']!=str(exclude)+'.il'}
        acts={k:a for k,a in self.actions.items() if self.owner[k]!=exclude}
        tasks={k:d for k,d in self.tasks.items() if d['target']!=exclude and k!=omit}
        return briefing.Index(keep,il,acts,tasks)


@lru_cache(maxsize=2)
def snap(rev):
    return Snapshot(rev)


def charge(data):
    return len(terms.code(data).encode())+1


def role_cases():
    past=read('../X35/entry')
    use=[t[0] for t in past['entry']['run'][:3]]
    wanted=sorted({k for v in past['fused']['proposals'].values() for k in v['reads'] if k.startswith('fact:')})
    assert len(wanted)==4
    idx=snap(past['commit']).index()
    packet=idx.prepare(use)
    seen={r[0] for r in packet['body']}
    old={r[0] for r in past['entry']['body']}
    def complete(keys):
        return [k for k in wanted if briefing.closure([k],idx.links)<=keys]
    return dict(visible=complete(seen),entry=complete(old),fresh=past['entry']['fresh'][1],
                goal=wanted,raw=sorted(set(wanted)&old),bytes=charge(packet),entry_bytes=charge(past['entry']),
                packet=packet,revision=past['commit'],cues=idx.identify(use))


def survey_history():
    commits=git('log','--format=%H','--reverse',read('plan')['base'],'--','x/kg/surveys').decode().split()
    for left,right in zip(commits,commits[1:]):
        yield snap(left),snap(right)
