"""Read numeric results from recorded JSON, separating the goal from the search domain."""
import hashlib
import json
from pathlib import Path
import math
import re

ROOT=Path(__file__).resolve().parents[2]


def _scalar(v):
    return type(v) in (str,int,bool) or (type(v) is float and math.isfinite(v))


def validate(row):
    if not isinstance(row,dict) or set(row)!={'metric','target','domain','file','sha256','at','value'}:
        raise ValueError('invalid measurement fields')
    if not isinstance(row['metric'],str) or not row['metric'].strip():
        raise ValueError('missing metric')
    if type(row['value']) not in (int,float) or not _scalar(row['value']):
        raise ValueError('expected finite numerical measurement')
    for axis in ['target','domain']:
        d=row[axis]
        if not isinstance(d,dict) or not d or not all(isinstance(k,str) and k.strip()
              and _scalar(v) and str(v).strip() for k,v in d.items()):
            raise ValueError('invalid '+axis)
    if not isinstance(row['file'],str) or not re.fullmatch(
            r'experiments/[MRX][0-9]+/(?:[A-Za-z0-9_-]+/)*[A-Za-z0-9_.-]+[.]json',row['file']):
        raise ValueError('expected an experiment JSON file')
    if not isinstance(row['sha256'],str) or not re.fullmatch('[a-f0-9]{64}',row['sha256']):
        raise ValueError('invalid SHA-256')
    if not isinstance(row['at'],list) or not row['at'] or not all(
            (isinstance(k,str) and k) or (type(k) is int and k>=0) for k in row['at']):
        raise ValueError('invalid measurement key path')


def check(row,root=ROOT):
    validate(row)
    path=root.resolve()/row['file']
    if path.resolve()!=path or not path.is_file():
        raise ValueError('missing or indirect experiment file '+str(row['file']))
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=row['sha256']:
        raise ValueError('changed experiment file '+row['file'])
    v=json.loads(raw)
    for k in row['at']:
        if type(k) is int and isinstance(v,list) and k<len(v):v=v[k]
        elif isinstance(k,str) and isinstance(v,dict) and k in v:v=v[k]
        else:raise ValueError('missing measurement location '+row['file'])
    if type(v)!=type(row['value']) or v!=row['value']:
        raise ValueError('measurement differs from artifact '+row['file'])
    return row


def active(db):
    for k,raw in db.execute("""select id,body from node where kind='knowledge'
           and id not in (select b from edge where rel='supersedes') order by id"""):
        data=json.loads(raw)
        if 'measure' in data:yield k,data['measure']


def audit(db,root=ROOT):
    checked=[]
    for k,row in active(db):
        try:check(row,root)
        except (ValueError,OSError) as exc:raise ValueError(k+' '+str(exc)) from exc
        checked.append(k)
    return dict(verified=len(checked),facts=checked,scope='核对活跃记录的文件摘要、取值路径和数值。数学条件由实验核验。')


def compare(db,left,right,root=ROOT):
    rows=dict(active(db))
    for k in (left,right):
        if k not in rows:raise ValueError('no active measurement '+k)
        check(rows[k],root)
    return contrast(left,right,rows[left],rows[right])


def contrast(left,right,a,b):
    """Compare two measurements already checked in the same snapshot."""
    diff={}
    for axis in ('target','domain'):
        diff[axis]={k:[a[axis].get(k),b[axis].get(k)] for k in sorted(a[axis].keys()|b[axis].keys())
                    if type(a[axis].get(k))!=type(b[axis].get(k)) or a[axis].get(k)!=b[axis].get(k)}
    status=('different_metric' if a['metric']!=b['metric'] else
            'different_target' if diff['target'] else 'different_domain' if diff['domain'] else 'matched')
    return dict(left=left,right=right,status=status,changes=diff,readings=[a,b],
                delta=b['value']-a['value'] if status=='matched' else None,
                scope='只对登记的同目标、同可选范围和同指标计算右减左。个别样本的差值不转移下界。')
