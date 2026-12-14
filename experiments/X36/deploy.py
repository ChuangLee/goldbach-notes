"""Recompile the same 185 requests with the two-way public choice."""
from collections import Counter
import json
from policies import emit,read,mask,exposure,compile_graph,pack,policy
from period import stabilizer,move
from dispatch import choice,A,B
from audit import verify
from visits import collect,calls
import terms


def recompile():
    rules=read('dispatch')['rules']
    main,extra,_=exposure()
    n=len(extra)
    options=[]
    for g in extra:
        u=mask(g)
        d=min(move(mask(g,2),p) for p in stabilizer(u))
        options.append(choice(u,d,rules))
    programs=[[None]*n for _ in range(3)]
    for order in (A,B):
        idx=[i for i,t in enumerate(options) if t==order]
        raw=compile_graph([extra[i] for i in idx],priority=order)[2:]
        for k in range(3):
            for j,i in enumerate(idx):
                programs[k][i]=json.loads(raw[k*len(idx)+j])
    _,entries,nodes=pack(extra,programs)
    for i,r in enumerate(entries):
        r['priority']=options[i]
        for q in r['prices']:
            assert q['loss']==[q['loss'][0]]*4
    print(Counter(options),flush=True)
    return dict(entries=entries,nodes=nodes)


def local(p):
    # Emit just the reachable instructions for this request.
    keep={}
    nodes=[]
    def step(id):
        if id<0:
            return id
        if id not in keep:
            j,i,a,b=p['nodes'][id]
            x,y=step(a),step(b)
            keep[id]=len(nodes)
            nodes.append([j,i,x,y])
        return keep[id]
    return dict(p,root=[step(id) for id in p['root']],nodes=nodes)


def run():
    data=recompile()
    check=verify(data['entries'],data['nodes'])
    grid=read('layouts')
    requests=grid['requests']+grid['overflow']
    active=collect(data,requests)
    old=read('visits')['records']
    weights={}
    witness=None
    report=[]
    for i,(r,t,u) in enumerate(zip(requests,active,old)):
        assert t['answer']==u['answer'] and t['plan']==u['plan']
        c=weights.setdefault(r['mode'],[Counter() for _ in range(3)])
        actual=[]
        for j in range(3):
            for k in (0,1,2,4,5):
                assert t['paths'][t['which'][j][k]]==u['paths'][u['which'][j][k]]
            a,b=calls(t,j,3),calls(u,j,3)
            c[j].update(rows=1,before=len(b),after=len(a),win=int(len(a)<len(b)),
                        loss=int(len(a)>len(b)),changed=int(a!=b))
            if witness is None and r['mode']=='real' and len(a)<len(b):
                p=local(policy(data,t['plan'],j))
                witness=dict(request=dict(r,policy=p),j=j,i=i,old=b,new=a,
                             order=data['entries'][t['plan']]['priority'])
            actual.append(a)
        report.append(actual)
    print(weights)
    print('first win',None if witness is None else [witness['i'],witness['order']])
    emit('deployed',dict(audit=check,totals=weights,paths=report,policies=terms.digest(data),first=witness))


if __name__=='__main__':
    run()
