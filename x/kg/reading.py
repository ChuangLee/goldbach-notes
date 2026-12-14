"""Spend a working-context budget on new evidence and its known defeaters.

The learned distributions are themselves executable terms. Live fitting uses
only earlier completed records of the specified work, never a draft's links.
"""
from collections import defaultdict
from pathlib import Path
import json
import subprocess

import address
import atlas
import experience
import terms


def memory(graph):
    rows=experience.graph_rows(graph)
    # Prefer the survey's original ordering to SQL observation order.
    facts={}
    for k,body,path in graph.execute("select id,body,path from node where kind='knowledge' order by rowid"):
        f=json.loads(body)
        facts[k]=address.as_fact(f,Path(path).name,len(facts))
    return rows,facts


def inputs(graph,rows,kind,work):
    prefix=(work or '').removesuffix('.il').removesuffix('.json')
    root=prefix.split('-')[0]
    def same(r):
        return (r['file']==prefix+'.il' if kind=='il'
                else r['file'].split('-')[0]==root)
    scope={k:r for k,r in rows.items() if not same(r)}
    docs=defaultdict(list)
    for k,r in rows.items():
        if same(r) and (kind=='il' or '-' not in prefix or r['file']==prefix+'.json'):
            docs[r['file']].append((r['n'],k,r))
    if kind=='il':
        edges=[e for e in graph.execute("select a,rel,b from edge where a like 'il:%' and b like 'il:%'")
               if e[0] in scope and e[2] in scope]
    else:
        edges=[(k,'inspired_by',v) for k,r in scope.items() for v in address.labels(r) if v in scope]
    return scope,edges,[sorted(docs[f]) for f in sorted(docs)]


def predict(graph,rows,kind,q,age,work=None,peers=(),read=()):
    scope,edges,docs=inputs(graph,rows,kind,work)
    learner=address.Readers(scope,edges,age)
    # Do not fit a scored line again within its own old session.
    model='term:reader-il' if kind=='il' else 'term:restart-fact'
    initial=terms.evaluate(graph,model)['value']
    recorded=terms.evaluate(graph,'term:visits-'+kind)['value']
    trained={v['id'] for v in recorded['rows']}
    active={k for doc in docs for n,k,r in doc}
    historical=bool(active & trained)
    weights=address.uniform(initial) if historical else address.unit(initial)
    earlier=[]
    recent=[]
    updates=0
    for doc in docs or [[]]:
        if kind=='fact':
            weights=address.restart(weights)
        context=[]
        used=[]
        for _,k,r in doc:
            raw=[v for v in address.labels(r) if v in scope]
            fresh=[v for v in raw if v not in used]
            if fresh:
                forecasts=learner.predict(r['claim'],context,used)
                weights=address.update(weights,forecasts,fresh)
                updates+=len(fresh)
            context.append(r['claim'])
            used.extend(raw)
        earlier.extend(context)
        recent.extend(used)
    earlier.extend(peers)
    recent.extend(k for k in read if k in scope)
    result=learner.predict(q,earlier,recent)
    p=address.mix(result,weights) if result else {}
    return dict(fresh=address.ordered(p),known=experience.unique(reversed(recent)),
                latest=address.ordered(weights)[:3],source='uniform' if historical else model,
                updates=updates,scope=len(p),prior_lines=len(earlier))


def exclusions(graph):
    """Directed closure. A test/repair/rejection is not automatically a disproof."""
    links=defaultdict(list)
    for a,r,b in graph.execute("select e.a,e.rel,e.b from edge e join node n on n.id=e.a where "
                              "e.rel in ('grow:break','grow:repair','supersedes','settles','replies_to') or "
                              "(e.rel='inspired_by' and n.kind='il' and n.body like 'x %') order by e.a,e.rel,e.b"):
        if r.startswith('grow:'):
            links[a].append([r,b])
        elif r=='inspired_by':
            links[b].append(['via:x',a])
        else:
            links[b].append([r,a])
    return links


def related(links,keys):
    # Reach each later response once, also when two independent originals
    # point to the same correction or a correction points back.
    queue=list(dict.fromkeys(keys))
    used=set(queue)
    result=[]
    for k in queue:
        for rel,next_id in links.get(k,()):
            result.append([k,rel,next_id])
            if next_id not in used:
                queue.append(next_id)
                used.add(next_id)
    return result


def expand(graph,keys):
    data=related(exclusions(graph),keys)
    return dict(start=keys,links=data,records=list(dict.fromkeys(e[2] for e in data)))


def anchors(graph,il,fact,q,age,read):
    """Exact library hits and the strongest text route are a separate lane.
    Only explicit fact documentation links supply companions. They are
    neither synonyms nor extra correct first visits when measuring a ranking.
    """
    explicit=[t for t in q.split() if t in il or t in fact]
    direct=[]
    for bank,kind in [(il,'il'),(fact,'fact')]:
        scope,edges,_=inputs(graph,bank,kind,None)
        learner=address.Readers(scope,edges,age)
        votes=learner.predict(q)
        if not votes or not learner.old.rank(address.clean(q),'idf'):
            continue
        direct.append(address.ordered(address.mix(votes,address.uniform(votes)))[0])
    focal=list(dict.fromkeys([*explicit,*direct]))
    active=set(focal)|set(read)
    pairs=[]
    for a,b in graph.execute("select a,b from edge where rel='documented-by' and "
                             "a like 'fact:%' and b like 'il:%' order by a,b"):
        if {a,b}&active and a in fact and b in il:
            pairs.append([a,b])
    return focal,pairs


def plan(graph,q,work=None,peers=(),read=(),limit=5):
    if not q.strip() or not 1<=limit<=100:
        raise ValueError('expected draft and 1..100 addresses')
    il,fact=memory(graph)
    both={**il,**fact}
    if any(k not in both for k in read):
        raise ValueError('expected known il: or fact: read IDs')
    try:
        age=address.arrival(atlas.ROOT)
    except (OSError,subprocess.CalledProcessError):
        age={}
    focal,pairs=anchors(graph,il,fact,q,age,read)
    packet=dict(work=work,git_age=bool(age),il={},fact={},body=[],links=[],unread=0,unshown_links=0,
                direct=focal,pairs=[],unshown_pairs=len(pairs))
    seq=[]
    for kind,rows in [('il',il),('fact',fact)]:
        info=predict(graph,rows,kind,q,age,work,peers,read)
        info['fresh']=info['fresh'][:limit]
        info['known']=info['known'][:limit]
        seq.append(info['fresh'])
        packet[kind]=info
    chosen=[k for j in range(limit) for lane in seq for k in lane[j:j+1]]
    # Explicit reads are included as roots for later settlements, even if an
    # address belongs to the current file and cannot be recommended as fresh.
    paired=list(dict.fromkeys(k for p in pairs for k in p))
    roots=list(dict.fromkeys([*read,*focal,*paired,*chosen,*packet['il']['known'],*packet['fact']['known']]))
    links=related(exclusions(graph),roots)
    witness=list(dict.fromkeys(v for a,r,v in links if v in both and v not in read))
    ids=[k for k in dict.fromkeys([*witness,*chosen,*focal,*paired]) if k not in read]
    packet.update(unread=len(ids),unshown_links=len(links))
    return packet,both,ids,links,pairs


def spend(graph,q,work=None,peers=(),read=(),budget=6000,limit=5):
    if budget<512:
        raise ValueError('expected at least 512 bytes')
    packet,both,ids,links,pairs=plan(graph,q,work,peers,read,limit)
    if len(terms.code(packet).encode())+1>budget:
        raise ValueError('insufficient room for address lists, reduce -k or increase --bytes')
    for key,edges in [('links',links),('pairs',pairs)]:
        for link in edges:
            packet[key].append(link)
            if len(terms.code(packet).encode())+1>budget:
                packet[key].pop()
                break
            packet['unshown_'+key]-=1
    for k in ids:
        packet['body'].append(address.entry(k,both[k]))
        if len(terms.code(packet).encode())+1>budget:
            packet['body'].pop()
            continue
        packet['unread']-=1
    return packet
