"""Plan one read from an uncited sentence, before paying for any math action."""
from collections import defaultdict
import json

import atlas
import attention
import horizon
import opening
import novelty
import prior
import pulse
import reading
from terms import code


def unique(seq):
    return list(dict.fromkeys(seq))


def interleave(*seq):
    return unique(k for i in range(max(map(len,seq),default=0)) for row in seq for k in row[i:i+1])


def structural(result,path=()):
    """Syntactic identities and local numerators have different strengths."""
    for hit in result.get('same',[]):
        yield [hit['id'],'form',list(path),hit['in_form']]
    for hit in result.get('records',[])+result.get('candidates',[]):
        yield [hit['id'],'numerator',list(path),hit.get('in_form'),hit['change']]
    for child in result.get('operators',[]):
        yield from structural(child['matches'],child['in_goal'])


def actions(search,keys,rank,limit):
    """An explicit input, evidence, or curated experiment path can lead to a run.
    Never run a search result. Emit the actual bridge for non-text hits.
    """
    native=horizon.library(search)
    graph={k:search.term(k) for k,(kind,_) in search.info.items() if kind=='term'}
    graph.update(native)
    nexts=defaultdict(list)
    for k,t in graph.items():
        for relation,src in [('input',t[2]),('evidence',t[6])]:
            for j in src:
                nexts[j].append((relation,k))
    for line in json.loads((atlas.HOME/'operations.json').read_text())['paths']:
        seq=[k for k in line if k in graph]
        for i,k in enumerate(seq):
            for j in seq[i+1:]:
                nexts[k].append(('path',j))
    proposals={}
    def offer(k,weight,path):
        if k not in native:
            return
        proposals[k]=min(proposals.get(k,(float('inf'),[])),(weight,path))
    for j,k in enumerate(keys):
        offer(k,j,[k])
        for relation,v in nexts[k]:
            offer(v,j+1,[k,relation,v])
            for op,w in nexts[v]:
                offer(w,j+2,[k,relation,v,op,w])
    for j,k in enumerate([k for k in rank if k in native][:limit*2]):
        offer(k,2*j+2,[k])
    out=[]
    seen=set()
    for k in sorted(proposals,key=lambda x:(proposals[x][0],x)):
        sig=horizon.execution(native[k])
        if sig not in seen:
            out.append([k,native[k][1],proposals[k][1][:-1]])
            seen.add(sig)
            if len(out)==limit:
                break
    return out


def compose(graph,db,q,work=None,peers=(),read=(),aliases=(),shape=None,budget=10000,limit=5):
    if not 1<=limit<=20 or len(aliases)>8 or not q.strip() or budget<512:
        raise ValueError('expected draft, 1..20 results, at most 8 aliases and at least 512 bytes')
    # Withhold aliases, target operators and outgoing citations from both
    # predictors. A manually named target belongs only to the explicit lane.
    old=pulse.recall(q,work,limit,peers,limit,graph)
    ranked,_,_,_,pairs=reading.plan(graph,q,work,peers,read,limit)
    recall=[h['id'] for h in old['hits']]
    prior_ids=[]
    lookups=[]
    for query in unique([q,*aliases]):
        found=prior.lookup(graph,query,limit)
        ids=unique([*found['hits'],*found['direct']])
        facts=[r['id'] for r in found['facts']]
        papers=[r['id'] for r in found['readings']]
        # An OR of words from a draft usually touches many unrelated papers.
        n=min(limit,2) if found['mode']=='some-terms' else limit
        lookups.append([found['mode'],ids[:n],facts[:n],papers[:n]])
        prior_ids.extend(interleave(ids[:n],facts[:n],papers[:n]))
    prior_ids=unique(prior_ids)
    shape_hits=list(structural(shape)) if shape else []
    matches=[r[0] for r in shape_hits[:limit]]
    search=attention.Search(db)
    order,_,_,offset=search.scores(' '.join([q,*aliases]))
    groups={a:[] for a in attention.LANES}
    for k in order:
        for lane in attention.lanes(*search.info[k]):
            if len(groups[lane])<limit:
                groups[lane].append(k)
    first=unique(v[0] for v in groups.values() if v)
    known=unique([*read,*ranked['il']['known'],*ranked['fact']['known']])
    fresh=interleave(ranked['il']['fresh'],ranked['fact']['fresh'])
    explicit=unique([*[k for v in lookups if v[0]=='id' for k in v[1]],*matches,*ranked['direct']])
    via=unique([k for h in old['hits'] for k in h['facts']]+[k for row in pairs for k in row])
    top=interleave(explicit,first,recall,via,fresh,prior_ids)
    steps=actions(search,unique([*read,*top]),order,limit)
    # Place subsequent decisions *before* the statements which motivated
    # them. The sign of a settlement or repair is read from its own term.
    active=interleave(recall,explicit,via,first,[r[0] for r in steps])
    other=interleave(*groups.values())
    weak=interleave(fresh,prior_ids,other)
    closures=opening.companions(graph)
    roots=unique([*known,*active,*weak])
    links=reading.related(closures,roots)
    all_ids=unique([*active,*weak,*(v for _,_,v in links)])
    # Every suggested body travels with its closure of corrective links.
    # A previous read has already paid for its body but not its successors.
    agenda=[k for k in all_ids if k not in read]
    packet=dict(novelty=novelty.prompt(graph,work,[*explicit,*prior_ids,*via]),
                recall=recall,reserve=old['reserve'],known=known,
                fresh=[ranked[k]['fresh'] for k in ('il','fact')],
                prior=lookups,roles={a:v[0] if v else None for a,v in groups.items()},
                run=steps,links=[],via=via,body=[],missing=dict(links=len(links),body=len(agenda)))
    if shape:
        packet['change']=shape_hits[:limit]
        packet['missing']['change']=max(0,len(shape_hits)-limit)
    def fits():
        return len(code(packet).encode())+1<=budget
    spans=[k+'@'+str(offset[k]) for k in first if k in offset and k.startswith('file:')]
    if spans:
        packet['spans']=spans
    if not fits():
        raise ValueError('insufficient room for handles, increase --bytes or reduce -k')
    # Remove the owners of today's suggested executions. Keep at most one
    # independent program and one source experiment. They are handles only.
    other_view=horizon.outside(search,order,steps)
    if other_view:
        packet['outside']=other_view
        if not fits():
            del packet['outside']
    seen=set(read)
    def add(field,row):
        packet[field].append(row)
        packet['missing'][field]-=1
        if fits():
            return True
        packet[field].pop()
        packet['missing'][field]+=1
        return False
    for k in roots:
        after=reading.related(closures,[k])
        if not all(e in packet['links'] or add('links',e) for e in after):
            continue
        for v in unique([*(j for _,_,j in after),k]):
            if v in agenda and v not in seen and add('body',search.term(v)):
                seen.add(v)
    return packet
