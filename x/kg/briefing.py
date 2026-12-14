"""Work backwards from an action to previous use and its recorded corrections.

The task table and each directed correction are literal declarations. Finding
a common prior is not a vote for its truth. Mixed actions without a joint
occurrence never acquire a common conclusion by transitivity.
"""
from collections import Counter,defaultdict
import json

import cue
import experience
import terms


TYPES=('tool:','term:','proc:')
LEVELS=('common*','common','direct*','direct','possible*','possible')


def closure(keys,links):
    queue=list(dict.fromkeys(keys))
    seen=set(queue)
    for k in queue:
        for _,v in links.get(k,()):
            if v not in seen:
                seen.add(v)
                queue.append(v)
    return frozenset(seen)


def components(groups):
    """Intersecting closures must be priced together."""
    parts=[]
    for k,g in groups.items():
        old=[t for t in parts if t[0]&g]
        parts=[t for t in parts if not t[0]&g]
        parts.append((g.union(*(t[0] for t in old)),[k]+[a for _,v in old for a in v]))
    return parts


def frontier(states):
    # Keep the cheapest way to reach any given or higher value.
    best=-1
    for cost in sorted(states):
        score,chosen=states[cost]
        if score>best:
            yield cost,(score,chosen)
            best=score


def choose(groups,prices,weights,limit):
    """Exact shared byte allocation. A closure costs its previously unseen rows.

    The objective is additive over visible distinct rows. A closure whose
    representative appears through another's dependencies is automatically
    complete and is counted exactly once.
    """
    def price(g):
        return sum(prices[k] for k in g)
    if limit<0:
        raise ValueError('negative budget')
    if price(frozenset().union(*groups.values()))<=limit:
        return frozenset().union(*groups.values())
    feasible={k:v for k,v in groups.items() if price(v)<=limit}
    dp={0:(0,frozenset())}
    for _,keys in components(feasible):
        unions={frozenset():0}
        for k in sorted(keys):
            g=groups[k]
            for old,c in list(unions.items()):
                new=old|g
                if new in unions:
                    continue
                v=c+price(g-old)
                if v<=limit:
                    unions[new]=v
            if len(unions)>100000:
                raise ValueError('too many overlapping chains, narrow the action set')
        choices={}
        for g,c in unions.items():
            score=sum(weights.get(k,0) for k in g)
            if c not in choices or choices[c][0]<score:
                choices[c]=(score,g)
        tmp={}
        for extra,(s,new) in frontier(choices):
            for c,(v,old) in dp.items():
                if c+extra>limit:
                    break
                if c+extra not in tmp or tmp[c+extra][0]<s+v:
                    tmp[c+extra]=(s+v,old|new)
        dp=dict(frontier(tmp))
    return dp[max(dp)][1]


def live(graph):
    kinds=('term','procedure','instrument','project','knowledge')
    by_kind={k:{} for k in kinds}
    for k,t,body in graph.execute(
            "select id,kind,body from node where kind in ('term','procedure','instrument','project','knowledge') order by id"):
        by_kind[t][k]=json.loads(body)
    return Index(by_kind['knowledge'],experience.graph_rows(graph),
                 {**by_kind['term'],**by_kind['instrument'],**by_kind['procedure']},by_kind['project'])


class Index:
    def __init__(self,facts,il,actions,tasks):
        self.facts=facts
        self.il=il
        self.actions=actions
        self.tasks=tasks
        self.ids=il.keys()|facts.keys()
        self.direct=defaultdict(set)
        self.weak=defaultdict(set)
        self.imports=defaultdict(set)
        self.task_rows={}
        self.description={}
        links=defaultdict(set)

        def connect(k,r,v):
            if k in self.ids and v in self.ids and k!=v:
                links[k].add((r,v))
        for k,info in il.items():
            kv=info['kv']
            for tag,rel in [('was','settles'),('re','replies_to'),('via','via:x')]:
                if tag=='via' and info['g']!='x':
                    continue
                for base in kv.get(tag,'').split():
                    connect('il:'+base,rel,k)
                    if tag=='was':
                        connect(k,'was','il:'+base)
            for a in kv.get('tool','').split():
                self.direct['tool:'+a].add(k)
        for k,f in facts.items():
            for s in f.get('steps',()):
                if s['kind'] in ('break','repair'):
                    connect(s['from'],'grow:'+s['kind'],k)
            if f.get('supersedes'):
                connect(f['supersedes'],'supersedes',k)
        for k,f in facts.items():
            for a in f.get('sources',()):
                if a in actions:
                    self.direct[a].add(k)
                if a in il and links.get(a):
                    connect(k,'via',a)
            for a in f.get('targets',()):
                if a in actions:
                    self.weak[a].add(k)
        self.links={k:sorted(v) for k,v in links.items()}
        for k,t in actions.items():
            if k.startswith('term:'):
                support=t[2]+t[6]
                text=[t[1],t[3],t[5]]
            elif k.startswith('tool:'):
                support=[]
                text=[t.get('from'),t.get('does')]
            elif k.startswith('proc:'):
                support=t.get('uses',[])
                text=[t.get('title'),t.get('scope'),t.get('signature')]
            else:
                raise ValueError('unknown action '+k)
            self.description[k]=terms.code(text)
            self.direct[k].update(self.ids.intersection(support))
            self.imports[k].update(actions.keys()&set(support))
        for k,t in tasks.items():
            names=set(t['uses'])
            self.task_rows[k]=(actions.keys()&names,self.ids&names)

    def identify(self,actions):
        active=[a for a in actions if any(a in s for s,v in self.task_rows.values())]
        rest=sorted(set(actions)-set(active))
        if not self.task_rows:
            return dict(match=[],outside=rest)
        ans=cue.compile_table(self.task_rows,actions,list(self.actions))
        if rest:
            ans['outside']=rest
        return ans

    def anchors(self,actions):
        """Declared together, directly documented, or possible. Never conflate."""
        if not actions or any(not isinstance(a,str) or a not in self.actions for a in actions):
            raise ValueError('expected existing term:, proc: or tool: actions')
        ident=self.identify(actions)
        common=set(ident.get('all',()))
        possible=set(ident.get('some',()))
        if ident.get('conflict'):
            for drop,group in ident['restore']:
                if len(drop)==len(set(actions)):
                    # Restoring every task with an empty key gives no evidence.
                    continue
                for k in group:
                    possible.update(self.task_rows[k][1])
        direct=set()
        for a in actions:
            direct.update(self.direct[a])
            possible.update(self.weak[a])
            for parent in self.imports[a]:
                possible.update(self.direct[parent])
        return ident,(common,direct-common,possible-(direct|common))

    def priority(self,k):
        if k in self.facts:
            r=self.facts[k]
            if 'measure' in r or r['relation'] in ('rejected','boundary'):
                return True
        if k in self.il and self.il[k]['g'] in ('x','!'):
            return True
        return bool(self.links.get(k))

    def adjacent(self,seen):
        """One declared step beyond an exhausted book, with a witness edge.

        The first pass already includes recorded corrections. The second
        starts only at its *original* rows, so it cannot recursively flood
        the book via citations to unrelated surveys.
        """
        result=defaultdict(set)
        for k,f in self.facts.items():
            if k not in seen:
                for t in f.get('sources',()):
                    if t in seen:
                        result[k].add(('source',t))
            for s in f.get('steps',()):
                t=s['from']
                if k not in seen and t in seen:
                    result[k].add(('from:'+s['kind'],t))
                if k in seen and t in self.facts and t not in seen:
                    result[t].add(('to:'+s['kind'],k))
        return {k:sorted(v) for k,v in sorted(result.items())}

    def row(self,k,role):
        if k in self.facts:
            f=self.facts[k]
            a=[k,role,f.get('grade'),f['relation'],f['statement'],f['scope']]
        else:
            r=self.il[k]
            a=[k,role,r['g']+(str(r['bet']) if r.get('bet') is not None else ''),r['claim'],
               {key:v for key,v in r['kv'].items() if key not in ('src','ev','expect')}]
        return a+[self.links.get(k,[])]

    def catalog(self,actions,exact=False):
        actions=list(dict.fromkeys(actions))
        ident,parts=self.anchors(actions)
        role={k:LEVELS[i*2+int(not self.priority(k))] for i,v in enumerate(parts) for k in sorted(v)}
        if exact:
            return dict(cues=ident,anchors=role)
        groups={k:closure([k],self.links) for k in role}
        keys=frozenset().union(*groups.values())
        rows={k:self.row(k,role.get(k,'link')) for k in keys}
        counts=Counter(role.values())
        info=dict(use=actions,match=ident['match'],total=counts,body=[])
        for key in ('conflict','outside'):
            if key in ident:
                info[key]=[g for g,w in ident[key]] if key=='conflict' else ident[key]
        base=len(keys)+1
        weights={k:base**(len(LEVELS)-1-LEVELS.index(r)) for k,r in role.items()}
        return info,groups,rows,weights

    def prepare(self,actions,budget=4096,exact=False):
        catalog=self.catalog(actions,exact)
        if exact:
            return catalog
        info,groups,rows,weights=catalog
        empty=len(terms.code(info).encode())+1
        if empty>budget:
            raise ValueError('insufficient room for action ids and coverage')
        price={k:len(terms.code(r).encode())+1 for k,r in rows.items()}
        chosen=choose(groups,price,weights,budget-empty+1)
        info['body']=[rows[k] for k in sorted(chosen,key=lambda k:(rows[k][1],k))]
        if closure(chosen,self.links)!=chosen or len(terms.code(info).encode())+1>budget:
            raise AssertionError('packet incomplete')
        return info


def route(idx,old,q,chosen=None):
    """Use a quarter of the prior mass for action-local, text-ranked relatives.

    Without supplied actions this is a pure forecast. With them the action
    identities are side information, never inferred credit. No result reads
    a later reference or decodes an id from the draft.
    """
    from math import fsum
    import address
    import recall
    if chosen is None:
        docs={k:dict(claim=address.clean(v)) for k,v in idx.description.items()}
        actions=recall.Memory(dict(nodes=docs,edges=[])).rank(address.clean(q),'idf')[:5]
    else:
        actions=list(dict.fromkeys(chosen))
    if not actions:
        return old,actions
    support=Counter()
    for j,a in enumerate(actions):
        factor=1 if chosen is not None else 1/(j+1)
        _,pools=idx.anchors([a])
        for strength,pool in zip((4,3,1),pools):
            for k in sorted(pool):
                if k in old:
                    support[k]+=factor*strength
    if not support:
        return old,actions
    total=fsum(v*old[k] for k,v in support.items())
    return {k:p*(.75+.25*support[k]/total) for k,p in old.items()},actions
