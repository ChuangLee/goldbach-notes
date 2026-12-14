"""Compare rival readings and design a working set from a term index."""
from collections import Counter,defaultdict
from math import log2,sqrt
import re

import corpus
import recall
import lens
from terms import code, decode

# Operations, not topic aliases or preferred research rounds. A match only
# proposes a contact. The raw matches and the inherited witnesses stay separate.
AXES = {
    'zero':r'zero|no[- ]?hit|without pairs|pair.free|no pairs|无配对|零配对|全零|避开|零解|零命中',
    'index':r'address|sites?|position|indices|physical|同址|地址|位置|起点|重叠',
    'exclude':r'disjoint|reuse|collision|distinct|overlap|capacity|capacities|互斥|不同|容量|不交|重复|不相交',
    'projection':r'projection|one.side|selector|one per|transversal|histogram|每个|任选|单侧|投影|选择子|只读|直方图',
    'tensor':r'tensor|kronecker|ternary|张量|三态|三元|克罗内克',
    'inverse':r'invert|inver[st]|basis|transform|反演|逆变|基底|换基|逆表',
    'bound':r'bound|ceiling|floor|upper|limit|上界|下界|界限',
    'decode':r'decod|recover|predict|restore|解码|恢复|解出|预测|还原',
    'aggregate':r'pool|aggregat|sum of|margins?|totals?|加总|合计|汇总|总量|总和|边际',
    'residue':r'residue|modulo|period|congruen|余类|模数|周期|同余',
    'contrast':r'permut|rotat|derang|shuffl|roll(ed|ing)|cycle|对照|错位|轮换|循环|旋转|置换|打乱',
    'sieve':r'siev|admissib|rough|eligib|筛|资格|粗核|粗数',
    'discrete':r'integer|integral|fraction|rational|midpoint|convex|整数|分数|中点|凸包',
    'forced':r'force|deficit|gap|missing|缺口|强迫|逼出|亏空',
    'center':r'center|centre|anchor|fixed.sum|中心|锚|固定和',
    'joint':r'join|simultaneous|common|same|identical|联立|合读|联合|共同|同一|合起',
    'time':r'lag|step|stride|shift|位移|平移|步长',
    'local':r'window|word|block|tuple|panel|窗口|元组|字对|区间',
    'delete':r'delet|omit|subset|drop|leave out|去掉|删|子集|拿掉',
    'split':r'binar|threshold|cut|row|column|割|二分|行列|阈值',
}
OPS={k:re.compile(p,re.I) for k,p in AXES.items()}
STOP=set('the and has have after before more could still there under would whether all even this that any from for when with been every are where can than one both how does 的一 进行 一个 是否 可以'.split())
LANES=('old','against','method','paper','next','original')
GROUPS = {
    'old':{'knowledge','il','card','law','rule','finding','experiment','construction','proof','coord','term'},
    'method':{'instrument','procedure','code','python','fiber','certificate','method','term'},
    'paper':{'paper','work','reference','survey'},
    'next':{'project','candidate','selected','handoff'},
    'original':{'file','code','kg','experiment','note','memo','proof','python'}
}


def axes(text):
    return {k for k,r in OPS.items() if r.search(text)} | {'#'+k for k in lens.tags(text)}


def lanes(kind,sign):
    x={k for k,s in GROUPS.items() if kind in s}
    if sign in ('x','!','~'):
        x.add('against')
    if sign=='?':
        x.add('next')
    if kind=='reverse' and sign!='?':
        x.add('old')
    return x


def query_words(q):
    tokens=list(dict.fromkeys(t for t in corpus.words(q).split() if t not in STOP))
    return ' OR '.join('"'+t+'"' for t in tokens[:80])


def clip(s,n):
    s=re.sub(r'\s+',' ',corpus.search_text(s)).strip()
    data=s.encode()
    if len(data)<=n:
        return s
    return data[:max(0,n-1)].decode(errors='ignore')+'~'


def brief(t,limit=210):
    k,op,args,domain,out,rival,via=t
    if op=='paper':
        s=out[1]+' '+out[0]
    elif op=='python':
        s=out['symbol']+' '+out['doc']+' '+' '.join(out['calls'])
    elif op.startswith('fact.') and isinstance(out,list):
        s=out[0]
    elif op=='document':
        s=domain
    elif op=='rule':
        s='+'.join(args)+'->'+out
    elif op=='procedure':
        s=code(out)
    elif k.startswith('term:'):
        s=' '.join(args)+' '+corpus.search_text(domain)
    else:
        s=out
    return clip(s,limit)


class Search:
    """BM25, operation overlap and one local propagation. No outgoing draft edges."""
    def __init__(self,db):
        self.db=db
        self.info={k:(kind,sign) for k,kind,sign in db.execute('select id,kind,sign from unit')}
        self.adj=defaultdict(list)
        for a,r,b in db.execute('select a,r,b from link order by a,r,b'):
            if r in ('in-folder','mentions-work','conditional','mentions','related','research-note'):
                continue
            self.adj[a].append((r,b))
            self.adj[b].append((r,a))
        self._terms={}
        self._features=None

    def term(self,k):
        if k not in self._terms:
            self._terms[k]=corpus.get(self.db,k)
        return self._terms[k]

    def features(self):
        if self._features is None:
            self._features={}
            postings=Counter()
            for k,raw in self.db.execute("select id,t from unit where origin='atlas' and kind not in "
                                         "('work','upstream','candidate','rule','atom','bus','upstream-folder')"):
                t=decode(raw)
                self._terms[k]=t
                s=brief(t,550)+' '+clip(t[3],240)+' '+clip(t[5],180)
                a=axes(s)
                postings.update(a)
                self._features[k]=a
            self.weights={a:log2((len(self._features)+1)/(1+n)) for a,n in postings.items()}
        return self._features

    def scores(self,q,*,operators=True,propagate=True):
        direct={}
        at={}
        needle=query_words(q)
        if needle:
            for cond,lim,scale in [("kind not in ('text','python','work','file','code')",300,1),
                                   ("kind in ('python','work','file','code')",140,.76),
                                   ("kind='text'",160,.68)]:
                sql=("select id,-bm25(idx,0,0,2.4,2.1,0.8) s from idx where idx match ? and "
                     +cond+" order by s desc,id limit ?")
                for k,v in self.db.execute(sql,(needle,lim)):
                    off=None
                    if k not in self.info:
                        k,off=k.rsplit('@',1)
                    if v*scale>direct.get(k,0):
                        direct[k]=v*scale
                        if off is not None:
                            at[k]=int(off)
        top=max(direct.values(),default=1.)
        scores=defaultdict(float,{k:v/top for k,v in direct.items()})
        tags=axes(q) if operators else set()
        if tags:
            feat=self.features()
            mass=lambda a:sum(self.weights.get(x,0.) for x in sorted(a))
            qsize=mass(tags)
            for k,a in feat.items():
                both=a & tags
                if len(both)>=2:
                    scores[k]+=.94*mass(both)/sqrt((2+qsize)*(2+mass(a)))
        # Exact keys are seeds, not text. A citation does not imply its converse.
        for k in dict.fromkeys([q,*q.split()]):
            if k in self.info:
                scores[k]+=3
        evidence={}
        if propagate:
            base=dict(scores)
            gain=defaultdict(dict)
            for k in sorted(base,key=lambda x:(-base[x],x))[:180]:
                fan=len(self.adj[k])
                for r,b in self.adj[k]:
                    if r in ('settles','supersedes','defined_by','map-input','uses','replay','defines','input','source-file'):
                        v=.76
                    elif r in ('about','compares','records','target','documented-by','cites','breaks','holds','evidence'):
                        v=.55
                    else:
                        v=.32
                    score=v*base[k]/(1.0+.17*log2(1+fan))
                    gain[b][k]=max(gain[b].get(k,0.),score)
            for b,src in gain.items():
                near=sorted(src,key=lambda k:(-src[k],k))[:4]
                scores[b]+=sum(src[k]/(i+1) for i,k in enumerate(near))
                evidence[b]=near[:2]
        return sorted(scores,key=lambda k:(-scores[k],k)),scores,evidence,at

    def card(self,k,n=175):
        t=self.term(k)
        _,op,args,dom,out,rival,via=t
        entry=[k,op,brief(t,n)]
        if dom or rival:
            entry.extend([clip(dom,n//2),clip(rival,n*2//3)])
        return entry

    def parents(self,q,ordered,peers=()):
        """Retain the established IL channel with no outgoing links of the draft.
        Prefer repeated support across the two languages, on separate rank scales.
        """
        if not hasattr(self,'memory'):
            old={}
            for k,path in self.db.execute("select id,path from unit where kind='il'"):
                t=self.term(k)
                old[k]=dict(claim=t[4],g=t[1][3],file=path.split('#')[0].split('/')[-1])
            self.memory=recall.Memory(dict(nodes=old,edges=[
                [a,r,b] for a in old for r,b in self.adj[a] if b in old and r!='settles'
            ]+list(self.db.execute("select a,r,b from link where r='settles'"))))
        base=self.memory.rank(q,'context',peers)
        profiles=[k for k in ordered if self.info[k][0]=='il']
        votes=defaultdict(float)
        for lane in [base,profiles]:
            for j,k in enumerate(lane):
                votes[k]+=1/(j+2)
        return dict(context=base,operators=profiles,
                    joint=sorted(votes,key=lambda k:(-votes[k],k)))

    def focus(self,q,budget=6000,limit=5,peers=(),session=None):
        if not q.strip() or limit<1 or limit>100 or budget<512:
            raise ValueError('expected query, 1..100 results and at least 512 bytes')
        ordered,sc,ev,at=self.scores(q)
        parents=self.parents(q,ordered,peers)
        groups={a:[] for a in LANES}
        # A direct refutation of a matched statement takes precedence over
        # another high-ranked topic. Keep the witnessing edge, not its converse.
        anchors=[k for k in ordered if self.info[k][0] in
                 ('il','knowledge','project','reverse','term','rule','instrument')][:4]
        attached={}
        for k in anchors:
            for r,b in self.adj[k]:
                if r in ('settles','supersedes','grow:break','grow:repair','documented-by','map-input',
                         'cites','evidence','input','uses','replay','breaks','defined_by'):
                    attached.setdefault(b,(r,k))
        for role in ('against','method'):
            lead=[b for b in attached if role in lanes(*self.info[b]) and
                  (role!='against' or self.info[b][1] in ('x','!'))]
            if lead:
                key=min(lead,key=lambda b:(self.info[b][1]!='x' if role=='against' else False,
                                            -sc.get(b,0.),b))
                sc.setdefault(key,0.)
                groups[role].append(key)
                ev[key]=list(attached[key])
        # One entry may cover several roles. Do not duplicate its contents.
        for k in ordered:
            for lane in lanes(*self.info[k]):
                if len(groups[lane])<limit and k not in groups[lane]:
                    groups[lane].append(k)
        pool=list(dict.fromkeys(k for i in range(limit) for lane in LANES
                                for k in groups[lane][i:i+1]))
        packet=dict(query=clip(q,min(450,budget//4)),cards=[],missing=[],next_ids={})
        if session is not None:
            packet['session']=session
            if len(code(packet).encode())+100>budget:
                raise ValueError('budget too small for session references')
            # Keep all old signals available. The dedicated session ranking
            # spends its text budget on previously unseen records.
            for k in session['fresh']:
                sc.setdefault(k,0.)
            pool=list(dict.fromkeys([*session['fresh'],*pool]))
        n=min(limit,5,budget//650)
        if n:
            packet['il']={k:v[:n] for k,v in parents.items()}
            if len(code(packet).encode())+200>budget:
                del packet['il']
        # A transversal identifies the smallest family of roles to read jointly.
        wanted=[a for a in LANES if groups[a]]
        # DP on six coverage bits. Cost is the *actual* serialized size.
        cards={}
        dp={0:(0,0,())}
        for k in pool:
            view=self.card(k)
            reasons=ev.get(k,[])
            if k in at:
                reasons=['@byte='+str(at[k])]+reasons[:1]
            cards[k]=[sorted(lanes(*self.info[k])),view,reasons]
            cost=len(code(cards[k]).encode())+1
            coverage=sum(1<<i for i,a in enumerate(wanted) if k in groups[a])
            for m,(n,v,ids) in list(dp.items()):
                key=m|coverage
                if key==m:
                    continue
                new=(n+cost,v-sc[k],ids+(k,))
                if key not in dp or new<dp[key]:
                    dp[key]=new
        room=budget-len(code(packet).encode())-96
        feasible=[m for m in dp if dp[m][0]<=room] or [0]
        best=min(feasible,key=lambda m:(-bin(m).count('1'),dp[m]))
        pinned=dp[best][2]
        packet['missing']=list(LANES)
        used=set()
        first=list(dict.fromkeys(groups[a][0] for a in wanted))
        if sum(len(code(cards[k]).encode())+1 for k in first)<=room:
            pinned=first
        for k in dict.fromkeys([*pinned,*pool]):
            candidate=cards[k]
            packet['cards'].append(candidate)
            if len(code(packet).encode())>budget:
                packet['cards'].pop()
                continue
            used.add(k)
            packet['missing']=[a for a in packet['missing'] if a not in candidate[0]]
        for lane in LANES:
            reserve=[k for k in groups[lane] if k not in used]
            if reserve:
                packet['next_ids'][lane]=reserve
                if len(code(packet).encode())>budget:
                    del packet['next_ids'][lane]
        if len(code(packet).encode())>budget:
            raise ValueError('budget too small for query header')
        return packet
