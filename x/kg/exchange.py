"""Test whether a recorded positive can be removed without moving any public count.

Each row is [id, primary class, supplementary channels, capacity, selected, target].
Only the incident channels and the primary class are observed on selected sites.
Work with interchangeable columns. Return cell edits or the first obstruction to
this particular repair, which need not obstruct a more general exchange.
"""
from collections import Counter,defaultdict

from layers import maxflow


def name(x):
    return isinstance(x,str) and bool(x)


def rows(data):
    if not isinstance(data,list):
        raise ValueError('expected an array of cells')
    ids=set()
    for r in data:
        if not isinstance(r,list) or len(r)!=6:
            raise ValueError('expected [id,class,channels,capacity,selected,target]')
        k,a,links,n,p,t=r
        if (not name(k) or k in ids or not name(a) or not isinstance(links,list)
                or not all(map(name,links)) or len(set(links))!=len(links)
                or not all(type(i) is int for i in (n,p,t)) or not 0<=p<=n or t not in (0,1)):
            raise ValueError('invalid or repeated cell '+str(k))
        ids.add(k)
        yield r


def report(data,edits):
    classes=Counter()
    counts=Counter()
    positive=0
    unseen=set(edits)
    for k,a,links,n,p,t in rows(data):
        q=p+edits.get(k,0)
        if type(q) is not int or not 0<=q<=n:
            raise ValueError('out of range '+k)
        classes[a]+=q
        for j in links:
            counts[j]+=q
        positive+=q*t
        unseen.discard(k)
    if unseen:
        raise ValueError('unknown cells')
    return [dict(classes),dict(counts),positive]


def distribute(loss,required,remove,add,private):
    """Saturate channel demands and meet all lower and upper class bounds.

    A dummy supply fills unused upper capacity. Limiting its arcs enforces
    the lower bounds. The residual cut explains a failed private allocation.
    """
    # cap upper bounds by total genuine supply
    want=sum(loss.values())
    upper={k:min(want,required[k]+remove[k]) for k in sorted(required.keys()|remove.keys())}
    lower={k:max(0,required[k]-add[k]) for k in upper}
    room=sum(upper.values())
    if room<want or sum(lower.values())>want:
        return None,dict(loss=want,room=room,need=sum(lower.values()))
    idx={j:i+3 for i,j in enumerate(sorted(loss))}
    cls={a:i+3+len(idx) for i,a in enumerate(upper)}
    arcs=[(0,x,loss[j]) for j,x in idx.items()]
    move={}
    for j,a in sorted(private):
        if j in idx and a in cls:
            move[j,a]=len(arcs)
            arcs.append((idx[j],cls[a],private[j,a]))
    for a,x in cls.items():
        if lower[a]>upper[a]:
            return None,dict(group=a,need=lower[a],room=upper[a])
        arcs.append((x,1,upper[a]))
    arcs.append((0,2,room-want))
    arcs.extend((2,x,upper[a]-lower[a]) for a,x in cls.items())
    cut,flow=maxflow(3+len(idx)+len(cls),arcs)
    value=sum(b for (u,v,c),b in zip(arcs,flow) if u==0)
    if value!=room:
        assert value==sum(c for u,v,c in arcs if u in cut and v not in cut)
        return None,dict(short=room-value,channels=[j for j,x in idx.items() if x in cut],
                         classes=[a for a,x in cls.items() if x in cut],dummy=2 in cut)
    return {k:flow[pos] for k,pos in move.items() if flow[pos]},None


def solve(data,p=None):
    if p not in (None,{'method':'words'}):
        raise ValueError('expected no parameters or method=words')
    before=report(data,{})
    room=Counter()
    slack=Counter()
    for k,a,links,n,w,t in data:
        room[a]+=n-w
        for j in links:
            slack[j]+=n-w
    edits=Counter()
    required=Counter()
    loss=Counter()
    remove=Counter()
    add=Counter()
    private=Counter()
    sites=defaultdict(list)
    pins={}
    minimum=0
    for k,a,links,n,w,t in data:
        if t and w:
            saturated=next((j for j in links if not slack[j]),None)
            if saturated is not None or not room[a]:
                minimum+=w
                pins[k]=['channel',saturated] if saturated is not None else ['class',a]
            else:
                edits[k]-=w
                required[a]+=w
                for j in links:
                    loss[j]+=w
        elif not t:
            if len(links)==1 and n>w:
                j=links[0]
                private[j,a]+=n-w
                sites[j,a].append((k,n-w))
            elif not links:
                if w:
                    remove[a]+=w
                    sites['-',a,None].append((k,w))
                if w<n:
                    add[a]+=n-w
                    sites['+',a,None].append((k,n-w))
    out=dict(before=before[2],pins=pins,lower=minimum,removed=sum(required.values()),
             lost=sum(loss.values()),channels=len(loss))
    if p:
        return words(data,before,edits,out)
    flow,cut=distribute(loss,required,remove,add,private)
    if cut is not None:
        return dict(out,status='private-cut',cut=cut)
    def use(group,need,sgn=1):
        for k,n in sites[group]:
            if not need:
                break
            v=min(n,need)
            edits[k]+=sgn*v
            need-=v
        assert need==0
    for (j,a),n in flow.items():
        use((j,a),n)
        required[a]-=n
    for a,n in required.items():
        if n>0:
            use(('+',a,None),n)
        if n<0:
            use(('-',a,None),-n,-1)
    after=report(data,edits)
    assert after==before[:2]+[minimum]
    return dict(out,status='attained',edits=dict(sorted(edits.items())),
                changed=sum(map(abs,edits.values())),after=after[2])


def words(data,before,edits,out):
    """Use the whole incidence word, then repair its difference one bit at a time.

    Only net changes survive. The procedure may fail even on feasible inputs.
    """
    cells=defaultdict(list)
    free=Counter()
    used=Counter()
    wants=Counter()
    vocab=defaultdict(list)
    for k,a,links,n,w,t in data:
        key=a,frozenset(links)
        if t:
            wants[key]-=edits.get(k,0)
        else:
            if key not in cells:
                vocab[a].append(key)
            cells[key].append((k,n,w))
            free[key]+=n-w
            used[key]+=w
    def move(key,n):
        used[key]+=n
        free[key]-=n
    # Cancel exact matches before spending anything on a near match.
    direct=0
    for k,v in wants.items():
        u=min(v,free[k])
        wants[k]-=u
        move(k,u)
        direct+=u
    out.update(direct=direct)
    missing=Counter()
    distance=0
    for (a,bits),v in wants.items():
        while v:
            options=(k for k in vocab[a] if free[k])
            k=min(options,key=lambda k:(len(bits^k[1]),-free[k]),default=None)
            if k is None:
                return dict(out,status='unresolved',cut=dict(group=a,short=v))
            u=min(v,free[k])
            v-=u
            move(k,u)
            for j in bits-k[1]:
                missing[j]+=u
            for j in k[1]-bits:
                missing[j]-=u
            distance+=len(bits^k[1])*u
    # When two different words have a common neighbor its room is shared.
    # Recheck it after every move. A failed greedy repair is not a dual bound.
    pairs=defaultdict(list)
    for hi in cells:
        a,bits=hi
        for j in sorted(bits):
            lo=a,bits-{j}
            if lo in cells and missing[j]:
                pairs[j].append((lo,hi) if missing[j]>0 else (hi,lo))
    def capacity(pair):
        return min(used[pair[0]],free[pair[1]])
    out.update(distance=distance,repairs=sum(map(abs,missing.values())))
    for j in sorted(missing,key=lambda j:(sum(map(capacity,pairs[j]))-abs(missing[j]),j)):
        v=abs(missing[j])
        while v:
            pair=max(pairs[j],key=capacity,default=None)
            if pair is None or not capacity(pair):
                return dict(out,status='unresolved',cut=dict(channel=j,short=v))
            u=min(v,capacity(pair))
            v-=u
            move(pair[0],-u)
            move(pair[1],u)
    for k,block in cells.items():
        delta=used[k]-sum(w for _,_,w in block)
        for name,n,w in block:
            if not delta:
                break
            z=max(-w,min(n-w,delta))
            if z:
                edits[name]=z
            delta-=z
        assert delta==0
    after=report(data,edits)
    assert after==before[:2]+[out['lower']]
    return dict(out,status='attained',edits=dict(sorted(edits.items())),
                changed=sum(map(abs,edits.values())),after=after[2])
