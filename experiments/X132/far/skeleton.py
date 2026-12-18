"""Finite samples of the slope filtration in SKELETON.md. Standard library only."""
import json
from itertools import combinations
from pathlib import Path
from replay import Q, Measure, band, total, trace, read, encode, atom


def share(v, top, rate):
    """Equal service until each of the positive quotas expires."""
    out = [Measure() for x in v]
    t = Q(top)
    prev = Q()
    for p in sorted(set(v)-{0}):
        active = [j for j,x in enumerate(v) if x>=p]
        share_rate = Q(rate)/len(active)
        for j in active:
            out[j] += band(t-(p-prev)/share_rate,t,share_rate)
        t -= (p-prev)/share_rate
        prev = p
    assert [r.mass() for r in out]==v
    return out


def restrict(row,a,b):
    return Measure([(max(a,l),min(b,h),s) for l,h,s in row.pieces()
                    if h>a and l<b and h>l])


def common_sweep(rows,t,r,M):
    """Replace the upper t units in the middle band with a valid prefix."""
    if not t:
        return rows
    p = [restrict(a,3-t,3).mass() for a in rows]
    need = [max(Q(),x-r*t) for x in p]
    assert sum(need)>0 and sum(p)==M*t
    base = [band(3-min(t,x/r),3,r) for x in p]
    extra = band(3-t,3,M)-total(base)
    new = [restrict(a,2,3-t)+b+extra*(n/sum(need)) for a,b,n in zip(rows,base,need)]
    assert [x.mass() for x in new]==[x.mass() for x in rows]
    return new


def low_sweep(rows,t,k):
    cut=1+t
    hold=[restrict(a,cut,2) for a in rows]
    rest=share([a.mass()-b.mass() for a,b in zip(rows,hold)],cut,k)
    return [a+b for a,b in zip(hold,rest)]


def rank(cols):
    # Sparse elimination over the rationals. Oriented simplex facets label the rows.
    pivot={}
    for col in cols:
        while col:
            key=max(col)
            if key not in pivot:
                pivot[key]={r:v/col[key] for r,v in col.items()}
                break
            c=col[key]
            for r,v in pivot[key].items():
                col[r]=col.get(r,Q())-c*v
                if not col[r]:
                    del col[r]
    return len(pivot)


def homology(m,k,S):
    count=min(m,int(k*S/2))
    dimensions=[list(combinations(range(m),d)) for d in range(1,count+1)]
    ranks=[0]
    for layer in dimensions[1:]:
        cols=[{face[:i]+face[i+1:]:Q((-1)**i) for i in range(len(face))}
              for face in layer]
        ranks.append(rank(cols))
    ranks.append(0)
    betti=[len(layer)-ranks[i]-ranks[i+1] for i,layer in enumerate(dimensions)]
    return dict(m=m,k=k,S=S,at_most=count,betti=betti)


def test_shape(m,k,S,v,perturb=False):
    v=list(map(Q,v))
    assert sum(v)==k
    r=Q(2,S)
    W=k+2+sum(range(1,m+1))
    M=m*W-k
    L=m+4
    tops=list(range(4,L))
    high0=[band(3,d) for d in tops]
    H=band(0,L,Q(1,2))+band(1,2,k)+band(2,3,M)+total(high0)
    F=band(0,L,Q(1,2))+total([atom(d,W+d-3) for d in tops])
    low0=share(v,2,k)
    mid0=[band(2,3,W-x) for x in v]

    def record(low,mid,high):
        rows=[a+b+c for a,b,c in zip(low,mid,high)]
        path=trace(rows,tops,L)
        h,f,s=read(path)
        # Re-read low-band shares from F's exact plateau abscissae, including the return point.
        mass=[]
        for d in tops:
            x=d*Q(1,2)+sum(w for p,w in f.a.items() if p<d)
            part=[(t,y) for t,y in path if x<=t<=x+f.a[d]]
            assert part[0]==(x,d) and part[-1]==(x+f.a[d],d)
            mass.append(restrict(read(part)[0],1,2).mass())
        assert (h,f)==(H,F) and s<=S and mass==v
        return path,s

    canonical,max_s=record(low0,mid0,high0)
    out=dict(quotas=v,cap=S,slope=max_s,canonical=canonical)
    if not perturb:
        return out
    assert m==3 and k==2
    low=list(low0)
    mid=list(mid0)
    high=list(high0)
    if v==[1,1,0]:
        mid=[band(2,Q(5,2),14)+band(Q(5,2),3,4)]*2+[band(Q(5,2),3,20)]
    if S==3:
        # Keep the low-band masses, move rate between the first two participants.
        assert v==[1,1,0]
        shift=band(1,Q(3,2),Q(1,3))-band(Q(3,2),2,Q(1,3))
        low[0]+=shift
        low[1]-=shift
        extra=band(3,4,Q(1,3))
        high[0]+=extra
        high[1]-=extra
        mid[0]-=band(2,3,Q(1,3))
        mid[1]+=band(2,3,Q(1,3))
    before,_=record(low,mid,high)
    assert before!=canonical
    slopes=[]
    grid=[Q(i,12) for i in range(13)]
    for t in grid:
        full=common_sweep(mid,t,r,M)
        slopes.append(record(low,full,high)[1])
    for t in grid:
        upper=[a*(1-t)+b*t for a,b in zip(high,high0)]
        common=[a*(1-t)+b*t for a,b in zip(full,mid0)]
        slopes.append(record(low,common,upper)[1])
    for t in grid:
        bottom=low_sweep(low,t,k)
        slopes.append(record(bottom,common,upper)[1])
    assert record(bottom,common,upper)[0]==canonical
    out.update(other=before,frames=len(slopes),max_along_path=max(slopes),H=H,F=F)
    return out


if __name__=="__main__":
    ring=[]
    for j in range(3):
        for t in range(12):
            q=[Q()]*3
            q[j]=2-Q(t,6)
            q[(j+1)%3]=Q(t,6)
            ring.append(test_shape(3,2,Q(2),q))
    center=test_shape(3,2,Q(3),[Q(2,3)]*3)
    assert center["slope"]==3
    hom=[homology(m,2,S) for m in (3,5,7) for S in range(2,m+1)]
    assert hom[0]["betti"]==[1,1] and hom[1]["betti"]==[1,0,0]
    mutations=[test_shape(3,2,Q(speed),[1,1,0],True) for speed in [2,3]]
    data=dict(ring_frames=len(ring),ring_examples=ring[::6],central= center,
              paths=mutations,homology=hom)
    dest=Path(__file__).with_name("skeleton.json")
    dest.write_text(json.dumps(data,default=encode,indent=2)+"\n")
    print(dest.name, len(ring), [p["frames"] for p in mutations], hom[:2])
