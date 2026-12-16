from itertools import product,combinations
def solve(lens,pr=0,t=None,theta=.21875):
    if t is None:t=sum(lens)
    intervals=[]
    for colors in product(range(3),repeat=len(lens)):
        A=sum(v for v,c in zip(lens,colors) if c==1)
        B=sum(v for v,c in zip(lens,colors) if c==2)
        w=min((1-2*t+B)/2,2-theta-2*t-3*B,(2-2*t-3*B-2*theta*(t-2*B))/(1+2*theta))
        if w>0:intervals.append((A,A+w,B,colors))
    top=0
    path=[]
    while top<1/3:
        cand=[x for x in intervals if x[0]<=top+1e-12 and x[1]>top+1e-12]
        if not cand:break
        best=max(cand,key=lambda x:x[1])
        path.append(best)
        top=best[1]
    if pr:
        print(lens,round(top,6),[(round(a,6),round(b,6),round(c,6),d) for a,b,c,d in path])
    return top,path
if __name__=='__main__':
    for bins in (2,3,4):
        for v in (.2501,.251,.252,.253,.254,.255,.256,.257,.25757):
            ok=0; hi=0; best=None
            for cuts in combinations([j*.005 for j in range(1,50)],bins-1):
                a=[0]+list(cuts)+[v]
                l=[y-x for x,y in zip(a,a[1:])]
                if sorted(l)!=l:continue
                top,path=solve([.25]+l)
                if top>=1/3:ok+=1
                if top>hi:hi=top;best=l
            print(bins,v,ok,hi,best)
            if v<.251: solve([.25]+best,1)
