"""公分母窗口验证。小例精确求最小 D，较大例用匹配和贪心给上下界。"""
import math, pathlib, json, collections
from large import table

def pairs(N,k):
    for h in range(k):
        M=N+2*h
        for m in range(1,M//2+1,2):yield m,M-m

def exact(N,k):
    req=list(pairs(N,k));best=math.lcm(*(m for m,n in req))
    stack=[1];seen=set()
    while stack:
        d=stack.pop()
        if d>=best or d in seen:continue
        seen.add(d)
        miss=((math.lcm(m,d),math.lcm(n,d)) for m,n in req if d%m and d%n)
        z=max(miss,key=lambda t:min(t),default=None)
        if z is None:best=d
        else:stack.extend(sorted(z,reverse=True))
    assert all(best%m==0 or best%n==0 for m,n in req)
    if best<=20000:
        assert not any(all(d%m==0 or d%n==0 for m,n in req) for d in range(1,best,2))
    return best,len(seen)

def case(X,N,k,T,sp):
    end=N+2*k
    assert 3*X>=end and X**2/T**2>3*X
    y=X/T
    edges=[];degree=collections.Counter()
    for m,n in pairs(N,k):
        p,q=sp[m],sp[n]
        if min(p,q)<=y:continue
        edges.append((p,q))
        for u in {p,q}:degree[u]+=1
        assert p>m//p and q>n//q
    c=sum(d*(d-1)//2 for d in degree.values())
    # 选端；任意点覆盖足够。较低底价一端优先，除非高端度数更大。
    covered=set()
    for p,q in sorted(edges,key=lambda z:-(degree[z[0]]+degree[z[1]])):
        if p not in covered and q not in covered:
            covered.add(max((p,q),key=lambda u:(degree[u],-u)))
    matched=set();lb=0.
    for p,q in sorted(edges,key=lambda z:degree[z[0]]+degree[z[1]]):
        if p in matched or q in matched:continue
        matched.update((p,q));lb+=math.log(min(p,q))
    def base():
        for p in range(3,min(end,math.floor(y)+1),2):
            if sp[p]==p:
                v=p
                while v<=end//p:v*=p
                yield v
    bottom=math.fsum(math.log(v) for v in base())
    paid=math.fsum(math.log(p) for p in covered)
    assert all(sp[m]<=y or sp[n]<=y or sp[m] in covered or sp[n] in covered for m,n in pairs(N,k))
    elementary=(len(edges)-c)*math.log(y)
    lo=max(elementary,lb)
    assert lo<=bottom+paid+1e-8
    return {'X':X,'N':N,'k':k,'T':T,'E':len(edges),'C':c,'边减碰撞下界':elementary,
            '匹配下界':lb,'下界':lo,'上界':bottom+paid,'底价':bottom,'补项':paid}

def main():
    small=[(n,k) for n in [12,20,32,50,64,90,120,150] for k in [1,2,4]]
    big=[(X,X+2*math.floor(X*(2*j+1)/20),k) for X in [4096,32768,131072]
         for j in range(5) for k in [1,2,math.ceil(math.log(X))]]
    sp=table(max(n+2*k for x,n,k in big))
    answer=[]
    for N,k in small:
        d,num=exact(N,k)
        z=case(N,N,k,1.5,sp)
        assert z['下界']-1e-9<=math.log(d)<=z['上界']+1e-9
        z.update(D=d,logD=math.log(d),搜索状态=num)
        answer.append(z)
    groups=collections.defaultdict(list)
    for X,N,k in big:
        T=max(1,math.log(X)/k)
        # 临界附近 T=1 会错过大部分边。加一个固定阈值以比较。
        for t in sorted({T,3.0}):
            z=case(X,N,k,t,sp)
            if k<=2:z['渐近主项']=N*k*math.log(T)**2/(4*math.log(X))
            groups[(X,k,t)].append(z)
            answer.append(z)
    out={'说明':'X 小时逐对求最小 D，较大时上下界。临界 k 的固定 T=3 行只用于看下界。','结果':answer}
    pathlib.Path(__file__).with_name('simultaneous.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    for key,z in groups.items():
        print(key,*[round(sum(s[name]/s['N'] for s in z)/len(z),6) for name in ['下界','上界']])
if __name__=='__main__':main()
