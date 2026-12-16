"""检查公分母构造。D 以素数幂列表表示，不展开大乘积。"""
import math, array, pathlib, json, collections
def calc(N):
    spf=array.array('I',range(N))
    for p in range(2,math.isqrt(N-1)+1):
        if spf[p]==p:
            for k in range(p*p,N,p):
                if spf[k]==k:spf[k]=p
    T=math.log(N);Y=N/T
    def large(k):
        while k>1 and spf[k]<=Y:k//=spf[k]
        return k
    base={p:p for p in range(3,int(Y)+1,2) if spf[p]==p}
    for p in base:
        while base[p]<=N//p:base[p]*=p
    total=math.fsum(math.log(q) for q in base.values())
    unprotected=set()
    selected=set()
    graph=set()
    essential=[]
    prime_rows=[]
    tab=collections.Counter()
    for n in range(1,N//2+1,2):
        m=N-n
        p=large(n);q=large(m)
        if p==1 or q==1:continue
        a=n//p;b=m//q
        assert spf[p]==p and spf[q]==q and a<T and b<T
        tab['双大因子']+=1
        if math.gcd(a,b)==1:tab['余因子互素']+=1
        if a==1 or b==1:tab['至少一端素数']+=1
        graph.add((p,q))
        if 3*min(p,q)>N:
            essential.append((p,q))
            assert a==b==1
            if p==q:tab['相等']+=1
        if a==1:prime_rows.append(q)
        if b==1:prime_rows.append(p)
        unprotected.add(min(p,q))
        if 3*min(p,q)<=N:selected.add(min(p,q))
        elif 3*max(p,q)>N: selected.add(max(p,q))
    # 任取大小两种保护方向，互换不得影响其他边。
    small={p for p in unprotected if 3*p>N}
    big={p for p in selected if 3*p>N}
    assert len(essential)==len(small)==len(big)
    for p,q in graph:
        assert (p in selected or q in selected) and (p in unprotected or q in unprotected)
    for n in range(1,N,2):
        p=large(n)
        if p==1 or p in unprotected:continue
        q=large(N-n)
        assert q==1 or q in unprotected
    # p<=Y 的余数也要加大素因子，再得仅强制余数一端的上界。
    for p in base:
        q=large(N-p)
        if q>1: prime_rows.append(q)
    assert all(large(N-p) in setprime for setprime in [set(prime_rows)|{1}]
               for p in range(3,N,2) if spf[p]==p)
    h=lambda Q:math.fsum(math.log(x) for x in Q)
    price=total+h(unprotected)
    r=N//4
    def det(c):
        g=math.lgamma
        return (r*(price-math.log(2))+2*math.fsum(g(i+1) for i in range(r))
                 -math.fsum(g(i+r+c/2)-g(i+c/2) for i in range(r)))/r**2
    return {'N':N,'r':r,'两行列式对数除r平方':[det(1),det(N-4*r+3)],'T':T,'Y':Y,'底表对数':total,
       '全表对数':total+h(unprotected),'只看素数行对数':total+h(set(prime_rows)),
       '全表对数除N':(total+h(unprotected))/N,
       '大端限制后最低必须另付对数':h(small),
       '大端限制后最高最简另付对数':h(big),
       '极小中央选集数以2为底对数':len(essential)-tab['相等'],
       '中央素数配对数':len(essential),'首例':essential[:2],
       '计数':dict(tab)}
if __name__=='__main__':
    out=[calc(n) for n in [4096,12346,30030,65536,262144,510510,1000002,2097152]]
    pathlib.Path(__file__).with_name('cover.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    for x in out: print(x['N'],x['全表对数除N'],x['中央素数配对数'],x['计数'])
