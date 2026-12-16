"""X55 独立分路，标准库。先从单行算术记录再汇总，坐标均为自然对数。"""
import bisect, collections, itertools, json, math, pathlib, random
ROOT=pathlib.Path(__file__).resolve().parent
cfg=json.loads((ROOT/'plan.json').read_text())
H=math.sqrt(9/8)
C=2*(H-1)**2/3

def sieve(n):
    a=bytearray(b'\x01')*(n+1)
    a[0:2]=b'\x00\x00'
    for p in range(2,math.isqrt(n)+1):
        if a[p]:
            i=p*p
            a[i:n+1:p]=bytes((n-i)//p+1)
    return a

def primes(n):
    return [x for x,ok in enumerate(sieve(n)) if ok]

def small_factors(n,ps):
    f=[]
    for p in ps:
        if p*p>n: break
        while n%p==0:
            f.append(p)
            n//=p
    if n>1: f.append(n)
    return f

def segment(l,h,ps):
    a=bytearray(b'\x01')*(h-l+1)
    for p in ps:
        if p*p>h:break
        q=max(p*p,(l+p-1)//p*p)
        if q<=h: a[q-l:h-l+1:p]=bytes((h-q)//p+1)
    return a

def singular(n,ps):
    return 2*math.prod((p-1)/(p-2) if n%p==0 else 1.0 for p in set(small_factors(n,ps)) if p>2)*math.prod(1-1/(p-1)**2 for p in ps if p>2)

def difference(ts):
    d=[(0.,1)]
    for x in ts: d+= [(y+x,-s) for y,s in d]
    return d

def F(t):
    return max(1-2*t,0.)**2

def positive_integral(a,b,c,l,h):
    """所有实根切分，区间上二次式精确 Simpson 积分。"""
    roots=[]
    if abs(a)<1e-12:
        if abs(b)>1e-12: roots=[-c/b]
    elif b*b>=4*a*c:
        u=math.sqrt(b*b-4*a*c)
        roots=[(-b+u)/(2*a),(-b-u)/(2*a)]
    pts=sorted([l,h]+[r for r in roots if l<r<h])
    def g(x):return max(0.,(a*x+b)*x+c)
    return sum((y-x)*(g(x)+4*g((x+y)/2)+g(y))/6 for x,y in zip(pts,pts[1:]))

def integrated_column(ts,l,h):
    if l>=h: return 0
    ds=difference(ts)
    base=sum(u*F(x) for x,u in ds)
    pts=sorted([l,h]+[.5-x for x,u in ds if l<.5-x<h])
    val=0.
    for x,y in zip(pts,pts[1:]):
        a,b,c=0.,0.,base
        for z,u in ds:
            if z+(x+y)/2<.5:
                a-=4*u
                b+=4*u*(1-2*z)
                c-=u*(1-2*z)**2
        val+=positive_integral(a,b,c,x,y)
    return val

def window(N):
    L=math.log(N)
    flags=sieve(N)
    ps=primes(250000)
    S=singular(N,ps)
    subset=[p for p in range(N//4+1,N//3+1) if flags[p]]
    out={'N':N,'左素数数':len(subset),'S截断':S}
    mid=[]
    for k in [0,1]:
        tab=collections.defaultdict(float)
        mult=L**2/(S*C*N)
        for p in subset:
            u=p if k==0 else (p+210 if p+210<=N//3 else N//4+1+(p-N//4-1)%210)
            n=N-u
            R=math.log(3*n/(2*N))
            f=max(0.,min(math.log(H),R)-max(0.,R-math.log(H)))
            fac=small_factors(n,ps)
            if len(set(fac))!=len(fac): continue
            ts=[math.log(q)/math.log(n) for q in fac]
            b2=sum(s*F(z) for z,s in difference(ts))
            tab['有号总量']+=mult*f*b2
            if len(fac)==1:
                tab['G']+=mult*f
                tab['真对或异位命中']+=1
                continue
            charge=mult*f*max(b2,0.)
            tab['全正部合数']+=charge
            q=fac[0]
            V0=2*N/(3*(n//q))
            l=max(math.log(q/H),math.log(V0))
            h=min(math.log(q),math.log(H*V0))
            assert abs(h-l-f)<5e-14
            x=max(.08*L,l);y=min(.5*L,h,math.log(fac[1]/H))
            tab['小因子舍弃']+=min(f,max(0.,.08*L-l))*mult*max(b2,0.)
            tab['近邻舍弃']+=(max(0.,h-x)-max(0.,y-x))*mult*max(b2,0.)
            tab['实投影前']+=max(0.,y-x)*mult*max(b2,0.)
            proj=integrated_column([math.log(q)/L for q in fac[1:]],x/L,y/L)*L
            tab['投影E']+=mult*proj
        assert abs(tab['小因子舍弃']+tab['近邻舍弃']+tab['实投影前']-tab['全正部合数'])<1e-9
        tab['冻结差']=tab['投影E']-tab['实投影前']
        tab['合数负部']=tab['全正部合数']+tab['G']-tab['有号总量']
        mid.append(dict(tab))
    out['真实'],out['同210移位']=mid
    return out

def J_cost(qs,z,ps):
    return sum(1/a for x,y in itertools.combinations(qs,2) for a in set(small_factors(y-x,ps)) if a>z)

def subtable(N,c,ps,flags,low,rng):
    L=math.log(N)
    ell=math.log(L)
    z=L/ell
    WP=[p for p in ps if p<=z]
    W=math.prod(WP); phi=math.prod(p-1 for p in WP)
    P=W/(phi*L)
    A=int(c*math.sqrt(N));V=2*N/(3*A);X=V/W
    assert V*H<(A*H)**2
    left=[p for p in ps if A<=p<=A*H]
    right=[p for p in ps if V<=p<=V*H and p>A*H]
    assert ps[-1]>V*H
    r=int(math.log(X)/math.log(1/(1.1*P)))
    cells=collections.defaultdict(list)
    col=collections.defaultdict(list)
    for q in left: cells[q%W].append(q)
    for b in right: col[b%W].append(b)
    tests=[('真实',[]),('同余轮换',[]),('独立',[])]
    n=0
    adm=0
    for a,qs in cells.items():
        for d,bs in col.items():
            if math.gcd(N-a*d,W)!=1:continue
            adr=[N-q*b for q in qs for b in bs]
            assert len(adr)==len(set(adr))
            assert all(N/4<=x<=N/3 for x in adr)
            adm+=len(adr)
            f=[int(flags[x-low]) for x in adr]
            for (_,arr),bits in zip(tests,[f,f[1:]+f[:1],[int(rng.random()<P) for x in adr]]):
                ncols=len(bs)
                masks=[sum(x<<j for j,x in enumerate(bits[i*ncols:(i+1)*ncols])) for i,q in enumerate(qs)]
                arr.append((qs,bs,masks))
    def scan(arr,defect):
        total=valid=hit=hit0=0
        best=None
        raw4=0
        norm=0
        edge=0
        for qs,bs,masks in arr:
            edge+=sum(bin(m).count('1') for m in masks)
            for m,t in itertools.combinations(masks,2):
                u=bin(m&t).count('1')
                raw4+=u*(u-1)
            norm+=len(qs)*(len(qs)-1)//2*len(bs)*(len(bs)-1)
            for idx in itertools.combinations(range(len(qs)),r):
                common=(1<<len(bs))-1
                for i in idx:common&=masks[i]
                total+=1
                nc=bin(common).count('1')
                hit0+=nc>=math.exp(.08*r)
                sel=[qs[i] for i in idx]
                j=J_cost(sel,z,ps)
                if j>r/math.sqrt(ell): continue
                valid+=1
                hit+=nc>=math.exp(.08*r)
                if best is None or nc>best['公共列数']:
                    commoncols=[b for u,b in enumerate(bs) if common>>u&1]
                    best={'公共列数':nc,'行':sel,'列':commoncols,'J':j}
                    if not defect and nc>=2:
                        x,y=sel[:2];u,v=commoncols[:2]
                        p,q,s,t=N-x*u,N-x*v,N-y*u,N-y*v
                        assert all(flags[t-low] for t in [p,q,s,t])
                        assert len(set([p,q,s,t]))==4
                        assert N*(p+t-q-s)==p*t-q*s
                        best['四角']=[p,q,s,t]
        return {'边数':edge,'相对边率':edge/(P*adm) if adm else None,
            '无重复C4相对率':raw4/(norm*P**4) if norm else None,
            '行组数含列类':total,'碰撞后行组数':valid,'过门槛':hit,'去碰撞门槛':hit0,'最大':best}
    data={'A':A,'V':V,'W':W,'行数':len(left),'列数':len(right),'r':r,'p0':P,
          '底数_Xp0^r':X*P**r,'允许格单元数':adm,
          '公共列门槛':math.ceil(math.exp(.08*r))}
    for k,(name,arr) in enumerate(tests):
        data[name]=scan(arr,k>0)
    assert data['真实']['边数']==data['同余轮换']['边数']
    return data

def test_rect(N):
    ps=primes(100000)
    low=N//4
    flags=segment(low,N//3+1,ps)
    rng=random.Random(5511+N)
    src=small_factors
    # 同一 N 的真实素数对，独立于乘积表的任意一条边。
    # 从 3 开始试，直接试除到平方根。
    pair=None
    for p in ps:
        q=N-p
        if not any(q%u==0 for u in ps if u*u<=q):
            pair=[p,q];break
    assert pair is not None
    return {'N':N,'真素数对':pair,'读数':[subtable(N,c,ps,flags,low,rng) for c in cfg['相对行位置']]}

def asymptotic():
    out=[]
    for L in (1000,10000,100000,1000000,10000000):
        z=L/math.log(L);ps=primes(int(z));w=sum(map(math.log,ps))
        p0=math.prod(p/(p-1) for p in ps)/L
        for t in (.28,.45):
            logX=(1-t)*L+math.log(2/3)-w
            r=int(logX/math.log(1/(1.1*p0)))
            out.append({'L':L,'t':t,'r':r,'logW':w,'p0':p0,
             'log_局部未校准除以r':(logX+r*math.log(p0))/r,
             'log_共同列扣固定常数前除以r':(logX+r*math.log(1.2*p0)+math.log(.005*p0/L**2))/r})
    return out

def export(name,obj):
    (ROOT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')

if __name__=='__main__':
    export('window.json',[window(n) for n in cfg['全窗']])
    export('rectangles.json',[test_rect(n) for n in cfg['矩形原例']+cfg['迁移']])
    export('size.json',asymptotic())
