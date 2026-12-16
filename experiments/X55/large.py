"""直接在奇分拆上复算 LARGE.md。判幂边界保留近界整数检测。"""
import array, math, json, pathlib
from fractions import Fraction as Fr
from collections import Counter

def table(max_n):
    sp=array.array('I',[1])*(max_n+1)
    for p in range(3,max_n+1,2):
        if sp[p]==1:
            for n in range(p,max_n+1,2*p):sp[n]=p
    return sp

def near(p,N,t,x):
    if abs(x-t)>1e-12:return x>t
    r=Fr(t).limit_denominator(3000)
    return p**r.denominator>N**r.numerator

def calc(N,sp):
    h=math.log(N); size=N//2
    a=float(Fr(3,4)+Fr(1,2508))
    # N 皆偶。奇数 p 不会落在本次使用的有理幂边界。
    weight={1:0.0}
    def w(p):
        u=weight.get(p)
        if u is None:u=weight[p]=math.log(p)/h
        return u
    def side(p,x):
        if p*p<N:return 0
        return 1+near(p,N,a,x)
    blocks=[[0.]*3 for _ in range(3)]
    counts=[[0]*3 for _ in range(3)]
    bc=0.;nbc=0;pp=0;hreal=0
    for n in range(1,N//2+1,2):
        p=sp[n];q=sp[N-n]
        x=w(p);y=w(q)
        i=side(p,x);j=side(q,y)
        rep=1 if 2*n==N else 2
        def add(i,j):
            counts[i][j]+=1
            blocks[i][j]+=x*y
        add(i,j)
        if rep==2:add(j,i)
        if i and j:
            if 14*(x+y)+5*max(x,y)<17:
                bc+=rep*x*y;nbc+=rep
        if p==n and q==N-n:pp+=rep
        if min(p,q)**4>N**3:hreal+=rep
    assert pp>0 and counts[2][2]>0 and sum(map(sum,counts))==size
    b=[[x/size for x in l] for l in blocks]
    m=b[1][1];hh=b[2][2]
    bb=m+2*b[1][2]+hh
    assert abs(hh-(bb-2*(m+b[1][2])+m))<1e-12
    return {'N':N,'分母':size,'有序计数':counts,'最大因子对数权':b,
         '两端都过三四':hreal,'两端都过临界':counts[2][2],'双素':pp,
         'BB':bb,'BB减四分之一':bb-.25,'MH加MM':m+b[1][2],
         'MH加MM减理论':m+b[1][2]-.5*(a-.5),
         'R有序计数':nbc,'R质量':bc/size,'R理论':1/2508,
         '式4有限差':hh-(.75-a+m)}
if __name__=='__main__':
    targets=[4096,12346,30030,65536,262144,510510,1000002,2097152,3000002,4194304]
    sp=table(max(targets))
    for n in range(1,2001,2):
        k=n;trial=1;d=3
        while d<=k:
            while k%d==0:k//=d;trial=d
            d+=2
        assert sp[n]==trial
    data={'临界':str(Fr(3,4)+Fr(1,2508)),'边界坐标':[str(Fr(1,2)+Fr(1,d)) for d in [38,66]],
          '说明':'判最大因子的表只在行列 1 和 2 上给 K_N。行列 0 只含该端最大因子。w=1 全段。', '结果':[calc(n,sp) for n in targets]}
    pathlib.Path(__file__).with_name('large.json').write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
    for z in data['结果']:
        print(z['N'],*(z[k] for k in ['两端都过临界','双素','BB减四分之一','R有序计数','R质量','式4有限差']))
