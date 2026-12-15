"""核对反射/顺向重排、固定模、相位、同一集合两次拆分的核。"""
import math, pathlib, json, itertools
import numpy as np

def sieve(x):
    out=bytearray(x+1)
    for p in range(2,x+1):
        if out[p]:continue
        v=p
        while v<=x:
            for k in range(v,x+1,v):out[k]+=1
            v*=p
    assert (out[12],out[27],out[49])==(3,3,2)
    return out

def edges(N,T,m,sign,om):
    good=bad=lost=0;example=None
    for c in [5,7,11,13]:
        if math.gcd(c,N*m)>1:continue
        for a in range(T*c+1,2*T*c):
            for j in range(1,T):
                b=a-c*j
                if b<=T*c or math.gcd(a,b)>1 or math.gcd(a*b,c*N*m)>1:continue
                assert ((a-b)%m==0)==(j%m==0)
                if j%m:continue
                start=(-sign*N*pow(a,-1,c))%c
                for u in range(start,N//a+1,c):
                    if u==0 or a*u>=N:continue
                    la,lb=(N+sign*a*u)//c,(N+sign*b*u)//c
                    assert c*la==N+sign*a*u and c*lb==N+sign*b*u
                    v=b*la;w=a*lb
                    assert w-v==j*N and (c*v-b*N)==sign*u*a*b
                    assert (u*a)%m==(u*b)%m
                    assert v//b==la and w//a==lb
                    good+=1
                    # 以 k=7 为例，三组对比为共轭、共同、单端。
                    for r,s in [(2,5),(2,2),(0,3)]:
                        left=r*(om[b]-om[a])+s*(om[lb]-om[la])
                        right=s*(om[w]-om[v])
                        assert (left-right-(r+s)*(om[b]-om[a]))%7==0
                        if (r+s)%7==0:assert (left-right)%7==0
                        elif s==2 and (left-right)%7:
                            bad+=1
                            if example is None:
                                example=[a,b,c,u,v,w,left%7,right%7]
                    # 交换两个位置的符号或把 jN 错看成 j 会出现的损失
                    if w-v!=j:lost+=1
    return {'N':N,'T':T,'模':m,'方向':sign,'真实边':good,
            '共同相位误删首错':example,'共同相位误删错数':bad,'漏N错数':lost}

def kernel():
    # 这是有限的独立选素数模型，单元格取粗格，作用只在检查恒等式。
    p=[5,7,11,13,17,19,23];n=len(p);D=3
    val=[];mass=[]
    for mask in range(1<<n):
        val.append(math.prod(t for j,t in enumerate(p) if mask>>j&1))
        mass.append(math.prod((1/t if mask>>j&1 else 1-1/t) for j,t in enumerate(p)))
    index=lambda v: int(math.log(v)//2)*2+(v%D)-1
    dim=max(map(index,val))+1
    result=[]
    for angle in [0,.25,1/3,.5]:
        z=np.exp(2j*math.pi*angle)
        C=np.zeros((dim,len(val)),complex);pair=np.zeros((dim,dim),complex)
        for mask,prob in enumerate(mass):
            inds=[sub for sub in range(mask+1) if not sub&~mask]
            for b in inds:
                C[index(val[b]),mask]+=math.sqrt(prob)*z**bin(b).count("1")/len(inds)
            for u in inds:
                for v in inds:
                    # 共同部分不另乘；独占两边用相反符号。
                    phase=z**(bin(u&~v).count("1")-bin(v&~u).count("1"))
                    pair[index(val[u]),index(val[v])]+=prob*phase/len(inds)**2
        err=float(np.abs(pair-C@C.T.conj()).max())
        assert err<1.e-12
        result.append({'角':angle,'核最大绝对差':err,
                       '算子范数':float(np.linalg.svd(C,compute_uv=False)[0])})
    return result

def table(N,m,a,k,om):
    counts=[[0]*k for _ in range(k)]
    for n in range(a if a else m,N,m):
        counts[om[n]%k][om[N-n]%k]+=1
    total=sum(map(sum,counts))
    diff=sum(abs(counts[i][j]-counts[i-1][j-1]) for i in range(k) for j in range(k))/(2*total)
    def four(r,s):
        v=sum(counts[i][j]*np.exp(2j*math.pi*(i*r+j*s)/k)
                   for i in range(k) for j in range(k))/total
        return [float(v.real),float(v.imag)]
    return {'N':N,'固定模':m,'固定类':a,'k':k,'有序计数':counts,
            '同时加一总变差':diff,'共同相位':four(1,1),'共轭相位':four(1,-1)}

if __name__=='__main__':
    T=8;mx=65536
    om=sieve(2*T*mx*2+3)
    out={'实地址重排':[edges(N,T,m,s,om) for N in [4096,30030,65536]
                    for m in [1,2,3] for s in [-1,1]],
         '合成拆分模型':kernel(),
         '实地址相位表':[table(N,m,1,k,om) for N in [4096,30030,65536,510510,2097152]
             for m in [2,5] for k in [2,3,5]]}
    pathlib.Path(__file__).with_name("twist.json").write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print('有序边',sum(z['真实边'] for z in out['实地址重排']))
    print('误删相位',sum(z['共同相位误删错数'] for z in out['实地址重排']))
    print(out['合成拆分模型'])
    print(out['实地址相位表'][-5])
