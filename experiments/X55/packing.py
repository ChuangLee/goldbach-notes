"""标量测试的局部装箱对偶。连续背包用向下取整，价格是严格可行上近似。"""
import numpy as np, math, json, pathlib
class Dual:
    def __init__(self,b,c):
        # f_j <= b_j 全部从饱和开始，非基变量是松弛量
        n=len(c);self.dim=n
        self.table=np.zeros((n+1,n+1));self.table[1:,1:]=np.eye(n)
        self.table[1:,0]=b; self.table[0,0]=c@b; self.table[0,1:]=c
        self.B=list(range(n));self.N=list(range(n,2*n));self.pivots=0
    def read(self):
        u=np.zeros(self.dim)
        for i,r in enumerate(self.B):
            if r<self.dim:u[r]=self.table[i+1,0]
        return u
    def cut(self,cnt):
        c=np.zeros(self.dim);b=1.
        for j,r in enumerate(self.N):
            if r<self.dim:c[j]=cnt[r]
        for i,r in enumerate(self.B):
            if r<self.dim:
                v=cnt[r]
                if v:b-=v*self.table[i+1,0];c-=v*self.table[i+1,1:]
        self.table=np.vstack((self.table,np.r_[b,c]));self.B.append(self.dim+len(self.B))
        T=self.table
        while True:
            i=int(T[1:,0].argmin())+1
            if T[i,0]>=-1.e-10:return
            row=T[i,1:];poss=np.flatnonzero(row< -1.e-10)
            if len(poss)==0:raise ValueError("dual infeasible")
            j=int(poss[np.argmin(T[0,1:][poss]/-row[poss])])+1
            self.B[i-1],self.N[j-1]=self.N[j-1],self.B[i-1]
            pivot=T[i,j];T[i,j]=1.
            v=T[i,:].copy()/pivot
            col=T[:,j].copy()
            T[:,j]=0.;T-=col[:,None]*v[None,:];T[i,:]=v
            self.pivots+=1
            if self.pivots>10000:raise ValueError('pivot cap')

def separation(f,D):
    n=D-1; dp=np.zeros(D); last=np.zeros(D,dtype=int)
    for i in range(1,D):
        v=f[:i]+dp[i-1::-1][:len(f)]
        j=int(np.argmax(v));dp[i]=v[j];last[i]=j
    c=np.zeros(len(f))
    while n>0:
        j=last[n];c[j]+=1;n-=j+1
    return dp[-1],c

def run(D,t=.75):
    a=np.arange(1,D//2,dtype=float)
    x,w=np.polynomial.legendre.leggauss(48)
    x=(a[:,None]+.5*(1+x[None,:]))/D
    d=1-2*np.log(2*np.minimum(t,1-x))
    cost=(d/x@w)/(2*D)
    opt=Dual(1/np.floor((D-1)/a),cost)
    for steps in range(2000):
        f=opt.read()
        v,c=separation(f,D)
        if v<=1+1.e-8:break
        opt.cut(c)
    else:raise ValueError('cut cap')
    base=1-2*math.log(2*t)
    return {'D':D,'t':t,'分格最大值':float(cost@f),'须超过':base,'最大违例':float(v-1),
            '次数':steps,'枢轴':opt.pivots,'f':f.tolist()}

if __name__=='__main__':
    out=[]
    for d in [12,24,48,96,192,384]:
        z=run(d);out.append(z)
        print(d,z['次数'],z['分格最大值'],z['须超过'])
    pathlib.Path(__file__).with_name('packing.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
