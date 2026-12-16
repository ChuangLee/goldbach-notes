import numpy as np
from scipy.stats import qmc
def pts(n):
 x,y,z,w=qmc.Sobol(d=4,scramble=True,seed=40947).random_base2(n).T
 def pair(x,y):
    t=17/33+(2/3-17/33)*x
    # max piece=1-t, min∈[2t-1,t/2]
    d=(2*t-1)+(1-1.5*t)*y
    p=t-d
    weight=(2/3-17/33)*(1-1.5*t)/((1-t)*p*d)
    return t,d,p,weight
 return pair(x,y),pair(z,w)
def test(p,d,e):
 h=p+d+e-1
 c=p+e<1
 c&=(5*p+6*d+2*e<4)
 c&=(2*p+2*d+3*e<3)
 for k in [2,3,4]:
    c|=((2*k-1)*h<p)&((2*k-1)*h+e<p+k*d)&(2*k*h<e)&(2*h<d)
 return c
def run(n):
 (x,d,p,f),(y,e,q,g)=pts(n)
 h=f*g
 yes=test(p,d,y)|test(d,p,y)|test(q,e,x)|test(e,q,x)
 m=h.mean()
 print(n,m,(h*yes).mean(), 1-4*(h*(~yes)).mean(),1-4*(h*(np.maximum(x,y)>6/11)).mean())
 for t in [.525,.535,.545,.555,.56,.57,.58,.59,.60]:
  print(round(t,3),round((h*(~yes)*(np.minimum(x,y)<=t)).mean(),6),round((h*yes*(np.maximum(x,y)<=t)).mean(),6))
if __name__=='__main__':run(19)
