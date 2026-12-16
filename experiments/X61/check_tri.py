"""Pure Python, using exact integer tests. Run next to tri990-2-*.bin.xz."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json,lzma,struct,sys

def upper(a):
 w=3*a-1; t=w/(2*a); assert 0<t<=F(1,2) and 0<w<=F(1,2)
 u=sum(t**k/k for k in range(1,65))
 v=sum(w**(j+k+1)*(F((-1)**j)+F(1,2**(j+1)))/(k*(j+k+1)) for k in range(1,65) for j in range(64))
 # |tail| of log and either geometric series <= 2^-63. Integrated total error < 2^-59.
 b=u+v+F(1,2**59)
 return {'pair':float(u),'triple':float(v),'sum_upper_ceil_1e12':-(-b*10**12//1)}
def ramp(d,a):
 m=F(1,3); c=(1-a)/2
 w=1-d-m; t=(d-w)/(d+w)
 assert 0<t<=F(1,2) and (m-a)/w<F(1,8) and (c-m)/w<F(1,8)
 logs=[1-2*sum(t**(2*k+1)/(2*k+1) for k in range(40))]
 logs.extend(-1/(k*w**k) for k in range(1,25))
 circle=[(-1)**k/m**(k+1)+1/(1-m)**(k+1) for k in range(25)]
 product=[F(0)]*49
 for i,u in enumerate(logs):
  for j,v in enumerate(circle): product[i+j]+=u*v
 def interval(b,e,v):
  return sum(t*((v*(e**(k+1)-b**(k+1))/(k+1))+(e**(k+2)-b**(k+2))/(k+2))/(c-a) for k,t in enumerate(product))
 # Both Taylor ratios are <1/8, the atanh ratio is <=1/2.
 delta=interval(a-m,F(0),m-a)+interval(F(0),c-m,m-c)
 val=F(upper(d)['sum_upper_ceil_1e12'],10**12)+delta+F(1,2**55)
 return {'a':str(a),'delta':float(delta),'ceil_1e12':-(-val*10**12//1)}
def lower(n=990,cut=2):
 B=2*n;den=10**6
 total=0;cells=0;cert=[]
 for b in (1,2):
  path=Path(__file__).with_name(f'tri{n}-{cut}-{b}.bin.xz')
  raw=lzma.decompress(path.read_bytes())
  vals=iter(x[0] for x in struct.iter_unpack('<Q',raw))
  cert.append(hashlib.sha256(raw).hexdigest())
  accum=[0]*n
  for i in range(cut,n-cut):
   for j in range(i,n-cut):
    k=B-b-i-j
    if not j<=k<n-cut:continue
    g=next(vals);cells+=1
    # maximize xyz over the cell at sum 1 by equalization to the cell walls
    a=[i,j,k];d=1
    if i==k:
     a=[B]*3;d=3;mult=1
    elif i==j and b==1:
     a=[2*i+1,2*i+1,2*k];d=2;mult=3
    elif j==k and b==2:
     a=[2*i+2,2*j+1,2*k+1];d=2;mult=3
    else:
     a[:b]=[x+1 for x in a[:b]];mult=3 if i==j or j==k else 6
    assert g*a[0]*a[1]*a[2]<=den*(B*d)**3
    total+=mult*g
    for p in (i,j,k):accum[p]+=mult*g
  assert next(vals,None) is None
  for i,c in enumerate(accum):
   m=F(2*i+1,2*B);x=F(i+b-1,B)
   tangent=1/m+1/(1-m)+(x-m)*(-1/m**2+1/(1-m)**2)
   assert F(c,den*6*B)<=tangent
 val=F(total,den*6*B*B)
 assert val>F(89317,100000)
 return {'n':n,'cut':cut,'cells':cells,'sha256_raw':cert,'prime':str(val),'decimal':float(val)}
report={'half':upper(F(1,2)),'501':upper(F(499,1000)) ,'ramp_501':ramp(F(499,1000),F(127,400)),'ramp_half':ramp(F(1,2),F(3162,10000)),'primal':lower()}
assert report['half']['sum_upper_ceil_1e12']<=901335000000
if '--verify' in sys.argv:assert report==json.loads(Path(__file__).with_name('tri.json').read_text())
print(json.dumps(report,indent=2))
