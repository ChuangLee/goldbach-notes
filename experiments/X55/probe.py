import math

def Hratio(x,y,z):
 x,y,z=sorted((x,y,z))
 if z>=.5:return 8/z
 return (8-2*(1-2*z)**2/(x*y))/z
def avg(m):
 i3=i4=0
 D=[]
 for i in range(m):
  t=(i+.5)/m
  F=sum(Hratio(t*(j+.5)/m,t*(1-(j+.5)/m),1-t) for j in range(m))/m
  D.append(t*F/(12*math.sqrt(2)))
 i3=2*math.sqrt(2)*sum(D)/m
 i4=sum(x*y for x,y in zip(D,reversed(D)))/m
 return i3,i4,2+i3+i4,(3.487489/(2+i3+i4))**4,max(D)
for m in [10,100,200,500,1000,2000]:print(m,avg(m))
