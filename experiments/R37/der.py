"""R37 light check. Arithmetic derivative n' (p'=1, Leibniz) is Leibniz but not additive.
Integer analogue of Pellet's chi(Res(f,f')): Jacobi(n'/n). Claim: = (-1)^C(t,2), t = #prime factors = 3 mod 4."""
import json, math
def jac(a,n):
    a%=n; r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): r=-r
        a,n=n,a
        if a%4==3 and n%4==3: r=-r
        a%=n
    return r if n==1 else 0
def fac(n):
    f=[];d=2
    while d*d<=n:
        while n%d==0: f.append(d); n//=d
        d+=1
    if n>1: f.append(n)
    return f
ok=bad=0; byt={}
for n in range(3,300000,2):
    f=fac(n)
    if len(set(f))<len(f): continue
    d=sum(n//p for p in f); t=sum(1 for p in f if p%4==3)
    s=jac(d,n); pred=(-1)**(t*(t-1)//2)
    ok+= s==pred; bad+= s!=pred; byt[t]=byt.get(t,0)+1
print(json.dumps({'checked':ok+bad,'exceptions':bad,'by_t':byt}))
