# F_p 中乘法子群 A：E={a!=0: a 不在 A+A}；验 |E|<=p^3/|A|^3、E 是 A-陪集之并、|A|^4>p^3 => E 空
def isprime(n): return n>1 and all(n%q for q in range(2,int(n**.5)+1))
def prim_root(p):
    fs=[q for q in range(2,p) if (p-1)%q==0 and isprime(q)]
    for g in range(2,p):
        if all(pow(g,(p-1)//q,p)!=1 for q in fs): return g
cnt=0;viol=0;tight=[]
for p in [q for q in range(5,400) if isprime(q)]:
    g=prim_root(p)
    for d in range(1,p):
        if (p-1)%d: continue
        A={pow(g,d*i,p) for i in range((p-1)//d)}
        S={(x+y)%p for x in A for y in A}
        E=set(range(1,p))-S
        cnt+=1
        assert all(((t*a)%p in E) for a in E for t in A)
        if len(E)>p**3/len(A)**3+1e-9: viol+=1
        if len(A)**4>p**3 and E: viol+=1
        if E and len(A)**4>0.3*p**3: tight.append((p,len(A),len(E),round(len(A)/p**.75,3)))
print("cases",cnt,"violations",viol); print("nonempty E with |A|>0.67 p^(3/4):",tight[:15])
