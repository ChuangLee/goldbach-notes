# 有限玩具：S=<2,3> 作用在 Z/M 上（Furstenberg x2x3 的有限版）。单位的轨道大小 = |<2,3> mod M|。
# 看「小轨道」出现在哪些 M：刚性在有限世界只到 (log M)^2 量级。
import math
def sub(M,gens):
    seen={1}; st=[1]
    while st:
        x=st.pop()
        for g in gens:
            y=x*g%M
            if y not in seen: seen.add(y); st.append(y)
    return len(seen)
rows=[]
for M in range(5,60001,2):
    if M%3==0: continue
    s23=sub(M,(2,3)); rows.append((s23/ (math.log(M)**2),s23,M))
rows.sort()
print("smallest |<2,3> mod M| / (log M)^2, M<=60000, gcd(M,6)=1:")
for r in rows[:8]: print("  M=%d  |<2,3>|=%d  ratio=%.2f  |<2>|=%d"%(r[2],r[1],r[0],sub(r[2],(2,))))
cnt=sum(1 for r in rows if r[1]<r[2]**0.5)
print("M with |<2,3> mod M| < sqrt(M): %d of %d"%(cnt,len(rows)))
