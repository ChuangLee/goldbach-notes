from itertools import product
import math, json

def legendre(a,p):
    x=pow(a,(p-1)//2,p)
    return x if x<2 else -1

def simulation(slots,Q,ext):
    assert math.gcd(Q,math.prod(ext))==1
    codes=[]
    for k,slot in enumerate(slots):
        def bits(p):
            return sum((legendre(p,ext[(i+k)%len(ext)])==-1)<<i for i in range(len(ext)))
        codes.append([(legendre(p,Q),bits(p)) for p in slot])
    size=2**len(ext)
    masses=[0]*size
    for pick in product(*codes):
        g=0
        for val,tag in pick:
            g^=tag
        masses[g]+=math.prod(a for a,_ in pick)
    lhs=sum(x*x for x in masses)
    rhs=sum(math.prod(sum(a*(-1)**bin(tag&psi).count("1") for a,tag in row)**2
                      for row in codes) for psi in range(size))
    assert size*lhs==rhs
    return dict(slots=slots,Q=Q,external=ext,atoms=masses,energy=lhs)

rows=[
    simulation([[7,11,13,17],[19,23,29,31]],5,[101,103]),
    simulation([[13,17,19],[23,29,31],[37,41,43]],11,[109,127,131]),
    simulation([[29,31,37],[43,47,53],[59,61,67]],23,[137,139,149,151])]
test=[7,11,13,17,19,23,29,31]
identity=[legendre(p,5)*legendre(p,5) for p in test]
assert set(identity)=={1}
print(json.dumps(dict(forward=rows[:1],held_out=rows[1:],shared_conductor=identity),indent=2))
