from math import tau,sin
def kick(x,k=.18):
    return (sin(tau*x)-k*sin(2*tau*x))/tau

def sim(word,lag=(.78,.69),gain=(.2,.2),tail=150,leak=0.,jit=0.,k=.18,slow=0.,output=False,init=None):
    # C hears four others at half strength, pairs both hear C and their partner
    x=[.5+jit,.5-jit,.5-jit,.5+jit,0.]
    if init is not None: x=list(init)
    t=0.
    speed=(1.+slow,1.-slow,1.-slow,1.+slow,1.)
    logs=[]
    cycle=0
    due=list(lag) if word else [float('inf')]*2
    while cycle<len(word)+tail:
        waits=[(1-u)/s for u,s in zip(x,speed)]
        dt=min(min(waits),min(due)-t)
        if dt < -1e-10: raise ValueError((dt,x,t,due))
        t+=dt
        x=[u+dt*s for u,s in zip(x,speed)]
        callers={i for i,q in enumerate(waits) if q<dt+1e-11}
        reply={i for i,q in enumerate(due) if q<=t+1e-11}
        for i in reply:due[i]=float('inf')
        for i in range(5):
            if i in callers: x[i]=0.
            else:
                if i==4:
                    for _ in callers: x[i]+=.1*kick(x[i],k)
                    continue
                strength=.2*((4 in callers)+((i ^ 1) in callers))
                if i//2 in reply:
                    strength+=gain[i//2]*sum(1 if s=='AB'[i%2] else leak for s in word[cycle])
                if strength:x[i]+=strength*kick(x[i],k)
        if output: logs.append([round(t,7),''.join('ABDEC'[i] for i in sorted(callers)),[word[cycle]+str(i) for i in sorted(reply)],*[round(u,7) for u in x]])
        if 4 in callers:
            cycle+=1
            assert min(due)==float('inf')
            if cycle<len(word):due=[t+s for s in lag]
    return (x,logs) if output else x

def label(x):
    return ''.join(('+' if a>b else '-') if abs(a-b)>.18 and min(a,b)>.15 and max(a,b)<.85 else '=' if abs(a-b)<.05 else '?' for a,b in (x[:2],x[2:4]))
