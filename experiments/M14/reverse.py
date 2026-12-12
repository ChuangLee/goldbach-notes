"""Start from one missing sum. Match the recovered state to a forward orbit."""
from orbit import Band,np,json,here,play


def meet(row,b):
    # The reverse input carries no band width. At its first move the third
    # slot is written by the two supports. Compare with forward only later.
    n=b.N
    reverse=[]
    def save(m):
        reverse.append(tuple(np.packbits(a,bitorder='little').tobytes() for a in m))
    singleton=np.arange(n//2+1)==n//4
    play(b,dict(row,k=1),steps=7,word='210',seed=singleton,observe=save)
    found=np.unpackbits(np.frombuffer(reverse[1][2],np.uint8),bitorder='little')[:len(singleton)]
    offsets=n//4-np.flatnonzero(found)
    k=row['k']
    extra=[int(d) for d in offsets if not 0<d<k]
    forward=[]
    def remember(m):
        forward.append(tuple(np.packbits(a,bitorder='little').tobytes() for a in m))
    play(b,row,steps=7,inject=0,observe=remember)
    equal=[t for t,(x,y,z) in enumerate(forward[:-1]) if (y,x,z)==reverse[t+1]]
    return dict(N0=n,k=k,D=row['D'],cap=row['cap'],extra=extra,
                missing=sorted(set(range(1,k))-set(offsets)),matches=equal,
                sample=reverse[1][2].hex(),next=[v.hex() for v in reverse[-1]])


if __name__=='__main__':
    for row in map(json.loads,(here/'worlds.jsonl').read_text().splitlines()):
        print(json.dumps(meet(row,Band(row['N0'])),separators=(',',':')))
