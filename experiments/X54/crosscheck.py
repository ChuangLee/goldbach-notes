"""python3 -B crosscheck.py path_to_directory_of_residue_py"""
import json,sys
from recover import trial
from pathlib import Path
if len(sys.argv)>1:
    sys.path.insert(0,sys.argv[1])
else:
    sys.path.insert(0,str(Path(__file__).parent))
import residue

def run():
    out=[]
    for X,k,omit in [(512,4,False),(2048,4,False),(2048,4,True),(8192,12,False)]:
        A=residue.primes(X)
        P=[p for p in range(5*X//8+1,7*X//8+1) if A[p]]
        center=3*X//2
        if omit:
            P=[p for p in P if not A[center-p]]
        state,meta=residue.prepare(X,P,k)
        m=state[-1]
        h=1<<(m.bit_length()-2)
        for length,bits in [(2,2),(h,m)]:
            rec=trial(X,P,'original-omit' if omit else 'original',length,bits,state[0])
            out.append(dict(meta=meta,result=rec))
    return out

if __name__=="__main__":
    print(json.dumps(run(),indent=2))
