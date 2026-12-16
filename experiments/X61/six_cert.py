"""用 PARI/GP 生成额外的 Pratt 证书，独立验证只用 Python 标准库。"""
from cycle import *
import os, subprocess
def main():
    r=json.loads((ROOT/'six.json').read_text())
    t,need=describe(r)
    if '--verify' in sys.argv:
        p=prove(json.loads((ROOT/'six_pratt.json').read_text()))
        t2,_=describe(r,p)
        assert json.loads((ROOT/'six_test.json').read_text())==t2
        print('verified',r['k'],r['seed'],t['row_count'],t['low_divisors'],t['prime_gap'],len(p))
        return
    print(t,len(need),flush=True)
    program='''C=Map();
tree(n)={my(F,L=List()); if(n<=2||mapisdefined(C,n),return()); mapput(C,n,1); F=factor(n-1); for(i=1,matsize(F)[1],for(j=1,F[i,2],listput(L,F[i,1]))); print(n," ",Vec(L));for(i=1,matsize(F)[1],tree(F[i,1]))};
'''
    program+=''.join('tree('+str(n)+')\n' for n in sorted(need))
    F=subprocess.run([os.environ.get('GP','gp'),'-qf'],input=program,text=True,check=True,capture_output=True)
    if F.stderr:print(F.stderr[:800],flush=True)
    c={}
    for row in F.stdout.splitlines():
        n,f=row.split(' ',1)
        n=int(n)
        f=json.loads(f)
        for g in range(2,5000):
            if pow(g,n-1,n)==1 and all(pow(g,(n-1)//p,n)!=1 for p in set(f)):
                c[n]=[g,f]
                break
        else:raise ValueError(n)
    describe(r,prove(c))
    (ROOT/'six_test.json').write_text(json.dumps(t,indent=2)+'\n')
    (ROOT/'six_pratt.json').write_text(json.dumps(dict(sorted(c.items())),separators=(',',':'))+'\n')
    print('certified',len(c))
if __name__=='__main__':main()
