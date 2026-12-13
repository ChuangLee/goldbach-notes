#!/usr/bin/env python3
"""FormalDerivative 复核。Python 3.9+，仅标准库，仅读取本地仓库。
python3 check_formal_derivative.py
python3 check_formal_derivative.py /path/to/FormalDerivative
实验用形式多项式，保留所有单项式，不把 X^p 当成 X。
"""
from collections import Counter
from functools import lru_cache
from math import comb, gcd, prod
from pathlib import Path
import re
import subprocess
import sys

SNAPSHOT = "913014e739f570eca2645a325dab061650cf7c33"


def rank(rows, p):
    """素域上的精确行消元。"""
    pivots = {}
    for row in rows:
        v = [x % p for x in row]
        for j in range(len(v)):
            if not v[j]:
                continue
            if j not in pivots:
                factor = pow(v[j], -1, p)
                pivots[j] = [x * factor % p for x in v]
                break
            v = [(x - v[j]*y) % p for x, y in zip(v, pivots[j])]
    return len(pivots)


def multiply(f, g, p, m):
    """F_p[u,v] 截断到 i+p*j < m。"""
    h = {}
    for (i,j), a in f.items():
        for (s,t), b in g.items():
            key = (i+s, j+t)
            if key[0]+p*key[1] < m:
                h[key] = (h.get(key, 0)+a*b) % p
    return {k:x for k,x in h.items() if x}


def indices(p, bound, witt):
    return [(i,j) for j in range(1+bound//p if witt else 1)
            for i in range(1+bound-p*j)]


def jet_matrix(p, m, degree, point, witt):
    """平移后的各截断系数为行，次数预算内的单项式为列。"""
    x,y = point
    first = {(0,0):x, (1,0):1}
    second = {(0,0):y, (0,1):1}
    if witt:
        # 长度二的 Witt 加法。系数先在整数中除以 p。
        for a in range(1,p):
            second[a,0] = -(comb(p,a)//p)*x**(p-a)
    one = {(0,0):1}
    xp, yp = [one], [one]
    for _ in range(degree):
        xp.append(multiply(xp[-1],first,p,m))
    for _ in range(degree//p if witt else 0):
        yp.append(multiply(yp[-1],second,p,m))
    cols = [multiply(xp[i],yp[j],p,m) for i,j in indices(p,degree,witt)]
    return [[f.get(k,0) for f in cols] for k in indices(p,m-1,witt)]


def threshold(p, m, witt=False, second=(1,0)):
    """最小 D 使同一多项式在第一点的 jet 为 1，第二点为 0。"""
    hi = (2*m-1) if not witt or second[0] else p*(2*((m+p-1)//p)-1)
    for d in range(hi+1):
        a = jet_matrix(p, m, d, (0,0), witt)
        b = jet_matrix(p, m, d, second, witt)
        constraints = a[1:]+b
        if rank(constraints+[a[0]],p) > rank(constraints,p):
            return d
    raise ArithmeticError("在理论上界内未找到分离多项式")


def factors(n):
    result = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            result[p] = result.get(p,0)+1
            n //= p
        p += 1
    if n > 1:
        result[n] = 1
    return result


def g(n):
    return gcd(*((n//p)*e for p,e in factors(n).items()))


def bezout(values):
    """非负最大公因数及整数线性组合系数。"""
    d, coeff = 0, []
    for x in values:
        a,b,r,s,t,u = d,abs(x),1,0,0,1
        while b:
            q = a//b
            a,b,r,s,t,u = b,a-q*b,t,u,r-q*t,s-q*u
        d,coeff = a,[r*v for v in coeff]+[s if x>=0 else -s]
    return d,coeff


def witness(a,b):
    """构造最小正 W 的权重。与最小化输入成本是不同的优化问题。"""
    assert a > 0 and b > 0 and gcd(a,b)==1 and a+b>2
    c = a+b
    blocks = []
    for n in (a,b,c):
        ps = factors(n)
        d,v = bezout([(n//p)*e for p,e in ps.items()])
        assert d == g(n)
        blocks.append(dict(zip(ps,v)))
    x,y,z = g(a),g(b),g(c)
    d = gcd(x,y,z)
    f = (x//d,y//d,-z//d)
    h = (-b*x,a*y,0)
    pairs = [(0,1),(0,2),(1,2)]
    least,coeff = bezout([f[i]*h[j]-f[j]*h[i] for i,j in pairs])
    v = [0]*3
    for (i,j),t in zip(pairs,coeff):
        v[i] -= f[j]*t
        v[j] += f[i]*t
    w = {p:value*mult for block,mult in zip(blocks,v) for p,value in block.items()}
    def derivative(n):
        return sum(n//p*e*w[p] for p,e in factors(n).items())
    assert derivative(a)+derivative(b) == derivative(c)
    assert a*derivative(b)-b*derivative(a) == least > 0
    assert least == gcd(c*x*y,b*x*z,a*y*z)//d
    assert least % (a*b*c//prod(factors(a*b*c))) == 0
    return least,w


def experiments():
    # 行列式、同余及代价均以整数运算复核。
    print("普通两点插值，点为 0 和 1，列为 m = 1, 2, 3, 4, 5, 6")
    for p in (2,3,5,7):
        values = [threshold(p,m) for m in range(1,7)]
        print("p =",p,"最小次数",values)
        for m,d in enumerate(values,1):
            expected = m+max(j for j in range(m) if comb(m+j-1,j)%p)
            assert d == expected
        for m in (1,2,3):
            assert threshold(p,p*m) == p*values[m-1]
    p = 3
    vals = [threshold(p,m,True,(0,1)) for m in range(1,7)]
    print("长度二 Witt，p = 3，点为 (0,0) 和 (0,1)，最小加权次数",vals)
    assert vals == [3,3,3,9,9,9]
    # 在第一位非零时，测试真正的进位项。X_1 在 (1,0) 平移后的 u 系数为 -1。
    matrix = jet_matrix(3,2,3,(1,0),True)
    assert matrix[1][indices(3,3,True).index((0,1))] == 2
    print("长度二 Witt，在 (1,0) 展开第二坐标时 u 系数为 2 (mod 3)")
    assert g(513) == 27 and 9*g(513)//gcd(g(513),9*2**8) == 27
    print("1 + 512 = 513 的最小输入成本为 27")
    for p in (31,127):
        c = p+1
        R = prod(factors(p*c))
        assert factors(p) == {p:1} and c <= R*R and g(c)>R
        print(f"1 + {p} = {c}，R = {R}，最小输入成本 = {g(c)}，最小 |W| = {g(c)}")
    count = 0
    for c in range(3,201):
        for a in range(1,c//2+1):
            if gcd(a,c)==1:
                witness(a,c-a)
                count += 1
    print(f"已构造并代回验证 {count} 组最小正 W 的权重，范围 1 ≤ a ≤ b，3 ≤ c ≤ 200。")
    print("有限检查通过，未调用 Lean，未验证手稿主定理。")


def strip_comments(s):
    # 仅对本快照的 import 统计使用，并非 Lean 语法解析器。
    while True:
        t = re.sub(r'/-((?!/-|-/).)*?-/','',s,flags=re.S)
        if t == s:
            break
        s = t
    return re.sub(r'--.*','',s)


def audit(repo):
    def git(*args):
        return subprocess.check_output(['git','-C',str(repo),*args],text=True)
    head = git('rev-parse','HEAD').strip()
    print("\n仓库提交",head)
    if head != SNAPSHOT or git('status','--porcelain').strip():
        print("提示：当前提交或工作树与报告快照可能不同。")
    path = 'projects/formal-derivative.lean/'
    files = [f for f in git('ls-files',path).splitlines() if f.endswith('.lean')]
    deps = {}
    files_with_flags = []
    for f in files:
        key = '.'.join(Path(f[len(path):]).with_suffix('').parts[1:])
        assert key not in deps
        s = strip_comments((repo/f).read_text(encoding='utf-8'))
        deps[key] = set(re.findall(r'(?m)^\s*(?:public )?import\s+(FormalDerivative[\w.]*)',s))
        if re.search(r'\b(?:sorry|sorryAx|admit|axiom|native_decide)\b',s):
            files_with_flags.append(f)
    def package(k):
        return k.split('.')[0]
    @lru_cache(None)
    def closure(k):
        return deps[k].union(*(closure(i) for i in deps[k]))
    def core_reachable(keys):
        return any(package(i)=='FormalDerivative' for i in keys)
    modules = {k for k in deps if '.' in k and 'Checks' not in k.split('.')}
    print("Lean 文件数",len(files),"文本扫描命中",files_with_flags)
    print("核心包主体中以 FunctionField 开头的模块数",
          sum(k.startswith("FormalDerivative.Algebra.FunctionField") for k in modules))
    print("包名 / 文件数 / 去入口与 Checks / 直接导入核心 / 直接或间接导入核心")
    for pkg in sorted(set(map(package,deps))):
        own = {k for k in modules if package(k)==pkg}
        counts = ('—','—') if pkg=='FormalDerivative' else (
            sum(core_reachable(deps[k]) for k in own),sum(core_reachable(closure(k)) for k in own))
        print(pkg,sum(package(k)==pkg for k in deps),len(own),*counts)
    for pkg in ('FormalDerivativeFermat','FormalDerivativeSzpiro'):
        entry = pkg+'.Checks.FunctionField'
        print(entry,'经 import 可达的同包主体模块数',
              sum(package(k)==pkg for k in closure(entry)&modules))
    pkg = 'FormalDerivativeSchanuel'
    missing = {k for k in modules if package(k)==pkg}-closure(pkg)-closure(pkg+'.Checks')
    print('Schanuel 根入口和 Checks 均未触达的主体模块',sorted(missing))
    for n in (50,100,200):
        commits = git('log','-n',str(n),'--pretty=format:@@%h','--name-only').split('@@')[1:]
        counts,core = Counter(),[]
        for commit in commits:
            packages = {line.split('/')[2] for line in commit.splitlines()
                        if line.startswith(path) and line.endswith('.lean')}
            counts.update(packages)
            if 'formal-derivative' in packages:
                core.append(commit.splitlines()[0])
        print('最近',n,'次提交，各包触及次数',dict(counts),'核心提交',core)


if __name__ == '__main__':
    experiments()
    if len(sys.argv)>1:
        audit(Path(sys.argv[1]).resolve())
