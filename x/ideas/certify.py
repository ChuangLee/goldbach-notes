"""六格张量满秩证书。仅用整数和模 1009 的精确运算。"""
from itertools import product
from math import prod

BASES = ((1,2,3),(1,5,7),(1,11,13),(1,17,19),(1,23,29),(1,31,37))
MOD = 1009


def matrix(n, r):
    """字典序。每行仅有 2**n 项可能非零，交叉乘矩阵的行和列从 0 编号。"""
    dim = 3**n
    result = [[0]*dim for _ in range(dim)]
    for i, a in enumerate(product(range(3), repeat=n)):
        for signs in product((-1, 1), repeat=n):
            j, base = 0, 1
            for x, sign, triple in zip(a, signs, BASES):
                y = (x-sign) % 3
                j = 3*j + y
                base = base*triple[3-x-y] % MOD
            value = sum(pow(base,k,MOD) for k in range(1,r+1))
            result[i][j] = (prod(signs)*value) % MOD
    return result


def determinant(m):
    """模素数高斯消元，记录换行符号，不使用浮点运算。"""
    dim = len(m)
    det = 1
    for i in range(dim):
        k = next((j for j in range(i,dim) if m[j][i]), None)
        if k is None:
            return 0
        if i != k:
            det = -det
            m[i], m[k] = m[k], m[i]
        det = det*m[i][i] % MOD
        inverse = pow(m[i][i], -1, MOD)
        tail = m[i][i+1:]
        for j in range(i+1, dim):
            if m[j][i]:
                t = m[j][i]*inverse % MOD
                m[j][i:] = [0] + [(a-t*b)%MOD for a,b in zip(m[j][i+1:],tail)]
    return det % MOD


if __name__ == '__main__':
    for n,r,expected in ((4,6,14),(6,13,698)):
        value = determinant(matrix(n,r))
        if value != expected:
            raise ValueError((n, r, value, expected))
        print(f"{n} 份，{r} 项，{3**n} 阶行列式模 {MOD} 为 {value}，满秩。")
