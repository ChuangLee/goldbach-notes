# X121 · 每个时刻都能换名，同一段历史还能换名吗

**[灵感]** 材料老化的 [Kovacs 实验](https://arxiv.org/pdf/0911.4015#page=9) 把读数调到目标平衡值，再看它怎样离开又回来。把这一步搬到工具发明。对两套处理器，设法让每一档扰动下的联合输出都同分布。只改一个条件，让各档沿同一份原件逐步发生。造题时按当前状态换名，每层保持均匀，跨层故意破坏包含关系。对应到筛法，牌一旦打开便不能收回。

**[推过]** 一副牌 \(Q=(3,5,7,11,13,17,19)\)，令 \(x_q=1\) 表示牌 q 未开。候选 p 的命中集是 \(\{q\in Q:q\mid N-p\}\)，对应单项式是集内各 x 的乘积。每路相加得到存活数。简写 \(a=x_{13},b=x_{17},z=x_{19}\)，令

\[
B=x_3x_7+x_5x_{11},\quad C=x_5x_7+x_3x_{11},\quad
D=B-C=(x_3-x_5)(x_7-x_{11}).
\]

两题各有左右两路，\((B,C)\) 为有序对，公共项同加两路。

\[
X=a(B,C)+bz(B+C),\qquad
Y=az(B,C)+b(B,C)+bz(C,B).
\]

四路各六个候选，三重命中两个、四重命中四个。逐牌命中数都为 \((3,3,3,3,2,4,4)\)。z 为 1 时两题逐点相同，z 为 0 时交换 a,b 即相同。这个变换在每个固定开牌数上都是双射。所以任意一次均匀前缀读出的**两路存活数的联合分布**相同，任意同率独立开牌也一样。若先开 13 再开 19，变换把 \(\{13\}\subset\{13,19\}\) 送到 \(\{13\},\{17,19\}\)，历史断了。

**[数值]** 左减右依次是 \(aD\) 和 \([za+(1-z)b]D\)。沿一次洗牌，D 非零要求两对牌各恰开一张，只能持续一段。X 一旦有差再消失就不会复活。Y 若复活，须先让 D 非零，再开 13 使差消失，再开 19 切换到尚未开的 17。其间另外两张差因子牌也得保留。于是前两张从两对各取一张，第三张 13，第四张 19。恰有 \(2^2\cdot2!\cdot3!=48\) 种。**第 2、3、4 步的「有差、无差、有差」就是全部复活事件**，概率 X 为 0，Y 为 1/105。若只求分布有别，连看第 3、4 步均有差的次数已经是 288 对 144。

**[推过]** 各档独立重洗、隐藏牌名时，重复读取和重编保留相同分布。共享一次洗牌后，原有计数器也能从三个前缀得到复活位。若给牌名并能选子集，直接开 13 和 19，X 给 (0,0)，Y 给 (2,2)。给原表还能直接求命中集。增益来自保留同一条历史。联合读数可按各存活数阈值套用[联合结构签名](https://orbi.uliege.be/bitstream/2268/253243/1/JointSignatureApplicationMultistate.pdf#page=5)，有名子集读数属于[超图加性查询](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.STACS.2010.2496)。留下的操作是用依赖状态的换名给旧方法出题。

**[数值]** 以下 p 都是素数，同一偶数 N = 4849846 上只筛所列七张牌。

**[推过]** 一般有限奇素数牌组也能指定命中集。先令 N 在每张牌下余 1，希望命中的 p 余 1，其余牌下余 2，用中国剩余定理和 Dirichlet 定理选互异素数 p，再取满足余数且大于两倍最大 p 的偶数 N。加入其他筛牌后需另查。

```python
from collections import Counter
from itertools import combinations, permutations
from math import isqrt

N, Q = 4849846, (3, 5, 7, 11, 13, 17, 19)
X = ((547, 2861, 13567, 35531, 113051, 21319),
     (911, 859, 13567, 35531, 113051, 21319))
Y = ((20749, 135851, 1429, 1871, 113051, 21319),
     (17291, 48907, 2381, 1123, 13567, 35531))
for arm in X + Y:
    assert all(2 < p < N//2 and all(p%i for i in range(2, isqrt(p)+1)) for p in arm)
    hits = [{q for q in Q if (N-p)%q == 0} for p in arm]
    assert sorted(map(len, hits)) == [3,3,4,4,4,4]
    assert [sum(q in h for h in hits) for q in Q] == [3,3,3,3,2,4,4]

def read(pair, opened):
    return tuple(sum(all((N-p)%q for q in opened) for p in arm) for arm in pair)

for k in range(8):
    assert Counter(read(X,s) for s in combinations(Q,k)) == Counter(
        read(Y,s) for s in combinations(Q,k))
for pair in X, Y:
    h = Counter()
    for order in permutations(Q):
        word = ''.join('1' if len(set(read(pair,order[:k]))) == 2 else '0'
                       for k in range(8))
        h[word] += 1
        assert ('1' in word.strip('0') and '0' in word.strip('0')) == (word[2:5]=='101')
    print(h['00101000'], sum(c for w,c in h.items() if w[3:5]=='11'))
# 0 288
# 48 144
```
