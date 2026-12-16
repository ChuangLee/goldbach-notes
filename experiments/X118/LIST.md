# X118 · 在预先选好的读数里解出一个频率

[B] **推过**。只要求隐藏的实函数频谱绝对和小。实际读到的位可以任意失真、重复询问时答得不一致，甚至依赖整张题单。相关性也仅在给出的题单上计算。这里的读取量是列表的总长度，和预言一次的计算成本分开。

## 一、经验相关的列表

取 \(G=(\mathbb Z/M)^r\)，\(r\) 为固定常数，\(n=\lceil\log_2(2M)\rceil\)。记 \(e(x)=\exp(2\pi i x)\)。给定两个有理精度 \(0<\gamma,\delta<1/2\)。下述生成和解码都用 \(\operatorname{poly}_r(n,1/\gamma,1/\delta)\) 的确定位时间。

生成一个带重复的样本表 \(\mathcal A=(a_i)\subset G\)，均匀按编号取样，记分布为 \(\mu\)。

1. 每个非零 \(h\in G\) 满足 \(|\mathbb E_\mu e(h\cdot a/M)|\le\delta\)。
2. 按表给任意一列复数 \(b_i\)，\(|b_i|\le1\)。可以输出一个多项式大小的频率表，覆盖所有
\[
       \left|\mathbb E_i b_i e(h\cdot a_i/M)\right|\ge\gamma.         \tag{1}
\]
解码只需各 \(b_i\) 到 \(O(\gamma)\) 的足够小绝对误差。

**意义。** 设隐藏函数 \(P(a)=\sum_{h\in T} c_h e(h\cdot a/M)\)，知道 \(\sum |c_h|\le W\)。只要 \(|\mathbb E_i b_iP(a_i)|\ge\lambda\)，按 \(\gamma\le\lambda/W\) 生成的表就会找到 \(T\) 中的一个频率。允许不知道 \(T,c_h,P\)。同时任意频谱绝对和至多 \(W_0\) 的检验函数，在此表上的均值与真均值之差至多 \(\delta W_0\)。上述两个用途可以在同一张表上叠加。

## 二、产生样本

**底表。** 一维先取 \(O(n/\delta)\) 个互异小素数 \(q\)，对每个列出 \(\lfloor Mj/q\rfloor\)，\(0\le j<q\)，然后把每项平移 \(0,\ldots,B-1\)，其中 \(B\asymp\delta^{-2}\)。用 \([Q,2Q]\) 中全部素数使每组权重比至多 2，取 \(Q=C(n/\delta)\log(2n/\delta)\)。把频率写成 \(-M/2\le h\le M/2\)。若 \(|h|/M\ge\delta/20\)，连续平移的几何和均值至多 \(10/(B\delta)\)。其余非零频率把取整去掉只损 \(2\pi\delta/20\)。除 \(q\mid h\) 外各组和都为零，例外至多 \(n\) 组。取足够大的绝对常数即得偏差 \(\delta\)。再取 \(r\) 份直积为 \(\mathcal B\)。底表不依赖下一步用了多少个素数。

**按素数读出。** 取 \(m\) 个不同小素数 \(p\)，各在 \([Q',2Q']\)，\(Q'=C m\log(2m)\)。后面会选 \(m=\operatorname{poly}_r(n,1/\gamma,1/\delta)\)。小素数直接筛出。对每个 \(p\)，记 \(M=pH_p+s_p,\ 0\le s_p<p\)。把下面各项分别列一次
\[
       a=x+H_p j\bmod M,\qquad x\in\mathcal B,\quad
       j\in\{0,\ldots,p-1\}^r .                                 \tag{2}
\]
底表的偏差在平移和混合后仍然成立。任意两素数分到的总权重之比不超过 \(2^r\)。

## 三、一个好相关给很多剩余类

若 \(h\) 满足 (1)，至少 \(\eta m\) 个素数各有一项 \(x\) 使其内层 \(j\) 相关的绝对值至少 \(\gamma/2\)，这里可取 \(\eta=\gamma/2^{r+1}\)。把每个 \(h_l\) 取在 \([0,M)\)，令 \(\theta=h/M\)。关键等式为
\[
             H_p h/M=h/p-s_p\theta/p .
\]
只需**对全体素数共用一个** \(\theta\) 粗估。枚举 \([0,1]^r\) 中步长不超过 \(\gamma/(200rQ')\) 的网格。固定网格点 \(\theta'\)，对每个 \(p,x\) 将
\[
            b_{p,x,j}\,e(-s_p j\cdot\theta'/p)
\]
作 \(p^r\) 点的归一离散傅里叶变换，用正号。取绝对值大于 \(\gamma/4\) 的位置。若网格点最近，相位改动带来的误差至多 \(\gamma/12\)，所以命中的素数必留下 \(h\bmod p\)。数值做到 \(\gamma/100\) 误差，保留阈值附近的候选即可。

Parseval 给每个 \(x\) 至多 \(O(1/\gamma^2)\) 个位置，令 \(T=\lceil 100|\mathcal B|/\gamma^2\rceil\)。合并同一素数所有 \(x\) 后，每一坐标至多 \(T\) 个可能余数。此处 \(T\) 与 \(m\) 无关。重复网格点会增加总工作量，解码每张余数表时不对网格并集付费。

## 四、从错误占多数的列表里恢复整数

现有 \(m\) 个小素数，各给至多 \(T\) 个允许的余数。找出所有 \(0\le h<M\) 在至少 \(\eta m\) 行上符合要求的整数。用[Goldreich–Ron–Sudan 的 CRT 列表译码](https://people.csail.mit.edu/madhu/papers/1999/grons-journ.pdf)与[Guruswami–Sahai–Sudan 的加权版本](https://people.csail.mit.edu/madhu/papers/2000/gss-conf.pdf#page=6)中的整多项式插值。这里只需下面宽松的计数。

选 \(d=\lceil\sqrt{mT}\rceil\)，对每个 \(p\) 的每个表项 \(u\) 施加 \(R(u)\equiv0\bmod p\)，\(\deg R\le d\)。整系数格指数至多 \((2Q')^{mT}\)，逐模消元即可造基。用 LLL 得非零整多项式，满足
\[
 \log\max(1,|R(h)|)\le
   d\log M+O(d+\log(d+1))+\frac{mT\log(2Q')}{d+1}.
\]
欲找的 \(h\) 使 \(R(h)\) 被至少 \(\eta m\) 个不同素数整除。取 \(m\) 使上述上界小于 \(\eta m\log 2\)，例如对足够大的绝对常数 \(C_1\) 取
\(m=\lceil C_1(2+n+T+1/\eta)^8\rceil\) 即可。于是 \(R(h)=0\) 在整数中成立。用[有理多项式分解](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1982f/art.pdf)读取全部整数根。固定 \(r\) 个坐标的短表可直接取直积，最后按 (1) 复核或用目标问题检验。

## 五、分界

[Akavia，COLT 2010](https://people.csail.mit.edu/akavia/akaviaCOLT10.pdf) 的确定性局部算法按被查询函数的频谱绝对和计价。[随机重频检索](https://arxiv.org/pdf/1607.01842#page=11)面向均匀全域相关。这里先约定可读的题单，解出的是题单上的大相关。给定任意一张不同的题单，这些保证不自动转移。例如全部地址相同，所有频率都会同时达到 1。
