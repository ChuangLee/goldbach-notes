# [B] M63 补查 · 946 位偶数的最小分拆与整段筛界

[证过] 对 [single.json](single.json) 和 [boundary.json](boundary.json) 的同一枚全空字偶数，最小素数加数为 **71293**。十进制 [pair.json](pair.json) 给出 N、p 和 q。$N=p+q$，$q=N-71293$ 是素数。这枚 N 已排除出反例候选。此前 [边界实验](BOUNDARY.md) 只做到第一个费马检查通过的位置。本页给出后续结果。

## 单枚见证

[证过] [partition.py](partition.py) 只依赖 Python 标准库。输入十进制分拆要与两份十六进制原始记录分别一致。试除至平方根确认 71293。大端由 [115 层椭圆曲线证书](complement.json) 和 [6 层小端阶证书](leaf.json) 确认。

[证过] 生成用 PARI/GP 2.19.1 的 [primecert](https://pari.math.u-bordeaux.fr/dochtml/html-stable/Arithmetic_functions.html#primecert)，并运行 primecertisvalid。独立检查器从 4374486019366112257 向大数递推。最小一端按 [Pratt 证书](https://isa-afp.org/entries/Pratt_Certificate.html) 检查每个 $u-1$ 的完整分解与元素阶，万以下因子直接试除。

[证过] 沿 [Atkin–Morain 定理 5.2、推论 5.1](https://electronicsandbooks.com/edt/manual/Magazine/M/Mathematics%20of%20Computation/1960-2002/pdf/1993_v061_n203/2152935.pdf#page=9)，每层读入 $[n,t,s,A,(x,y)]$，要求 $n+1-t=s\ell$，$\ell$ 已证为素数且 $\ell>(n^{1/4}+1)^2$。由点 P 确定曲线常数项，检查所有素因子处的好约化条件，要求 $\gcd(n,6)=\gcd(n,4A^3+27B^2)=1$。以 [Jacobian 坐标](https://www.hyperelliptic.org/EFD/g1p/auto-shortw-jacobian.html) 算出 $R=sP$，检查 $(\ell-1)R=-R$。两次乘法均要求末尾 Z 可逆。每次倍点和混合加法的新 Z 都含旧 Z，故对每个素因子约化时，中间用到的分母全可逆。若 n 合数，取 $r\mid n$ 为不超过平方根的素因子。约化后的 R 阶为 $\ell$，超过 Hasse 上界 $(\sqrt r+1)^2$，矛盾。

[证过] 确认存在一对后，再单独核对最小性。重筛 71293 以下的 7057 个素数。6823 个补数有真公因子，另 234 个不满足费马同余。核对逐项余数摘要。没有沿分拆区间继续扫到 $N/2$。

## 只用整周期计数

[证过] 小端 $3\le a<N/2$，另一端为 $N-a$。对每个 $p\le z$，删掉 $a\equiv0,N\bmod p$，不同禁类数为 $\nu_p=2-\mathbf1_{p\mid N}$。令 $W=\prod p$，$H=\prod(p-\nu_p)$，则 [CRT](https://arxiv.org/abs/1706.00317) 给出每整周期恰有 H 对两端都不被这些素数整除。区间长度 $kW+r$ 时，总数在
$$
[kH+\max(0,H+r-W),\ kH+\min(r,H)]
$$
内。样本取 $z=2162$，共 326 个素数，下界超过 $3.32\cdot10^{943}$。此计数只查双端互素。用素因子排除分拆时，还需单列端点等于筛素数本身的情况。

## 不生成庞大的素数表

[推过] 下面两个界对**任意 946 位十进制偶数**成立。只取 $I=[\lceil N/4\rceil,N/2)$，每对按小端唯一计数。计算见 [blocks.py](blocks.py) 和 [blocks.json](blocks.json)，有理数复核见 [audit_blocks.py](audit_blocks.py)。

|筛限 z|计入的对|保守下界|
|---|---|---:|
|$10^{119}$|两端都没有 $\le z$ 的素因子|$3\cdot10^{938}$|
|$10^{100}$|两端都是合数且都没有 $\le z$ 的素因子|$10^{931}$|

[推过] 采用 [Ford §3，式 (3.1) 的 Brun–Hooley 分段筛](https://ford126.web.illinois.edu/sieve2023.pdf)。前 100 以内精确展开。之后按 $(10^a,10^b]$ 分块，从 $a=2$ 开始，每行依次列出 $(b,k)$。区间端点与截断由搜索选出，核验只需下面两行。

|筛限指数|每段上端与偶数截断阶|
|---|---|
|119|(4,6) (9,6) (15,4) (27,4) (37,2) (53,2) (78,2) (119,2)|
|100|(4,6) (9,6) (16,4) (22,2) (30,2) (43,2) (64,2) (100,2)|

[推过] 设第 i 段有 $h_i$ 个素数命中至少一端。令 $U_i=\sum_{j=0}^{k_i}(-1)^j\binom{h_i}{j}$、$D_i=\binom{h_i}{k_i+1}$。逐行有 $0\le U_i-\mathbf1_{h_i=0}\le D_i$。因此总存活指示至少为
$$
\prod_i U_i-\sum_i D_i\prod_{j\ne i}U_j
$$
乘以 100 以内的精确存活指示。对步长与所有筛素数互素、长度为 L 的进展，展开后每组指定余数按 CRT 产生一个同余类。行数与 $L/\prod p$ 之差小于 1。以下先算这些主项，再扣下整数误差。

[推过] 每段取上界 S 和下界 v。由 [Rosser–Schoenfeld (3.17)–(3.18)](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=7)，
$$
\sum_{10^a<p\le10^b}\frac{\nu_p}{p}
\le 2\log(b/a)+\frac{a^{-2}+b^{-2}}{2.30^2}\le S,
\qquad
\prod_{10^a<p\le10^b}(1-\nu_p/p)
\ge \exp\left(-S\frac{10^a+1}{10^a-1}\right)\ge v .
$$
在 CRT 主项里，不同段的均值相乘。$U_i$ 的均值至少为 $v_i$，$D_i$ 的均值至多为 $S_i^{k_i+1}/(k_i+1)!$。设 $\delta_0=\frac12\prod_{2<p\le100}(1-2/p)$，主项下界为
$$
L\delta_0\prod_i v_i\left(1-\sum_i\frac{S_i^{k_i+1}}{(k_i+1)!\,v_i}\right).
$$
两组括号都为正。这里的乘法来自完整余数类的计数，无需假定实际素数相互独立。

[推过] 由同文 (3.6)，每段单个禁类总数不超过 $B_i=\lfloor 1.1\cdot10^{b_i}/b_i\rfloor$。记 $C_i=\sum_{j=0}^{k_i}\binom{B_i}j$，$E_i=\binom{B_i}{k_i+1}$。总误差至多
$$
2\cdot3^{24}\left(\prod_i C_i+\sum_i E_i\prod_{j\ne i}C_j\right).
$$
这是把每个展开项的误差都按 1 计。119 方案取 $L=10^{945}/4$，主项系数大于 $1.27\cdot10^{-6}$，误差小于 $10^{906}$。每端至多有七个带重数的素因子。

## 如何确保两端都为合数

[推过] 取 $z=10^{100}$，在 $(z,2z]$ 任选不同素数 p、q，分别强制 $p\mid a$ 和 $q\mid N-a$。两者都是真因子。由上文 Rosser–Schoenfeld (3.14)–(3.15)，$\theta(2z)-\theta(z)>.99z$，再用 $\log(2z)<232$ 知至少有 $K=z/250$ 个可选素数。

[推过] 每个有序选择给出步长 pq，满足全部筛素数上的可逆条件。在 I 内至少有 $L=\lfloor10^{945}/(16z^2)\rfloor$ 项。100 方案主项系数大于 $9.83\cdot10^{-7}$，整数误差小于 $10^{732}$，每个选择至少留下 $6.14\cdot10^{737}$ 对。每端至多有九个大于 z 的素因子，每对最多被 $9^2$ 个选择计入。乘以 $K(K-1)$ 再除以 81，得到表中第二行。两行采用不同筛限。

## 下一步与复核

[灵感] 对 119 方案，在每个留下的 a 上数两端位于 $(10^{119},\sqrt N]$ 的不同素因子，同一个素数在两端各中一次就计两次。记为 h。因两端都大于 $\sqrt N$，恰在 $h=0$ 时得到素数对，且 $h\le14$。设 $M_j=\sum_a\binom{h(a)}j$，则 $\sum_{j=0}^{14}(-1)^jM_j$ 正好数出中间段的素数对。下一步只估成组交集，先看奇阶下界或偶阶上界能否判号。高阶交集的精度仍是缺口。若寻找整枚反例，还要覆盖中间段以外的位置、等分点以及小素数端。这个 N 已在小端找到分拆。

[数值] 在仓库根目录执行以下命令。第一项只检查分拆，去掉 `--pair-only` 会再核对最小性。后两项分别重算与独立复核区间界。

```sh
python3 -B experiments/M63/partition.py --pair-only
python3 -B experiments/M63/blocks.py
python3 -B experiments/M63/audit_blocks.py
```

[数值] 可选用 GP 复核已存向量。在 `experiments/M63` 目录启动 `gp -fq -s 300000000`，输入 `c=read("complement.json");print(primecertisvalid(c))`。应返回 1。生成新证书时用 `primecert(q)`，q 取十进制文件里的大端。不同的链需按各自末项配齐阶证书。
