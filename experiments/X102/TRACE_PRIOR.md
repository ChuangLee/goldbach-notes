# X102 · TRACE 的外部输入和比值方法

[B] [灵感] 后续判断。[推过] 平方自由处的系数接口和整群四阶反例。问题和符号见 [TRACE](TRACE.md) 的 (T)。

## 1　值得留的方向

优先问**不同模数、带乘法扭转的 Dirichlet 多项式交叉矩**。固定 N，两个因数分解样本共用一个模 N 特征，另带只出现在一侧的小模特征。权的来源是有限阶的 L 函数比值导数。这样能用既有比值猜想的语言提出独立于哥德巴赫的试题，也能准确指出与文献的距离。以下查到的来源中，没有一条给出 (T) 所需的总量上界。

* [Conrey–Keating §§1–2](https://arxiv.org/pdf/1611.09198#page=3) 把比值的 Dirichlet 系数和移位卷积主项联系起来。定理 1 在 GRH 下对照一次交换的表达式。定理 2 从两种一致性猜想中的任一种得到同一类截断多项式矩。不能从矩相同倒推各条移位卷积，更缺这里的混合模数。
* [Gou–Wang–Xu 假设 1.1、定理 1.1、§3](https://arxiv.org/pdf/2611.18825#page=2) 用 GRH 与原始特征族的二比二假设 RCD 推出逐偶数的加权哥德巴赫渐近式，有幂次误差。对哥猜这是可独立使用的条件路线。要迁到 (T)，这里有额外的扭转、两族不同的特征、截断和高阶导数。该文假设与 (T) 间缺少推出关系。另见 [X86](../X86/RECIPROCITY.md)。
* [Walsh 定理 1.1、§1.2](https://arxiv.org/pdf/2610.40439#page=2) 给固定非零平移的普通除数函数卷积主项。其多重放缩使用小素因子。TRACE 即使只留下所有素因子都大于固定次幂的形状，仍有重要贡献，这些行上缺少放缩需要的小素因子。且 $y'-y=-(p'-p)b$ 随 b 变。
* [Yong Li 定理 1](https://hexagonmath.org/pdf/2612.02050v1#page=2) 将指定二、三素因子乘积与素数配对的偏差投到余因子的平方和下界，方向很接近。还需要独立上界。[Evans 定理 1.1 和 1.3](https://arxiv.org/pdf/2102.12297#page=2) 处理几乎所有加性平移的半素数关联，平移族和因子范围都不同。[Goldston–Yıldırım](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/2A642B29431D84EB19FB1FD635998E51/S0008414X00019465a.pdf/primes-in-short-segments-of-arithmetic-progressions.pdf#page=1) 的短等差段方差能启发斜率一侧，另一侧还需同一 b 处的合数权。
* [Travor Zihao Liu](https://hexagonmath.org/pdf/2612.01049v1#page=1) 和 [Jiamin Li、Jianya Liu](https://hexagonmath.org/pdf/2612.01076v1#page=1) 的条件性哥猜结果各有独立的谱假设。这里只按摘要登记，未见导出特定复合权 (T) 的桥梁。以上新稿依所链接版本列为研究线索。

## 2　一个能直接对接比值猜想的算术对象

令 $\mathbf d=(d_1,\ldots,d_k)$，各 $d_i\ge1,\ k\ge4$。置 $D=\sum_i d_i$。将 D 个不同标签分成 k 块得到分划 $\pi$，各块大小为 $d_i$。写 $z_C=\sum_{i\in C}z_i$，令 $I_\pi(y;\mathbf z)$ 为
$$
     \frac{\zeta(s)^{|\pi|}}{\prod_{C\in\pi}\zeta(s+z_C/L)}
$$
在 $y^{-s}$ 处的 Dirichlet 系数。平方自由 y 的系数恰为
$$
     \prod_{q\mid y}\sum_{C\in\pi}(1-q^{-z_C/L}).
$$
令 $H_\sigma(y)$ 取遍从分划 $\sigma$ 的块到 y 的素因子的所有双射，对每个双射累加权 $\prod_{B\in\sigma}(\log q_B/L)^{|B|}$。则
$$
  \left.\partial_{z_1}\cdots\partial_{z_D} I_\pi(y;\mathbf z)\right|_{\mathbf z=0}
       =\sum_{\sigma\preceq\pi}(-1)^{D-|\sigma|}H_\sigma(y),
$$
其中 $\sigma\preceq\pi$ 表示细化。每个素因子至少吃一个标签，只能吃同一块中的标签，且非空的 $a$ 阶导数符号为 $(-1)^{a-1}$，这就得到上式。对细化偏序作 Möbius 反演，得到 TRACE 每个单端字的形状函数
$$
 G_{\mathbf d}(y)=(L/\log y)^D H_\pi(y)/k!.
$$
字概率另乘 $2^{-D/2}$。每次求导所得项均要求至少 k 枚素因子，平方自由限制全程保留。第一次可试 $k=4,\mathbf d=(1,1,1,1)$，此时无严格细化项。单字给出独立检验问题，通向全核还需要统一处理其余字和尾部。

再令 $h=p'-p,\ m=[d,e]$ 来自筛平方。对 $y,y'\in NI$，存在同一整数 b 且 $m\mid b$，等价于
$$
      p'y\equiv py'\pmod N,\qquad y\equiv N\pmod{pm}.
$$
确实，第一式使 $a=(p'y-py')/N$ 为整数，第二式与 $(p,N)=1$ 给 $a\equiv h\bmod p$，而 $|a-h|\le p/3+2|h|/3<p$。故 $a=h$。单位群中，对任意两侧分离权 A、B，按这两式选行后的和为
$$
 \frac1{\varphi(N)\varphi(pm)}
 \sum_{\chi\bmod N,\ \xi\bmod pm}
 \chi(p')\overline{\chi(p)}\,\overline{\xi(N)}
 \left(\sum_{y\in NI} A(y)(\chi\xi)(y)\right)
 \left(\sum_{y'\in NI} B(y')\overline{\chi(y')}\right).
$$
原条件 $(b,N)=1$ 恰给两侧与 N 互素。筛中余下的小素数禁格可留在 A，或另作容斥。将上述系数乘特征会引入 L 函数比值。仍须保留区间、平方自由、粗糙性、筛权和非本原特征的局部修正。已有同模无扭转的比值公式只覆盖了部分结构。

## 3　整群四阶统一小量有确定反例

若 $P=N^\alpha$，固定 $0<\alpha<3/8$，取窄固定比例素数段 $P\le p\le(1+\epsilon)P,\ p\nmid N$。以 $[\,\cdot\,]_N$ 表示最小非负剩余，令
$$
 D(u)=\sum_p\log p\ F([up]_N),\qquad
 F(a)=1_{a\in NI}\big(\rho\log a\,G(a)-c_G w(a)\big),
$$
其中 $c_G>0$，G 只在至少四因子行有值，w 为 TRACE 的模型权。若对全部单位 u 要求 $\sum_u|D(u)|^4=o(NP^3/L)$，必假。

取 $u\in[N/(2P),(1+\epsilon)N/(2P)]$ 为与 N 互素的素数，$\epsilon$ 充分小。每个 $up$ 已在 NI 且小于 N，只有两枚素因子，又对所有小素数粗糙。于是 $G(up)=0,\ w(up)\ge1$，全段同号，$|D(u)|\gg P$。这样的单位 u 有 $\gg N/(PL)$ 个，单这批已给 $\gg NP^3/L$。真实行 $y=N-pb$ 永远满足 $p\nmid y$。转到整群时至少应排除 $p\mid[up]_N$ 的格，排除后的上界另属未知。这个例子使直接照搬完整乘法群的四阶均匀性失去依据。
