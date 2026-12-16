# [B] X112 · 一个缺口抬高全部中心合计的素数方阵数

[推过] 以下下界无条件，所提上界开放。低秩合数本来就多。缺口给出的额外信息是它们必须独自承接整个筛下界。把这份额外密度放到一个增长的完全二部图里，可以消去最后问题中的中心、短因子和粗数标记。

## 1　只交一个素数方阵计数

令 $X$ 走二倍尺度，$L=\log X,\ k=\lfloor L/(\log L)^2\rfloor$，$J$ 为全一方阵。计 $M(X)$ 个有序 $k\times k$ 方阵 P，元素是 $[X/4,2X]$ 中两两不同的素数，存在整数 $t\in[X,2X]$ 使 $tJ-P$ 逐项正、秩一。定义

$$
 \mathcal R(M)=\frac{L}{e^\gamma\log k}\left(\frac{M}{X^k}\right)^{1/k^2}.
$$

* 每个尺度都有 $\mathcal R(M)\ge1-o(1)$。
* 若这个尺度内某个偶数 N 在中央段没有双素表示，则 $\mathcal R(M)\ge1.20-o(1)$。所以全局 $\limsup\mathcal R(M)\le1.15$ 足以推出逐个充分大偶数的中央段表示。乘上任意固定幂 $X^C$ 不改变门槛。

更窄的 $M_*$ 只数允许 $t-p_{ij}=x_i y_j$ 且 $X^{1/10}\le x_i\le2\sqrt X$ 的方阵，x 和 y 均为正整数。两条下界同样成立。更可保留 t 偶，全部 x 同余且为素数，全部 y 同余且 $P^-(y)\ge\min_i x_i/1.001$，模数见下节。只要求窄版的上界就够。

每个正整秩一矩阵都能将一列除以公因子得到本原列向量 x，再写作 $xy^T$。任一二阶子阵给出
$$
 t=\frac{p_{11}p_{22}-p_{12}p_{21}}{p_{11}+p_{22}-p_{12}-p_{21}} .
$$
分母为 $-(x_1-x_2)(y_1-y_2)\ne0$。固定 t 后选 $x_1\mid t-p_{11}$ 即确定整组，重数至多 $2X$。固定 $U=\max_i x_i$ 时，整数候选至多 $U^k(2X/U)^k$，故去掉素性后的总数至多 $O(X^2)(2X)^k$。

## 2　从一格到增长方阵

令 $w=k/\log k,\ W=\prod_{\ell\le w}\ell,\ \rho=\varphi(W)/W$，乘积只遍历素数。于是 $\log W=o(k)$，$1/\rho\sim e^\gamma\log k$。取固定 t，两侧正整数各 a、b 个，连 $t-xy\in[X/4,2X]$ 为素的边，密度 d。若
$$
 \min(a,b)\ge X^{1/11},\qquad ab\ge X/(W^2 L^5),\qquad d\ge(c-o(1))/(\rho L)
$$
且 $c>0$ 固定，就有 $\mathcal R(M)\ge c-o(1)$。

确实，均匀无放回取 k 行，共同邻居数 r 的均值至少为 $b(d-k/a)_+^k$。对每列的度数 h 用 $(h)_k/(a)_k\ge((h-k)_+/a)^k$ 再作 Jensen 即得。逐个选列时，为使所有输出互异，先前每个乘积对每个新行至多禁止一列，合计至多 $k^3$。因此有序阵列至少
$$
 (a)_k [b(d-k/a)_+^k-k^3]_+^k.
$$
因 $d^k\ge X^{-o(1)}$，两次损失均可忽略。再除 $2X$ 去重。$\log X=o(k^2)$ 和 $k\log(WL)=o(k^2)$ 给结论。

**底数 1 的真对照。** 取 $t\in[X,5X/4]$，x、y 各跑 $[.70\sqrt X,.71\sqrt X]$ 内素数。逐对固定 x、y 再用素数定理，总边密度为 $(1+o(1))/L$。按 t 和两侧的模 W 余类切格，兼容格 $(t-xy,W)=1$ 占 $\rho+O(W/X)$，因为每对 x、y 可先数 t。兼容格中 t 自动为偶。每个 t 至多 $W^2$ 格，舍弃 $ab<X/(W^2L^5)$ 的格，总损失 $O(X^2/L^5)$，总边数为 $\asymp X^2/L^3$。余格两侧均远大于 $X^{1/11}$，某格达到 §2 条件。

## 3　缺口怎么提高底数

取 $X\le N\le2X$ 偶，$L_N=\log N$，
$$
 S_N=\frac N{\varphi(N)}\prod_{\ell\nmid N}(1-(\ell-1)^{-2}).
$$
用 [Bombieri–Vinogradov](https://ford126.web.illinois.edu/sieve2023.pdf#page=35) 和[线性筛式 (11)、(13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)，在 $p\in[N/3,2N/3]$ 对 $N-p$ 筛到 $N^{1/8}$，素数 p 的留下数至少
$$
 (4\log3-o(1))S_N N/(3L_N^2).
$$
级别先取 $N^{1/2-\epsilon}$，再令 $\epsilon\downarrow0$，系数为 $8e^{-\gamma} f(4)$。奇素数 $\ell\mid N$ 无需筛。若按所引讲义的逐素数假设，可在各该素数独立模拟删除概率 $1/(\ell-1)$，末尾除去模拟存活率。BV 余项至多多付 $\prod_{2<\ell\mid N}(1+1/(\ell-1))/(1-1/(\ell-1))\ll (N/\varphi(N))^2$，取足对数节省即够。2 的筛密度取零。

缺口下全是合数。令 $\lambda=1.001$，$U=N^{1/8}\lambda^h\le\sqrt{2N/3}$，h 从零起。取
$$
 x\in[U,\lambda U)\text{ 素},\qquad
 y\in[N/(3\lambda U),2N/(3U)],\quad P^-(y)\ge U .
$$
每个留下的 m 取最小素因子为 x 即被覆盖。全部产品落在 $[N/(3\lambda),2\lambda N/3]$，对应的 $N-xy$ 都在方阵允许区间。

**全部候选数 B。** 每个产品都是 $N^{1/8}$ 粗合数。若有两种不同分解，两个 x 必在同档，否则较大档的 y 含较小素数。对同档两个不同素数 $x,x'$，余因子为 1 的情形总计 $\ll_\lambda\sum_U U^2/L_N^2\ll_\lambda N/L_N^2$。余因子大于 1 时至少为 U，[粗数上界和 Buchstab 公式](https://arxiv.org/pdf/2306.03347#page=2) 给每对至多 $O(N/(xx'L_N))$ 种，合计也为 $O_\lambda(N/L_N^2)$。因此计重数仍有
$$
 B\le(2\lambda-\lambda^{-1})(8\omega(8)-1+o(1))N/(3L_N).
$$
这里扣掉全部素数，且 $\omega(8)<.568$。

**兼容格数。** 固定每个 y。对 x 的素数序列筛 $N-xy$ 至 w。因 $(y,W)=1$，每个 $\ell\nmid N$ 恰删一个单位类。按同一 BV 定理可取筛级 $U^{1/3}$，用[筛法基本引理](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)得兼容占比一致地为
$$
 (1+o(1))\prod_{\ell\le w,\ell\nmid N}(1-1/(\ell-1))
 \le (1+o(1))\rho S_N .
$$
尾积中遗漏的 $\ell\mid N$ 只增大右端，其余的损耗为 $1+O(1/w)$。全过程没有对模 W 的单类使用素数定理，也没有要求 y 在进程均匀。

取 $t=N$，分档后再按两侧余类切格。舍弃 $ab<X/(W^2L^5)$ 的格，损失 $O_\lambda(X/L^4)$。每侧上界均为 $O(X^{7/8})$，故余格两侧至少 $X^{1/11}$。用全部边除以兼容格的总容量，必有一格满足
$$
 d\rho L\ \ge\ \frac{4\log3-o(1)}{(2\lambda-\lambda^{-1})(8\omega(8)-1)}>1.20.
$$
§2 遂给所需下界。更一般地，用 $g_N$ 记中央双素有序对数除以 $S_NN/(3L_N^2)$。只须从 $4\log 3$ 减去 $g_N$。因此若 $\limsup\mathcal R(M_*)\le1.15$，则
$$
 \liminf_{N\to\infty,\ 2\mid N}g_N
 \ge4\log3-1.15(2\lambda-\lambda^{-1})(8\omega(8)-1)>.30.
$$

## 4　自然率、反例检查与可单独攻击的量

**局部率。** 固定 t，令 $\beta_\ell$ 为 x、y 在 $\mathbb F_\ell^k$ 独立均匀时所有 $t-x_i y_j$ 均非零的概率除以 $(1-1/\ell)^{k^2}$。一致有 $(\prod\beta_\ell)^{1/k^2}\sim e^\gamma\log k$。在 $\ell\le2k$ 上界直接舍弃事件，下界每个素数可选两侧各至少固定比例的余类使全格合法，代价 $\exp(-O(k\pi(2k)))$。在 $\ell>2k,\ell\nmid t$ 令 D 为 x 的非零不同余类数，条件概率为 $(1-D/\ell)^k$。下界用 $D\le k$，上界相对 $(1-k/\ell)^k$ 至多乘 $\exp(2k(k-D)/\ell)$，逐行碰撞概率至多 $k/\ell$，故 $|\log\beta_\ell|\ll k^3/\ell^2$。尾和为 $o(k^2)$。若 $\ell>2k,\ell\mid t$，概率为 $(1-1/\ell)^{2k}$，而 $\sum_{\ell\mid t,\ell>2k}1/\ell=o(1)$，分到 L 前后用 Mertens 和素因子个数即可。早先试 $k=L^{.6}$ 时，取 t 含至 $cL$ 的所有素因子会使这里多出趋向 $1/.6$ 的倍率。当前尺度避开了它。

**随机对照。** 先剔除与 W 不互素的整数，余者独立以 $1/(\rho L)$ 入选。按 §1 的候选上界和互异性，期望给 $\mathcal R(M)\le1+o(1)$ 的高概率上界。§2 取相同的确定性 x、y 供测试，只随机化输出。总边数期望 $\asymp X^2/L^3$，每个输出重数 $O(X)$，方差 $O(X^3)$，下界也成立。模型参见 [Táfula §2](https://arxiv.org/pdf/2512.16557#page=2)。

**只留一维素数组。** 取 $X^{1/10}\le U\le2\sqrt X$，互异正整数 $x_i\le U$，令 $H_t(\mathbf x)$ 为 $1\le y\le2X/U$ 中全部 $t-x_i y$ 为允许区间素数的个数。记 $\nu_\ell$ 为这些式子模 $\ell$ 根的并集大小，$D_t=\prod_\ell(1-\nu_\ell/\ell)(1-1/\ell)^{-k}$。可单独假设
$$
 H_t(\mathbf x)\le (2X/U)(1.15/L)^k D_t(\mathbf x).
$$
取 $U=\max x_i$，对 t、U、x 求和 $H_t^k$ 即上界 $M_*$。实际只需此式的 k 次矩上界。局部部分无条件满足
$$
 U^{-k}\sum_{\mathbf x\ {\rm distinct}} D_t(\mathbf x)^k
 \le [(1+o(1)) e^\gamma\log k]^{k^2}.
$$
理由是 $\ell\le2k$ 或 $\ell\mid t$ 仍按上段。其余各素数的对数正部至多 $2k(k-\nu_\ell)/\ell$。超过 $L^2$ 的部分把碰撞记在 $x_i$ 及非零差 $x_i-x_j$ 上，每个数付 $\sum_{\ell>L^2,\ell\mid n}1/\ell\ll1/(L\log L)$，总费 $o(k^2)$。中段逐行暴露，每个 $\ell$ 的禁集为零及前行余类，大小至多 k。新行的指数
$$
 Z_i=2k\sum_{2k<\ell\le L^2,\ell\nmid t}\ell^{-1}
 1_{x_i\bmod\ell\ {\rm 在禁集}}
$$
一致为 $O(k)$。以两倍的 $Ck$ 阶 Taylor 正项和上界 $e^{Z_i}$，C 取足够大常数。每项模数至多 $L^{2Ck}=X^{o(1)}$，条件均值用中国剩余定理按独立模型上界，代价 $1+o(1)$。逐行均值至多
$$
 (2+o(1))\prod_{\ell>2k}(1+(k/\ell)(e^{2k/\ell}-1))=\exp(o(k)).
$$
中段可放宽 x 互异性。乘 k 行即得，$X^2$ 个 t、U 的损失可吸收。

**查新判断。** [Soundararajan–Xu §6](https://arxiv.org/pdf/2212.06098#page=20) 已用固定移位二阶方阵及短斜率、长变量上筛。[Tao–Ziegler 定理 1.4](https://arxiv.org/pdf/1603.07817#page=4) 的 $t+P_{ij}$ 可取 $P_{ij}=-x_i y_j$，限固定系统及变量同尺度。[Kuperberg 猜想 1.3 与定理 4.1](https://arxiv.org/pdf/2210.09775#page=3) 分别针对小平移族、带阶乘损失的上筛。这里增长边长把一个缺口转成全部中心合计仍能检测的异常，单变量上界的增长范围与常数仍是实质缺口。与项目 X102 RECTANGLE 相比，此处只看正的互异素数方阵，且让 t 自由。较轻的固定阶局部条件宜另行评估。

## 5　薄集能伪造方阵过量，先删一批输出地址

[推过] 在 §4 的随机输出对照中选 $X\le t\le5X/4$ 为 W 的倍数。从 $[.70\sqrt X,.71\sqrt X]$ 内同余于 $1\bmod W$ 的整数任取两组，各有
$$
 a=\lfloor\sqrt X L^{-k/4}\rfloor
$$
个。因 $\log W=o(k)$，这些地址足够。把所有 $t-xy$ 加入输出集，每个与 W 互素。改变至多 $a^2\le X L^{-k/2}=o_A(X/L^A)$ 个地址，任何按固定对数幂归一、单地址权至多固定对数幂的一阶平均都不变到任意对数精度。对这张满图使用 §2 的无放回计数式和去重，得到 $\mathcal R(M_*)\ge(1-o(1))\sqrt L/(e^\gamma\log k)\to\infty$。这是合成输出标签的对照。

**建议优先用更弱的上界。** 令 $M^{\rm del}$ 为从输出素数中共删至多 $X/L^3$ 个地址后，所有中心合计的方阵数最小值，$M_*^{\rm del}$ 同理。§1 全部结论仍成立。§2 的真对照每对 x、y 至多损失 $X/L^3$ 个 t。§3 固定 N 后每个被删素数 p 对应唯一 $m=N-p$，候选短素因子至少 $N^{1/8}$，计档后至多 8 个，故总损失 $O(X/L^3)$。上述人为植入的整块可一次删净。该改法允许证明上界时先移除一小批共同的异常地址。
