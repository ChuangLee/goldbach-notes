# 所有目标类再按低位分桶，仍能交换真表示

[推过] 沿用 [SWAPS](SWAPS.md) 的 $L=\log X$，$U=\sqrt X$，$I=(X/2,X]$，$3X/2\le N\le33X/20$ 为偶数。取 $J_N=I\cap(N-I)$，$H_N=2X-N$，$\mathcal P_N=\{x\in J_N:N-x\text{ 为素数}\}$，$G(E)$ 为整数集合 $E$ 中素数的个数，$G=G(\mathcal P_N)$。第一端记作 $p=N-x$。对二幂 $M=2^m\ge2$ 公布
$$
 A_{d,b}(E)=\#\{x\in E:d\mid x,\ x\equiv b\pmod M\},
 \qquad 1\le d\le U,\quad b\bmod M.                         \tag{1}
$$
$G_b=\#\{x\in\mathcal P_N:x\text{ 素},\ x\equiv b\pmod M\}$。只需考虑奇桶。

对任意固定 $A>0$，可同时取 $M\le L^A$。**[用 GRH]** 存在绝对 $c>0$，可同时取 $M\le X^c$。在对应范围内，除 $o(X)$ 个中心外：

1. 有真素数第一端的两张实际子表 $E,F\subset\mathcal P_N$，(1) 完全相同，$G(E)\gg G$，$G(F)=0$。可取 $\gg G$ 个互不重叠的三换三，每组选一侧，给出 $2^{\gg G}$ 张同表值的子表。
2. 固定一个充分小的绝对 $\eta>0$，允许新增第一端是两枚不同素数的乘积，且两枚都 $>X^\eta$。从完整 $\mathcal P_N$ 出发，可保持 (1) 而把 $G$ 降至零。构造改变
$$
                  \sum_{b\text{ 奇}}\left\lceil3G_b/2\right\rceil
                = \frac{3G+\#\{b:G_b\text{ 奇}\}}2                 \tag{2}
$$
行。该费用在逐桶仅用 [SWAPS §1](SWAPS.md) 的两种同向交换时最小。若有多个奇桶，要分别承担取整。

(1) 确定单个目标类上全部正整数阶的逆幂矩低 $m$ 位，
$$
 \sum_{\substack{p=N-x,\ x\in E\\p\equiv N\pmod d}} p^{-j}
 \equiv \sum_{b\text{ 奇}} A_{d,b}(E)(N-b)^{-j}\pmod M,\qquad j\ge1.     \tag{3}
$$
因此任意多阶都保不住这些被交换的真表示。这里每个 $d$ 只读 $p\equiv N\pmod d$。若保留每个 $d$ 的全部剩余类，对充分大的 $X$，逆幂矩低两位已经可以重建全窗奇地址，见 [RECOVER](RECOVER.md)。

[无条件幂范围](BUCKET-POWER.md) 在 $M\le X^{1/50}$ 保留结论 1。结论 2 允许最后剩余任意固定负对数比例的真表示。

## 1 两个按桶的均方估计

写
$$
 \mathfrak S(N)=\prod_{r\mid N}\frac r{r-1}
               \prod_{r\nmid N}\left(1-\frac1{(r-1)^2}\right),
 \qquad W_N=\mathfrak S(N) H_N/L^2,
$$
积遍历素数。偶数情形有绝对正常数下界。在 [SWAPS §3](SWAPS.md) 选定有限个三因子矩形，使 $\kappa>0.55$，最小素因子 $\ge X^\delta$，最大素因子 $\le X^{1/2-\delta}$，$\delta>0$ 固定。具体地，对 $x=a_1a_2a_3$，按递增顺序取三个素因子，$(\log a_1/L,\log a_2/L)$ 在有限个互不交矩形组成的 $\mathcal R$ 内，闭包包含在 $0<s<t<1-s-t<1/2$。有
$$
 \kappa=\iint_{\mathcal R}\frac{ds\,dt}{s t (1-s-t)}.
$$
整片开域积分为 $\pi^2/12$，故上述矩形可取。令 $T_b$ 为这类三因子行中 $x\in\mathcal P_N$ 且 $x\equiv b\pmod M$ 的行数。第一个均方估计给
$$
 G_b=(1+o(1))\frac{W_N}{\varphi(M)},\qquad
 T_b=(\kappa+o(1))\frac{W_N}{\varphi(M)}.                \tag{4}
$$

第二个估计提供交换所用的行。按 [SWAPS §2](SWAPS.md) 取 $X^\delta\ll D\le U$，$Y=X/D$，取素数 $a\asymp D$ 和素数 $u$ 在尺度 $Y$ 的固定比例区间，保证 $au,N-au\in I$。令 $u\equiv r\pmod M$，$r$ 奇，分别数第一端 $N-au$ 为素数以及为 $vw$ 的行，后者 $v,w$ 素且 $X^\eta<v<X^{1/10}$。二者分别满足
$$
 V_{a,r}\gg\frac{\mathfrak S(N)X}{\varphi(M)aL^2},\qquad
 V'_{a,r}\gg H(\eta)\frac{\mathfrak S(N)X}{\varphi(M)aL^2},
 \qquad H(\eta)=\int_\eta^{1/10}\frac{ds}{s(1-s)}.         \tag{5}
$$
先固定 $\eta>0$ 再令 $X$ 充分大，比例区间固定后 (5) 的隐常数可与 $\eta$ 无关。每段只需排除 $O(D/(ML^{10}))$ 个 $a$，同段所有 $r$ 共用排除表。可同时处理 $O_\delta(L)$ 段和两段额外的平方根形状。每个 (4) 和 (5) 都对除 $o(X)$ 个外的同一批中心成立。

## 2 频率与误差预算

在原始 $\theta\in\mathbb R/\mathbb Z$ 变量上，和为 $N$ 的条件仍由第 $N$ 个 Fourier 系数读取。记 $e(t)=\exp(2\pi i t)$。未限制的第一端用 $S(\theta)$，对应素数或 (5) 的 $vw$。限制奇桶的另一端用 $T(\theta)$ 表示 (4) 的 $x$，或用 $T(a\theta)$ 表示 (5) 的 $u$。$S$ 的底层区间为 $I$。对 (4) 记 $Y=X$，乘子为 1。选
$$
 Q=L^B\quad(M\le L^A),\qquad
 Q=X^\xi,\quad M\le Q^{1/20}\quad\text{[用 GRH]} .
$$
先选矩形和 $\eta$，再选 $\nu>0$ 小于每个素数变量尺度的幂以及 $D,Y$ 的幂，使相关变量下端皆 $\ge X^\nu$。第二种读数中 $a$ 与所有 $q\le Q$ 互素。取 $B$ 依 $A$ 充分大，或 $0<\xi<\min(\nu/100,1/100)$。后者给 $c=\xi/20$。大弧为既约 $h/q$，$q\le Q$，半宽 $Q/X$。这些弧互不相交。

### 小弧和逐中心例外

在小弧上取 $Q<q\le\lceil X/Q\rceil$ 且 $|\theta-h/q|\le q^{-2}$。(4) 的 $S$ 是素数指数和，由 [Vaughan 估计，Bell 定理 7](https://jordanbell.info/LaTeX/mathematics/vinogradov-estimate/) 分部求和得 $\sup |S|\ll (XQ^{-1/2}+X^{4/5})L^{O(1)}$。配合 $\int |T|^2\le X$，单桶小弧系数按 $N$ 的平方和 $\ll X^3 L^{O(1)}/Q$。

对 (5) 先固定 $r$，故 $T$ 与乘子 $a$ 无关。扩大到所有整数 $a\asymp D$，如 [HEIGHT §5](HEIGHT.md) 展开平方，得
$$
 \sum_{a\asymp D}|T(a\theta)|^2
 \ll Y\left[D+(Y/q+1)(D+q\log q)\right]
 \ll DY^2 L/Q .
$$
这里 $Q$ 远小于 $D,Y$。$S$ 的系数仍至多为 1，因为若第一端为 $vw$ 则 $v<w$。Parseval 后单个 $r$ 按 $(N,a)$ 的平方和 $\ll XDY^2L/Q$。

以 $Y/(ML^4)$ 为容差，并合每个奇类。(4) 的小弧例外至多 $O(X M^3 L^{O(1)}/Q)$ 个中心。(5) 的小弧例外至多 $O(XD M^3 L^9/Q)$ 个 $(N,a)$，所以超出 $D/(ML^{10})$ 个坏 $a$ 的中心至多 $O(XM^4L^{19}/Q)$。并合所有段和二幂后仍是 $o(X)$。实际使用 $u\equiv b/a$，上述估计已覆盖每个类。

### 大弧上的二进限制

对 $\theta=h/q+\beta$，先处理未限类的 $S$。在素数或 $vw$ 的最后一个素数变量上按模 $q$ 分可逆类。主项系数 $\mu(q)/\varphi(q)$。因此 $4\mid q$ 以及其他非平方自由 $q$ 不贡献主项。

再处理 $T$。令 $Y_0$ 为最后一个素数变量的尺度。对三因子行先定前两枚素数，所得积 $A_0$ 与 $Mq$ 互素，最后一枚素数被指定在模 $M$ 的一个奇类。对单素数直接取 $A_0=1$。在平方自由 $q$ 上，若 $q$ 奇，由 CRT，$M$ 的单类限制只在指定奇类分布的总质量上乘 $1/\varphi(M)$，模 $q$ 的单位群依然均匀。若 $q=2q'$，相位的模 2 部分恒为 $-1$，模 $q'$ 的单位群仍均匀。乘上外部的奇数 $a$ 也一样。因此两种情形的系数都是
$$
                         \frac{\mu(q)}{\varphi(q)\varphi(M)}.          \tag{6}
$$
这一步同时解释选择二幂的原因。若 $M$ 有奇素因子 $r$，在 $b\equiv N\pmod r$ 的桶中，第一端必须等于 $r$ 才可能是素数。

给出一致误差。模数至多 $qM\le QM$。对数幂范围用 [Siegel–Walfisz，可用 Thorner–Zaman 定理 1.1 和 (1.6)](https://arxiv.org/pdf/2108.10878#page=2) 取任意负对数幂。幂范围 [用 GRH] 用 [Ernvall-Hytönen–Palojärvi 第 2 页推论 2](https://arxiv.org/pdf/2003.01925#page=2)，单类误差 $O(\sqrt{Y_0} L^2)$，模 1、2 可由模 4 合并。$Y_0\ge X^\nu$，满足推论的尺度条件。所有类最多 $QM$ 个，权的变差 $O(Q)$。按前面固定的素数求和，$\sum Y_0\ll X$，因各变量只跨固定正幂段且素数倒数和有界。前面变量的无扭和在换元到乘积后作分部求和，导数只来自 $1/v$ 和 $1/\log(x/v)$ 一类权，可用同一上界。于是 $(S,T)$ 的误差分别不超过 $O(XE),O(YE)$，其中
$$
 E=L^{-C}\quad\text{或}\quad E=Q^2M X^{-\nu/2}L^{O(1)} .
$$
非平方自由 $q$ 只需估 $S$ 的误差，另一因子用平凡界。大弧总长度 $O(Q^3/X)$，故系数误差 $O(YQ^3E)=o(Y/(ML^4))$。

连续积分部分如 [SWAPS §2](SWAPS.md)。未限的素数密度 $1/\log x$，三因子密度
$\iint_\mathcal R ds\,dt/[s t\log(x/X^{s+t})]=(\kappa+O(1/L))/L$，$vw$ 密度 $\int_\eta^{1/10} ds/[s\log(x/X^s)]=(H(\eta)+O_\eta(1/L))/L$。积分在 $\beta$ 上的界分别为 $O_\eta(X/(L(1+X|\beta|)))$ 和 $O(Y/(L(1+X|\beta|)))$。主项把截断奇异级数与积分分离。补齐全实轴给 (4) 中长 $H_N$ 的交窗，或 (5) 中长 $\asymp Y$ 的 $u$ 区间，尾部相对误差 $O(1/Q)$。奇异级数截断的绝对尾按 $N$ 平均 $O(Q^{-1/2})$，见 [HEIGHT §5](HEIGHT.md)，可同时对所有段和桶去掉同一批 $O(XQ^{-1/4})$ 个中心，余下尾部 $O(Q^{-1/4})$。这证明 (4) 和 (5)。

## 3 分配与取整

固定 $b$，令 $D_{a,b}$ 为其 $T_b$ 条三因子行中含 $a$ 的数量。均匀有
$$
                    D_{a,b}\ll_\delta\frac{\mathfrak S(N)X}{M a L^2}.   \tag{7}
$$
固定另一因子 $a'$，最后一素数 $v$ 长度尺度 $Z=X/(aa')\gg X^\delta$，取 $v\equiv b/(aa')\pmod M$。把 $v$ 写成 $Mn+r$，对 $v,N-aa'v$ 用二式上界筛，筛到 $X^{\delta/30}$。因 $M\ll X^{\delta/100}$，长度 $\asymp Z/M$ 足够。奇筛素数与 $Maa'$ 互素，禁两类，只有整除 $N$ 时禁一类。2 可跳过。由 [RESULTS §4](RESULTS.md) 的大筛推导，计数 $\ll_\delta \mathfrak S(N) Z/(M L^2)$。也可用 [Ford 定理 2.5](https://ford126.web.illinois.edu/sieve2023.pdf#page=19)。在 $a'$ 上按素数倒数和求和即得 (7)。

各小素因子落在 $[D,1.01D)$ 段，取 $u\in(.73X/D,.76X/D)$。有 $u>U$，$au\in J_N$。删去 (5) 的坏 $a$ 以及含它们的全部三因子行。每段每桶最多删 $O(X/(ML^{10}))$ 行，故总损失 $o(G_b)$。令 $r=b/a\bmod M$。按 (5)(7)，每个保留的 $a$ 有 $D_{a,b}\le C V_{a,r}$，其中 $C$ 固定。对三因子行取极大的子族，各 $a$ 使用次数不超过 $V_{a,r}$。若已选 $m_b$ 行，每条未选行含一枚满额因子，故 $T_b-o(G_b)-m_b\le3C m_b$。保留其中至多 $\lfloor G_b/2\rfloor$ 条。这仍给 $\gg G_b$ 个互不重叠的交换。每条取两个桶内真素数行和三个分别含 $a_1,a_2,a_3$ 的供应行
$$
                    (a_1a_2a_3,x_1,x_2)\longmapsto(a_1u_1,a_2u_2,a_3u_3).
$$
两侧除了 $d=1$，恰在 $d=a_1,a_2,a_3$ 各暴露一次。来自不同 $a$ 的供应行不重合，因为只含一枚 $\le U$ 的素因子。所有行都在同一个桶中。

放宽首端时，先选 $\eta$ 使 $H(\eta)$ 足够大，(5) 保证 $V'_{a,r}\ge D_{a,b}$。常数依赖顺序为先定矩形和 $\delta$，再定 $\eta$，最后定频率幂 $\xi$。每桶取 $\lfloor G_b/2\rfloor$ 个三因子行。若还余一枚真素数，按 [SWAPS §5](SWAPS.md) 取 $a\in(.82,.83)U$，$a'\in(.85,.86)U$。二者乘积总在 $J_N$。供应 $u\in(1.04,1.06)U$ 用 (5) 并限 $u\equiv b/a$ 或 $b/a'$。另对 $a$ 用 (5) 的真素数版本，把 $u$ 取成上述 $a'$ 段，$a'\equiv b/a$。每个合格 $a$ 有 $\gg U/(ML^2)$ 个 $a'$ 候选，删去 $O(U/(ML^{10}))$ 个不合格 $a'$ 后仍有一个。这两段与原三因子段不交。用 $a a'$ 与一枚真素数行换两条供应行，完成 (2)。新增第一端全是半素数，与旧表天然不交。

## 4 真实复核

[数值] `sh replay-bucket.sh` 重算 [七组输入](bucket.json)、[两批逐行记录](bucket-witness.json) 和 [独立核验](bucket-check.json)。[生成器](bucket.py) 按最小素因子筛和因子列表更新分桶向量。[核验器](verify_bucket.py) 不导入生成器，按试除重验每行，再对所有模数逐个扫倍数。有限例选较小第一端因子 $>X^{1/12}$。定理中 $\eta$ 由供需常数选取。

* $X=250000,N=390000,M=32$，真实子表两侧各 1271 行，真表示数为 847 与 0。全部 16000 个桶格相同。模 32 的逆幂矩按 8 阶周期全同。升至模 64，$d=1$ 的一阶矩分别是 3、35。
* 同一中心容许第一端半素数时，完整表中更换 1725 行，真表示数从 2930 降至 1783。保留与原表共同的行后逐格再验。升到模 64，已换部分在 $d=7$ 的一阶矩为 0、32。
* 新输入 $X=212131,N=330330,M=32$，真实子表可吞掉 869 个表示，半素数首端的全表交换吞掉 928 个。小例 $X=1600,N=2400$ 在 $M=16$ 仍有一组三换三，$M=32$ 贪心没有找到。

## 5 前例和下一次分界

[I. F. Anderson v13 和后继版本](https://www.preprints.org/manuscript/202604.0599) 已把二幂模数、固定类限制和奇异级数分离用于真素数和的几乎处处估计。 [Salmensuu](https://arxiv.org/abs/2106.00778) 的大模数定理采用模数或剩余类的例外集。这里还用三因子形状、指定乘子与余因子、逐桶容量和整数配额。下一次可保留同一批输入，加入多组独立的非目标剩余类，寻找从 (3) 的交换到 RECOVER 全地址恢复之间的分界。
