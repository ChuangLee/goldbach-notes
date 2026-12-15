# 共用中心的逐项高度过渡

[推过] 用 HEIGHT 的记号，$U=\sqrt X$，$L=\log X$，$l=\log L$。令 $H_k$ 为全部 $k$ 个不同偶中心的集合 $\mathcal N\subset[3X/2,33X/20]$ 中，共用一套整数系数、逐项整除所有实际合数行的最小高度的**最大值**。则
$$
 \boxed{\quad H_k/U\longrightarrow
 \begin{cases}
 1 & k l/L\longrightarrow 0,\\
 1+\alpha & k l/L\longrightarrow\infty,
 \end{cases}\qquad \alpha=(\sqrt{13/3}-1)/2.\quad}
$$
第一行的上界对每个指定的中心组都成立，每个中心可另选第一端真素数子表，甚至可放宽为 $(X/2,X]$ 内不含 $\le X^\eta$ 素因子的整数，$0<\eta<1/2$ 固定。整个中心组仍共用一套 $w$，且 $w_1$ 的素因子均 $\le U$。第一行下界用 HEIGHT §5–6 选一个普通中心，再添满 $k$ 个。第二行上界用 HEIGHT §1 的统一表。临界比例有限正数时的具体常数另问。

## 同一个大素数所带的全部系数一起修正

固定 $0<\epsilon<1/3$。从 HEIGHT 的 $D_*$ 出发，把 $\alpha$ 改为 $\epsilon$，所得记为 $D$。先取 $w_d=D\mu(d)$。一次素因子都已覆盖，唯一需要修补的情况是
$$
         x=v\ell^2,\qquad \epsilon U<\ell\le U/\sqrt3,\qquad 3\le v\le\epsilon^{-2}.
$$
这是因为含 $>U$ 素因子的合数行和真素幂原和为零，且 $\ell>\epsilon U$ 时对充分大 $X$ 有 $\ell^3>X$。纯平方 $x=\ell^2$ 落在原窗时 $\ell>U/\sqrt2$，不在上述修正范围。

对每个这样的 $\ell$，用选中的行形成
$$
 M_\ell=\ell\operatorname{lcm}\{t/\ell^{v_\ell(t)}:x=\ell t\text{ 被选中}\}.
$$
空集最小公倍数约定为 1。只构造确有需修补平方行的 $\ell$ 即可。这里所有 $x$ 都因含 $\ell$ 而已知为合数。取 $K_\ell=c_\ell M_\ell\equiv-D\pmod{\ell^2}$，$|c_\ell|\le\ell/2$，由 $v_\ell(M_\ell)=1$ 可解。所有 $\ell\mid d\le U$ 的系数一起改成
$$
                   w_d=\mu(d)(D+K_\ell).
$$
不同修正的下标不相交，因为 $(\epsilon U)^2>U$。$v_\ell(x)=1$ 时整行所加是 $x$ 的倍数。$x=v\ell^2$ 时，其他大素数的修正不介入，因为 $v<\epsilon U$。不含 $\ell$ 的系数和为 $D\sum_{e\mid v}\mu(e)=0$，含 $\ell$ 的各项都是 $\ell^2$ 的倍数，并且 $v\mid D$ 和 $v\mid M_\ell$。故 $x$ 整除系数和。

## 各修正的高度

另固定 $0<\beta<1$。在 $t\le U/\epsilon$ 里，所有 $q\le\beta U$ 的一次素因子和全部高次素幂给最小公倍数的对数贡献合计
$(\beta+o_\epsilon(1))U+O_\epsilon(\sqrt U\log U)$。更大的素因子 $q$ 迫使 $t=a q$，$a\le1/(\beta\epsilon)$。对每个中心，所需的 $q$ 满足
$$
 q\le Z=U/(a\epsilon),\qquad q\text{ 为素数},\qquad N-\ell aq\text{ 第一端合格}.
$$
若第一端是真素数，可直接用 [Ford §2.2.2 定理 2.5，第 19–20 页](https://ford126.web.illinois.edu/sieve2023.pdf#page=19) 于 $n,N-\ell a n$。若 $(\ell a,N)>1$，共同素因子小于 $X/2$，无真素数第一端。其余情形 $\Delta=N\ell a$，坏素数各少一根，其余各有两根。注意 $2\mid N$，$a$ 必为奇数。

统一处理真素数和粗数。取 $y=X^{\min(\eta/2,1/100)}$，则 $q>\beta U>y$。对每个素数 $r\le y$，禁掉 $n(N-\ell a n)\equiv0\pmod r$ 的 $\omega_r$ 个类。如果禁满则计数为零，否则 $\omega_r=2$，仅在 $r\mid\Delta$ 时为 1。用 RESULTS §4 的大筛推导，点列长度为 $Z$，模数上限 $\sqrt Z$，归一化的期望 $\mathbb E\log d\le 2\log y+O(1)<\frac14\log Z$。故
$$
 \#q\ll Z\prod_{r\le y}(1-\omega_r/r)
 \ll_\eta \frac{Z}{L^2}\prod_{r\mid\Delta}(1-1/r)^{-1}
 \ll_\eta Zl/L^2.
$$
最后一步用 $\Delta\le X^2$，对 $r\le L$ 用 Mertens，余下按 $\log\Delta$ 计数。按有界的 $a$ 求和、对每个 $q$ 付 $O(\log U)$ 后，合计
$$
 \log M_\ell\le (\beta+o_{\epsilon,\beta}(1))U+O_{\epsilon,\beta,\eta}(kUl/L).
$$
只对每个系数取最大值，不把各 $\ell$ 的最小公倍数相乘。取 $k=o(L/l)$，修正高度低于 $\log D$，故总高度 $\le(1+\epsilon+o(1))U$。令 $\epsilon\to0$。更细地，取 $\beta=1/4$，在求和中保留 $\sum_{a\le 4/\epsilon}1/a$，则上界中的末项为 $O_\eta(kUl\log(4/\epsilon)/(\epsilon L))$。例如对 $\tau=kl/L\to0$ 可取 $\epsilon=C_\eta\tau\log(4/\tau)$，此时 $a$ 仍只到 $O(L)$，所有因子尺度和误差一致。

## 选一批中心，迫使任意低权回到统一下界

设 $k l/L\to\infty$。固定 $0<\delta<.01$，按 HEIGHT §3 取 $\epsilon$ 充分小，再取更小的 $\gamma>0$。此处的 $\epsilon$ 和上界相互独立。取常数 $R>10/(\delta\epsilon)^2$，令
$$
 W=2\prod_{R<r\le L^{1/3},\ r\ne B} r,
$$
积遍历素数，$B$ 取 [Ford–Green–Konyagin–Maynard–Tao 推论 6、引理 7.2 证明式 (7.2)](https://arxiv.org/pdf/1412.5029#page=33) 给的至多一枚例外素数，充分大时 $B\ne2$。故 $W/\varphi(W)\asymp_R l$，$\log W\ll L^{1/3}$。在区间里所有 $W$ 的倍数中独立等概率抽 $k$ 次，允许重复，最后去重后补足 $k$ 个不同中心。

对任意预先选定、与 $W$ 互素的奇合数行 $x\in[(1/2+\gamma)X,X]$，一次命中的概率 $\gg_{R,\gamma} l/L$。确实，只需在 $((3/2)X-x,(3/2+\gamma/2)X-x]$ 内取素数 $p\equiv-x\pmod W$。该区间完全落于 $(X/2,X]$。按式 (7.2) 在 $1<d\mid W$ 合并原始特征，再对模 $W$ 用特征正交，非主特征总误差
$$
 \ll \frac1{\varphi(W)}\sum_{d\mid W}\varphi(d)X\exp(-3c\sqrt L)+O(L^2)
 \ll X\exp(-2c\sqrt L).
$$
主特征用素数定理，扣去素幂，得 $\gg_\gamma X/(\varphi(W)L)$ 个合格素数，再除以 $O(X/W)$ 个可选中心。于是每个指定行的漏失概率统一至多 $b=\exp(-c_{R,\gamma}kl/L)=o(1)$。若一个测试有固定有界个指定行，失败概率亦 $o(1)$。允许行重用，所有测试按出现次数计。因而任何预定的有限批测试族都可同时只漏 $o(1)$ 比例，按期望和 Markov 即可。长度随 $X$ 变化的单族也如此。

以下所有见证在抽中心前固定。假设 $h\le(1+\alpha)U$。

1. 取 HEIGHT §2 的有限盒覆盖 $r/U\in[\epsilon,1-\epsilon]$。对每个盒子，$s=2,3$ 各固定一个适用的 $t$，使其分量素数来自对应互不相交的小区间。这一步不按 $r$ 改 $t$。把所有这些 $t$ 的非空真子积以及全部不超过 $R$ 的奇数 $d>1$ 合并为有限表。对每个 $d$，用全部 $.78X/d<u<.80X/d$ 的素数 $u$ 指定行 $du$。$d$ 的每个素因子均 $\le R$ 或 $>L^{1/3}$，且 $u>U$，故与 $W$ 互素。每个 $d$ 只漏 $o(1)$ 比例，余下 $u$ 的对数和 $\gg X/d\gg U^{4/3}$。如 HEIGHT §2，即得这些 $d$ 上 $w_d=\mu(d)w_1$。
2. 对每个 $r$ 指定上一步的两行 $rt$。它们都在 $(.70X,X)$ 内，各素因子都 $>L^{1/3}$。除 $o(U/L)$ 个 $r$ 外，$r\mid w_1,w_r$。这是第一批必须付出的素数。
3. 对每个 $\delta U<\ell<(\alpha-\delta)U$，按 HEIGHT §3 生成两个素数段的见证测试 $(\ell,\pi)$。第一段 $\pi\in(Y/2,Y]$ 改成 $((1/2+\gamma)Y,Y]$，其中 $Y=X/\ell$，代价至多 $(\gamma/\delta+o(1))U$。第二种情形的 $5\ell\pi$ 位于 $(.6X,X)$。第三种情形的第二段令 $m$ 等于不超过 $Y/\pi$ 的最大奇数，故 $m\pi/Y>m/(m+2)\ge3/5$。余下所需 $\pi g u$ 各预选一个素数 $u$，把其下端取成 $\max(U,.60X/(\pi g))$，区间长度依旧 $\gg_\epsilon U$。每次测试还同时包含 $\pi\le(1-\epsilon)U$ 时第 2 步的两行，以及 $\ell$ 的两行。所用 $m,g$ 有界且小于 $R$，故全部测试符合抽样条件。失去 $o_\delta(U^2/L^2)$ 个测试即能使除 $o_\delta(U/L)$ 个 $\ell$ 外，每个 $\ell$ 损失 $o_\delta(U/L)$ 个 $\pi$。按 HEIGHT §3 的取整与反演，只再损失 $o_\delta(U)$ 的对数。因 $5/(6(\alpha-\delta))>1+\alpha$，取 $\epsilon,\gamma$ 充分小仍迫使各保留的 $\ell$ 满足 $w_\ell=-w_1$。
4. 每个 $\ell$ 的平方见证 $v\ell^2$ 按 HEIGHT §3 预选。$v\le\delta^{-2}<R$。排掉 $1/2<v(\ell/U)^2<1/2+\gamma$ 的 $\ell$，至多损失 $O_\delta(\gamma)U+o_\delta(U)$ 对数，因只涉及有限个 $v$ 和固定比例区间。其余又只漏 $o_\delta(U/L)$ 行，给 $\ell^2\mid w_1$。

四步共用同一批中心。由素数定理
$$
 \log|w_1|\ge(1-2\epsilon+\alpha-2\delta-O_\delta(\gamma)+o(1))U.
$$
按 $\gamma,\epsilon,\delta$ 的次序趋零，即得第二个首常数。这个极值过渡用了真素数第一端的分布与指定合数行，删去全部真表示仍保留所有使用的行。

[灵感] 临界段 $k\asymp L/l$ 的最优中心还要分配小素数。让所有 $N$ 同被 3 整除会损失 $3\ell^2$ 和 $3\ell\pi$ 的见证。可尝试把中心按可见小素数分群，再对同一 $\ell$ 的所有对应段联合定价。

[数值] 运行 `python3 -B group.py`。对于 $X=10000,N=15002$，$\ell=29,31,37$ 的平方行都需按构造处理。若对所有 $\ell$ 只改 $w_\ell$，$x=7569=29^2\cdot 9$ 时余数 1827，必须同步处理 $d=87$。该例完整表最高 175 位，旧表 212 位。对于 $X=250000$ 的四中心组，固定切口下本构造为 1373 位，高于统一旧权的 1160 位。有限时可在已验证的各套权中取最小者。代码中的 cut 取 $\max(\lfloor U/4\rfloor,\lfloor X^{1/3}\rfloor)$，测试一组有限切口。所有中心在构造中只检查第一端，第二端的真素性仅在审计阶段读取。
