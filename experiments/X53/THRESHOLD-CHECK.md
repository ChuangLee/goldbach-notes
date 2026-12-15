# THRESHOLD 独立复核与有限截断二阶矩

[推过] 复核范围为 THRESHOLD 首稿、HARMONIC §1、3、6 与 SQUAREFREE §2。THRESHOLD 的 (1) 两边、奇平方自由上半窗和实符号延伸均成立。

## 1 复核节点

* (2) 在连续幂上取 $d^2=a^2+\sum\min(1,r_p^2)/p$。$P$、$g$ 在越过 $\delta$ 时允许跳变，首次触边只用 $d$ 连续。对 $p\in\mathcal R$，选 $m$ 无异常因子得 $v_p(pm)=1$，所选各行不交。丢弃 $|\mu_B-\mu_{B/p}|>\delta/8$ 的素数后，剩余 $m$ 中有正比例产生固定量误差。由 (6) 可将丢弃的调和质量界为 $O_{\delta,j}(U^j)$。对 $|g|>1$ 用四阶矩，$|g|\le1$ 且出现异常时直接付 $P$。这里 $C\delta^2U$ 的常数独立于 $\delta$。正交投影和 $U\le\sum b_p^2/p+P$ 给 $d^2\ll\mathbb E_B g^2+\delta^4U+P$，依次吸收有效。
* (9) 抽 $p^j$ 后的主项为 $\sum b_p 1_{p\in I}\sum_{j:p^j\le B}\lfloor B/p^j\rfloor/B$。$j=1$ 的取整误差不超过 $B^{-1}\sum|b_p|\ll\sigma$。剩余高幂按 $\sum_{p,j\ge2}j^2/p^j<\infty$ 和 Cauchy 即可。取 $1_{p\in I}$ 时直接求和，误差 $O(1)$。平移 $W_I(B/p^j)-W_I(B)$ 在 $1/p^j$ 权中有有界一、二次矩。删除的代价是 $O(\sigma\sqrt t\,\sigma^{3/8})$，剩余 $g$ 换为 $f-1$ 付 $O(\sigma\sqrt t\,\sigma^{1/4})$，二者在 $T_0\le K\log t$ 时一致为 $o_K(1)$。仅在未删除处作最后的 Cauchy，主系数确为 1，使用 $\sigma^2-R$。
* (10)–(11) $y\ge2$ 时，对所有 $d$ 有 $|\mathbb E_x1_{d\mid n}-1/d|\ll x^{-\alpha}d^{-1+\alpha}$，包含 $d>x$。小段误差为 $O_K(e^{-t^2/10}t^{O_K(1)})=o(\sigma^2)$。中段 $|Z_m|>1$ 蕴含 $Z_+>1/2$，故二、四阶尾均被 $C Z_+^4 e^{4Z_+}$ 控制。$m^4\ll\sigma^2$ 成立。放回 $(n/x)^a$ 时用 $|y^a-1|\le |a||\log y|y^{-|a|}$，$0<y\le1$，取 $|a|<1/8$ 即得所需一致四阶界。
* $k\ge2$ 时除最大异常因子外，其余 $p_i\le\sqrt{2B}$，每个只付 $O(\sigma)$。唯一剩余区间的位移由 (9) 控制。$x=R/\sigma^2$ 后 $(x+\sigma^2)^2\le2x^2+2\sigma^4$，而 $\sigma^4(1+T_0)^2\to0$，精确得到 $e^{2T}/t$。
* 所有 $T>0$ 的常数下界可取 $B/2<p\le2B/3$，只有该素数改为 $1+\min(1,T\sqrt{B/t}/2)$。前窗只影响 $p$ 一点，上半窗奇平方自由合数 $3p$ 达到相同误差。其余只需 $T\ge\tfrac12\log t$。在该范围 $A=T-C$ 终为正，$D^{3/2}=o(D/A)$，$\mathbb E_B|Z|^6\ll D^3$ 与 $\mathbb E_B e^{4Z}\ll1$ 给基线所需精度，两个素数段改权代价 $O(B\eta D+B/L)$ 可由固定 $C$ 吸收。

## 2 从 (2) 抽出的独立结论

[推过] $B\ge2$，$z$ 是任意实加性函数，只要求互素时相加。记 $q=p^j$ 遍历不超过 $B$ 的素数幂，任意 $H>0$。则以绝对常数有
$$
 \inf_{u\in\mathbb R}\mathbb E_B\min(H^2,|z(n)-u|^2)
 \asymp
 \min\left(H^2,\inf_{a\in\mathbb R}
 \left[a^2+\sum_{q\le B}\frac{\min(H^2,|z(q)-a\log q|^2)}q\right]\right).
$$
完全加性时可把右侧内和换成只取素数，因 $\sum_{j\ge1} j^2/p^j\ll1/p$。外侧取 $H^2$ 是必需的，交替取远离任意共同斜率的素点值可令内和达到双对数量级。

**证明。** 缩放到 $H=1$。给定 $a$，删去残差绝对值超过 1 的素数幂恰好整除的整数。它们的比例至多是相应倒数和。其余残差置入加性函数，由正向 Turán–Kubilius 和 $\operatorname{Var}\log n\ll1$，取均值作为中心即得左侧的上界。

反向固定 $u$，令 $\sigma^2=\mathbb E_B\min(1,|z-u|^2)$，只需 $\sigma$ 充分小。按 THRESHOLD §1 令
$$
 r_q=\theta z(q)-a\log q,\quad
 \sum_q\tanh r_q\,\frac{\log q}{q}=0,\quad
 U=\sum_q\frac{\min(1,r_q^2)}q,\quad d^2=a^2+U .
$$
取 $b_q=r_q1_{|r_q|\le\delta}$，令 $P=\sum_{|r_q|>\delta}1/q$。用
$$
 g(n)=a\log n+\sum_{p^j\parallel n}b_{p^j},\quad
 \mu_x=\sum_{p^j\le x}(1-1/p)b_{p^j}/p^j,\quad A_x=a\log x+\mu_x.
$$
局部论证只需下列四项变动。

1. 用通常正向 TK 得 (4)。四阶矩的 $j=1$ 部分先用 $p\mid n$，再在 $p^2\mid n$ 扣掉 $b_p$。其余所有 $j\ge2$ 的绝对值都可由 $\sum_p\sum_{2\le j\le v_p(n)}c_{p,j}$ 控制，$c_{p,j}=|b_{p^j}|+1_{j=2}|b_p|$。将各阶正矩用独立几何模型控制。同一素数的 $m=2,4$ 阶矩用
$$
 \sum_{v\ge2}p^{-v}\Big(\sum_{j=2}^v c_{p,j}\Big)^m
 \ll_m\sum_{j\ge2}c_{p,j}^m/p^j .
$$
这是 $p^{-v/m}$ 权下与 $p^{-h/m}1_{h\ge0}$ 卷积的 Young 不等式。一次矩总和 $\ll\sqrt U$，方差和 $\ll U$，四阶单项和 $\ll\delta^2U$，故 (5) 仍成立。
2. $H_q$ 改为 $\sum_{B/q<s\le B,\ s\text{ 素数幂}}1/s$。$q\le\sqrt B$ 时素数部分 $\ll\log q/L$，高幂部分 $O(B^{-1/4})$。其余素数用原分段，其余高幂总权 $O(B^{-1/4})$。这给 (6)。
3. 在无异常素数幂恰好整除的整数上 $g=\theta z$。局部有 $|A_B-\theta u|\ll d+\sigma$。对每个坏 $q=p^j$ 取 $n=qm$，要求 $p\nmid m$ 且 $m$ 无任何坏素数幂恰好整除。第一条保留至少一半，第二条损失至多 $P$。所选整数在各个 $q$ 间不交。于是按 (7) 得 $P\ll_\delta\sigma^2+O_\delta(U^2)$，并将 (8) 中的 $g$ 换为 $g-\theta u$。
4. Ruzsa 方差式按全部素数幂使用，$\operatorname{Var}g\le\mathbb E_B|g-\theta u|^2$，$\sum_q(\log q)^2/q\asymp L^2$。投影和首次触边与 THRESHOLD 相同，得全程 $d\ll\sigma$。

在 $\theta=1$ 取该 $a$，即得所求反向式。

## 3 已读前例的边界

[Hildebrand §2，印本 96–97 页](https://www.numdam.org/article/AST_1987__147-148__95_0.pdf#page=4) 给出全部素数幂上的 Ruzsa 逆方差式。[Granville–Soundararajan 推论 1](https://arxiv.org/pdf/math/9909190#page=3) 控制 THRESHOLD 使用的符号均值。

[Koukoulopoulos 第 2 页 (1.2)](https://dms.umontreal.ca/~koukoulo/documents/publications/addfncs.pdf#page=2) 转述 Ruzsa 的浓度式，分母正是只取素数的截断量。它控制截断量大时单位区间中的质量，小量趋零时该式自身右侧会超过 1。[Stakėnas 第 257 页 (1)](https://epublications.vu.lt/object/elaba:6210566/MAIN#page=2) 列出 Ruzsa 的一般群值上界，由独立随机模型的例外概率控制真实整数的例外概率。反向的小量估计需要另作论证。上述两处只用于确定已知形式的覆盖范围。
