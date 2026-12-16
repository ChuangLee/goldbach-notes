# 随机码只支付对最终胜者透露的信息

2026-12-16 [B] X73 追加。状态为推过。保留 [CSP.md](../X73/CSP.md) 原件。以下仅替换 C4、C5 的网，得到
\[
 \mathbb E \sup_f \sum_i g_i Z_i(f)
 \ \lesssim\ \sqrt s\left\{\sqrt{\log(2m)}\sqrt{1+L\log B}\sqrt{L\log(2m)}
 +(1+L\log B)\sqrt L\right\}
 \lesssim\sqrt s L^{5/2}. \tag{R0}
\]
进一步把 C4 的半范数也改成随机码，第一项可改为 $\sqrt{1+L\log B}\sqrt{L\log(2m)}$。表述用以自然对数计的信息量。只需有限策略和有限列，亲本 C0 的紧致近似照旧。这里的“码”允许输出随机变量，不要求是对有限个单元的确定分区。

## R1　受似然比控制的随机链

对输入 $f$ 的任意固定分布 $\pi$ 和码 $C$，若有独立于 $f$ 的参考分布 $Q$ 使条件密度 $dP_{C|f}/dQ\le e^D$，称为费用 $D$。若一个码先发有限个确定选项，再令后续的 $Q$ 和编码器依已发选项而定，可把两段费用相加。确定选项至多 $e^d$ 个时取均匀参考，费用 $d$。依次发第 $n$ 层 $O(2^n)$ 费用的码，累积码记为 $C_n$，于是 $C_n$ 的费用为 $O(2^n)$。允许连续参考分布。

取 $f=f(g)$，编码器给定 $f$ 后与 $g$ 独立。令 $z_n=E[Z(F)|C_n]$，此处 $F$ 是原始随机策略，分布为 $\pi$。若能证明
\[
  \sum_n 2^{n/2}\mathbb E\|Z(F)-z_n\|_2\le T,\qquad
  \|\cdot\|_2=\ell_2(s)\text{ 的行平均范数},
\]
则原始单边宽度至多 $C\sqrt s(1+T)$。确实，相邻差 $u=z_n-z_{n-1}$ 是累积码的函数，逐行绝对值至多二。参考律下码与 $g$ 独立，条件次高斯尾概率至多 $e^{-t^2/2}$，即
$\Pr\{\langle g,u\rangle> t\sqrt s\|u\|_2\}\le e^{-t^2/2}$。换回联合律后只多 $e^{O(2^n)}$。故从 $C2^{n/2}$ 起积分所得无量纲超额期望为 $O(e^{-2^n})$，再用 $\|u\|_2\le2$，与 C1 的望远镜相同。以 $C_n$ 给定后两独立后验叶 $F,F'$ 的平均距离代替左边每项只放大上界。有限叶可在足够晚首次发送完整叶编号。零概率参考码处任取真实输出以定义解码器。

## R2　交叉评估只付胜者的条件互信息

记 $A_i=A_i(F)$ 为原问题第 $i$ 行的真实终态最优标签。考虑某层的某一步。$C$ 为已发全部代码，$Y$ 为本步随机输出。编码器给出各行各标签数 $X_{iu}(F,Y)$，并满足对每个固定 $f,i,u$ 及正概率已发码
\[
 E[\exp(c |X_{iu}(F,Y)|^2)\mid F=f,C]\le 3
\]
其中 $c>0$ 为绝对常数。若 $F,F'$ 在完整本层码（可含 $Y$ 后的其他码）下独立同后验，则
\[
 E|X_{i,A_i(F)}(F,Y)|^2\lesssim1,\quad
 E|X_{i,A_i(F')}(F,Y)|^2\lesssim 1+I(A_i;C_{\rm full}|C).
\]
第一项先固定叶。第二项用参考律把 $A_i(F')$ 换成在 $C$ 下独立抽取的终态标签，保留 $(F,C_{\rm full})$ 的原联合律。相对熵正好是 $I(A_i;C_{\rm full}|C)$，因完整码给定后 $F,F'$ 条件独立。用 $E_P V\le D(P\|Q)+\log E_Q e^V$ 即得。若本步之前和之后的连续码也一起放入 $C_{\rm full}$，用同一层的 $I(A_i;C_n|C_{n-1})$ 作上界即可。所有层累计
\[
 \sum_n\frac1s\sum_i I(A_i;C_n|C_{n-1})\le\log m .
 \tag{R1}
\]
同一层只使用常数次估计，本式只乘绝对常数。这个信息量涉及每行一次固定的最终胜者。

## R3　C5 重列

保持 C5 的 \(\epsilon_n,\varepsilon_n,\ell_n,\Omega_n\) 和重轻划分。重列的 $\varepsilon_n$、先验组合信息都在本步前发送。$\ell_n$ 已知，$N=\lfloor 2^n/\ell_n\rfloor$。$N\ge1$ 时，按目标子概率补零后抽 $N$ 次的原始有界列，发具体样本。相对于 C5 的共同提案，密度至多 $e^{N\ell_n}\le e^{2^n}$，所以此处无需挑选分离点网。以 $N$ 次列均值乘 $\varepsilon_n$ 估计各行各标签。将每个坐标的误差除以 $\varepsilon_n\sqrt{\ell_n/2^n}$ 得 $X_{iu}$，由有界性和 Hoeffding 满足 R2。$N=0$ 时取零估计，坐标绝对误差至多 $\varepsilon_n$，故同样成立。

同一完整码下两叶的估计相同，逐行比较极大值只用两端实际胜者。置 $J_n=s^{-1}\sum_i I(A_i;C_n|C_{n-1})$。R2 结合对 $(F,F',C_n)$ 的 Cauchy，局部误差对 R1 链和的贡献为
\[
 \begin{split}
  &\lesssim\sum_n E\!\left[\varepsilon_n\sqrt{\ell_n}
       \left(\frac1s\sum_i |X_{i,A_i(F')}(F,Y)|^2\right)^{1/2}
       \right] +\text{同叶及对称项}\\
  &\lesssim
       \left(\sum_n E \varepsilon_n\ell_n\right)^{1/2}
       \left(\sum_n E\varepsilon_n+\sum_n J_n\right)^{1/2}.
 \end{split}
\]
第二个括号需要带权版本。具体地，在 R2 中，$\varepsilon_n$ 已知且 $\le1$，对固定已发码的条件不等式乘 $\varepsilon_n$ 后再平均，常数项给 $E\varepsilon_n$，互信息项被 $J_n$ 控制。由于 $S=\sum_n E\varepsilon_n\lesssim1+L\log B$，且 $\sum\Omega_n\le2L mB$，Jensen 给
\[
 \sum_n E\varepsilon_n\ell_n
 \le S\log(2+2B\sum_n\Omega_n/S)\lesssim S L.
\]
故重列贡献 $\lesssim\sqrt{S L(S+\log m)}$。$B=1$ 时没有变化，直接删除。$B\ge2$ 时以 $1+L\log B$ 统一代 $S$ 即得 (R0) 中第二项。轻列普通 Sudakov 已无 $\sqrt{\log m}$，直接沿用。C4 沿用原式已得 R0。

## R4　C4 也可用随机码

已发粗编号、$T_n$ 等尺度后，小变化的待估向量 $g$（记号沿用 C3，与外层高斯符号区分）满足 $\|g\|_w\le T_n$。本步只发中带投影 $x$ 加标准高斯噪声 $\tau G$，$\tau=T_n2^{-n/2}$。参考律为 $\tau G$，真实未截断的对数密度比在该真实律下为
\[
 \frac{\|x\|_w^2}{2\tau^2}+\frac{\langle x,G\rangle_w}{\tau}.
\]
它的均值至多 $2^{n-1}$，方差至多 $2^n$。条件在密度比对数不超过 $4\cdot 2^n$ 的事件，概率至少 $1/2$，费用 $O(2^n)$。对每个坐标，误差除以 $\tau\sqrt{\sigma_{iu,n}}$ 后仍有绝对次高斯尾。零方差项取零。$X_{iu}$ 记未除去 $\sqrt{\sigma_{iu,n}}$ 的版本。由于 $\sigma_{iu,n}\le1$，有更精确的
\[
 E\exp(c X_{iu}^2)\le 1+C\sigma_{iu,n}
\]
由 $e^{\sigma t}\le1+\sigma(e^t-1)$ 即得。上式以本步前的所有代码为条件，$\sigma_{iu,n}$ 只依这些代码。

在 R2 中使用此指数矩，先条件于本步前代码，常数项改为 $C E[\sigma_{i,A_i,n}\mid C]$，交叉项至多再加条件互信息。利用 C6 和 (R1)，全部误差平方期望在行上平均、在尺度上求和，得到 $O(L\log(2m))$。再配上 $\sum_n E T_n^2\lesssim1+L\log B$，小变化贡献至多
\[
 C\sqrt{(1+L\log B)L\log(2m)}.
\]
不再需要发送 $\beta_n$ 的舍入编号。实际的粗编号、投影能量超鞅与原证一致。这里用随机码仅改进证明中的对数代价。

## R5　单端情形

在 [CSP-HILBERT.md](../X73/CSP-HILBERT.md) 的条件下可进一步得 $\sqrt s\,O((1+\log m)^{3/2})$。令 $L'=\lceil\log_2(2m)\rceil$，尺度 $n$ 的中间带取全部 $|j-n|\le L'$ 的直和，记 $x_n$ 为投影后的参数。半径 $T_n$ 向上二进制舍入 $\max(\|x_n\|,2^{-n})$，于是 $\sum_n T_n^2\lesssim L'$。固定胜者时中带堆叠方差 $\sigma_{iu,n}=\|\Pi_{\rm mid}v_{iu}\|^2$ 路径上满足 $\sum_n\sigma_{iu,n}\le2L'+1$。同时 R1 的互信息至多 $\log m$。故 R4 的高斯随机码贡献仅为 $O(L')$，即
\[
 \boxed{\mathbb E \sup_{\|f\|\le1}\sum_i g_i
       \max_u(c_{iu}+\langle v_{iu},f\rangle)\lesssim\sqrt s\log(2m).}
 \tag{R2}
\]
这里还需核对头尾使用何种半径。对 $j<n-L'$，用原单端稿的 $t_j$ 上舍半径、精度 $t_j2^{-(n-j)}$ 编码。费用 $\sum_{j<n-L'}O(2^j(1+n-j)+\log(j+2))=O(2^n)$。在 $K$ 中的误差乘 $2^{n/2}$，再对 $n$ 求和，至多 $C2^{-L'/2}\sum_j t_j\sqrt{D_j}\lesssim1$。对 $j>n+L'$ 直接丢弃，几何求和给同一界。加上中带一个半径编号，费用仍为 $O(2^n)$。因此 (R2) 比只做合带的 $\log^{3/2}m$ 再省平方根。若只合并原 C4 的确定性半范数网，确可得 $\log^{3/2}m$，起始少数层用固定代表点。

## R6　尚未闭合处

R3 的 $S=\sum_n E\varepsilon_n$ 含滑动窗口重复的 $L$ 因子，$\ell_n$ 含按重列共同提案找稀疏地址的代价。直接把提案改为归一化后验 $p_a$ 仍要支付 $\log(1/\varepsilon_n)$。若想合并大小变化，可从 $p_b$ 本身抽完整列，似然比的平均只付 $K_n$。此时对中带投影 $R=(P_b^w-P_a^w)v_{iu}$ 的真实方差可能大于一，条件于 $p_a$ 的均值却至多 $2\sigma_{iu,n}$。对未投影的原始列直接抽样保持绝对上界一，但不再有 C6 的跨尺度方差和。需要一个统一的响应估计，在两种估计中自适应取用，同时使交叉胜者的误差受 R1 和 C6 控制。
