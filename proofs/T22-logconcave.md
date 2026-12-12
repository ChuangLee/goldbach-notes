草稿，待独立审稿

# T22 · 反射系数在哪些层继承 Newton 不等式

新推论标 [猜想]（按章程待独立审稿，以下给出证明）。[已知定理+出处] 标记可直接调用的输入。取偶数 $N$，$X=\pi(N-2)$，$L=\log N$，$H=\log L$，$u=L/\log z$。记
$$
 Q=\{q\le z:q\text{ 素},\ q\nmid N\},\quad g_q=1/(q-1),\quad
 h_q=g_q/(1-g_q)=1/(q-2),\quad \lambda=\sum_{q\in Q}h_q .
$$
$Q$ 中没有 2。对 $E\subset Q$ 记 $V_E=\prod_E(1-g_q)$，$V=V_Q$，$h(d),g(d)$ 分别是平方自由 $d$ 上对应的乘积。真实系数 $c_j$ 数满足 $\omega_z(N-p)=j$ 的素数 $p\le N-2$。全部素因子均按不同素数计。局部模型有系数
$$
 P_j=[y^j]\prod_{q\in Q}(1-g_q+g_qy)=V e_j((h_q)_{q\in Q}).
$$

## 1　核对支撑和秩的字典

[已证伪] 令 $d_S=\prod_{q\in S}q$，$A_d=\#\{p\le N-2:p\text{ 素},\ d\mid N-p\}$。实际支撑是各样本素因子集合的幂集之并，故向下封闭，且包含于 $d_S\le N-2$ 的对数背包。包含可以严格。取 $N=146,z=13$，限制到 $5,7,11,13$。以下给出了全部两点面，表内为 $A_{qr}$。

| $q\backslash r$ | 7 | 11 | 13 |
|---|---:|---:|---:|
| 5 | 1 | 0 | 0 |
| 7 | | 0 | 0 |
| 11 | | | 1 |

核算只须对 $jqr\le144$ 测 $146-jqr$ 的素性。$35\mid105=146-41$，$143=146-3$。例如 $55\le144$ 的两个候选余数为 91、36。于是两条不相交的边都是面，四条交叉边都是非面。若为标量阈值复形，两条面加权和至多两个阈值，同一四点改配成两条非面又严格超过两个阈值，矛盾。若为任一排序的 shifted 复形，把不含最小顶点的那条边的一个端点移到最小顶点，便应有交叉边，矛盾。取独立集 $\{5\}$ 与 $\{11,13\}$ 也直接违反拟阵增广。三种性质对顶点限制都保留。这说明实际支撑通常只能认作复形。有些 $N,z$ 确实给拟阵，例如地集至多一个点时。

[已证伪] $r(S)=\log(A_1/A_{d_S})$ 在正支撑上也没有统一的模性方向。$N=26,z=7$ 有九个样本，$A_3=5,A_5=1,A_7=2,A_{15}=A_{21}=1$。对两个单点，联合加交集减去两单点的秩差为 $\log(A_iA_j/(A_1A_{ij}))$，分别是 $\log(5/9)<0$ 与 $\log(10/9)>0$。在两个面皆可行而并集不可行处，若约定 $r=+\infty$，该**一对**的超模不等式成立，次模不等式失败。人工函数“背包内取一个模函数、背包外取 $+\infty$”确实满足扩值超模不等式，因为任一不可行集的超集仍不可行。它和实际有限秩值有别。对 $d\le N^{1/2-\epsilon}$ 且 $(d,N)=1$，下文 (3) 才给一致的 $r(d)=\log\varphi(d)+o_\epsilon(1)$。

**阈值复形的带权面数。** [已证伪] 即使所有顶点的计数权均为 1，阈值复形的 $f$-向量也未必对数凹。取 3 个造价 1 的顶点与 7 个造价 3 的顶点，预算为 3。按面大小从 0 开始，面数为 $(1,10,3,1)$。$3^2<10\cdot1$。按造价升序它已经是 shifted。计数权取顶点权之积或取任意正面权，都包含这个单位权反例。故在这些一般性下没有这样的定理，代数移位保留面数也不能提供所求不等式。附加拟阵公理后，[已知定理+出处] Brändén–Huh 定理 4.14 的 Lorentzian 齐次独立集多项式给超对数凹，正顶点权可用正变量缩放后等置得到。AHK 引理 9.6 处理的是拟阵 Chow 环内的交数。两种计数可从各自的求和条件辨认。$c_j$ 数**恰好**有 $j$ 个因子的样本。倍数质量按面大小求和得到的是阶乘矩 $\sum_m\binom{\omega_Q(m)}j$（按样本计重）。[Klivans，shifted 复形的定义](https://arxiv.org/abs/math/0703114) · [Brändén–Huh，例 2.26、定理 4.14](https://arxiv.org/abs/1902.03719) · [AHK，命题 9.5 与引理 9.6](https://arxiv.org/abs/1511.02888)

<a id="newton"></a>

## 2　判号的共同步骤

[猜想] 设 $b_j$ 是 $m$ 个正一次因子 $\prod_{i=1}^m(1+t_i y)$ 的系数，$1\le k<m$。则
$$
 \frac{b_k^2}{b_{k-1}b_{k+1}}\ge
 \frac{k+1}{k}\frac{m-k+1}{m-k}.                                  \tag{1}
$$
同乘正数不变。若真实三项分别为模型的 $1+\epsilon_j$ 倍，$|\epsilon_j|\le1/(20(k+1))$，其曲率仍严格为正。

**证明。** 取乘积的 $(k-1)$ 阶导数 $G$，次数 $n=m-k+1$。反复用 Rolle（重根按重数）知 $G$ 的根均为负。以 $v_i$ 表示这些根的绝对值的倒数，则 $G'/G=\sum v_i$、$G''/G=(\sum v_i)^2-\sum v_i^2$，均在 0 处取值。Cauchy–Schwarz 给 $\sum v_i^2\ge(\sum v_i)^2/n$。代回 $G^{(j)}(0)=(k-1+j)!\,b_{k-1+j}$ 得 (1)。若三项的最大相对误差为 $e<1/2$，曲率损失至多 $2\log((1+e)/(1-e))\le 6e$，而 $\log(1+1/k)\ge1/(k+1)$。证毕。

## 3　算术输入与三个一致范围

[猜想，证明草稿] 下列三个范围取并集。对每条均是**每个充分大的偶数**，无平均、无例外集。只在正三连项上使用 $\kappa_k$。在模型内部的三项，证明确实给出正性。

* **模数预算。** 固定 $0<\delta<1/2$。记 $B_j$ 为 $Q$ 的至多 $j$ 个素数能组成的最大乘积，空积为 1。存在绝对常数 $C$ 及 $N_0(\delta)$，对所有 $N\ge N_0(\delta),\,2\le z\le N$ 及整数 $k\ge1$，若
  $s=((1/2-\delta)L-\log B_{k+1})/\log z\ge6$ 且 $s\log s\ge C\log(k+2)$，则 $\kappa_k>0$。易读的充分条件是把 $s$ 换成 $(1/2-\delta)u-(k+1)$。特别对每个 $0<\eta<1/2$，$z\le(1/2-\eta)\log N$ 时**全部**正三连项成立。
* **随层数增长的窗口。** 对每个固定 $A>0$，存在 $C_A,U_A,N_A$，对所有 $N\ge N_A$、$2\le z\le N$，若
  $$
    1\le k\le A\lambda,\qquad u\ge U_A,\qquad
    u\log u\ge C_A\log(k+2),                                      \tag{2}
  $$
  则 $\kappa_k>0$。这里 $\lambda$ 自动扣除 $N$ 的局部因子。比如 $\log\log z\asymp H$ 时 $\lambda=\log\log z+O(\log(H+2))$，可覆盖 $k\asymp H$，所需 $u$ 可取足够大常数倍的 $\log H/\log\log H$。
* **固定幂次的判据。** 固定 $u>4$ 和整数 $k\ge1$，$z=N^{1/u}$。若 $(1+1/k)f(u/2)^2>F_{\rm lin}(u/2)^2$，则对所有 $N\ge N_0(u,k)$ 有 $\kappa_k>0$。$f,F_{\rm lin}$ 为标准一维线性筛函数。例如 $u=8$ 可同时取 $1\le k\le11$。本页没有确定有效区域的最优边界，特别在 $u=1$ 没有逐点曲率结论。

**输入。** [已知定理+出处] 在题许 Dirichlet GRH 下，对 $(d,N)=1,d\le N$ 有
$$
 A_d=Xg(d)+O(\sqrt N L^2),\quad g(d)=1/\varphi(d)
 \quad(d\text{ 平方自由}).                                         \tag{3}
$$
这是 GRH 等差数列素数定理的宽松形式，主项从 $\operatorname{Li}(N-2)$ 换为 $X$ 的误差可吸收。若 $q\mid N$ 同时 $q\mid N-p$ 则 $p=q$。因此先只数 $Q$ 中的素因子，每层计数与 $c_j$ 相差至多 $\omega(N)\le L/\log2$，所有真实样本最多比 $|Q|$ 多一个因子。[Ernvall-Hytönen–Palojärvi，等差数列上的 GRH 估计](https://arxiv.org/abs/2003.01925)

[已知定理+出处] 用筛法基本引理的一维形式。在水平 $D$、筛至 $z$、$\sigma=\log D/\log z\ge6$，上下 $\beta$-筛权（可取 $\beta=5$）绝对值至多 1，模型主项均为 $V_E(1+O(\sigma^{-\sigma/2}))$，适用于任一 $E\subset Q$。完整线性筛在固定 $\sigma>2$ 时给 $V_E(f(\sigma)-o(1))$ 与 $V_E(F_{\rm lin}(\sigma)+o(1))$。这里筛至实数 $z$ 均含等号。写成惯用的 $q<z'$ 时令 $z'\downarrow z$ 从右取极限即可。所需维数常数统一，因为在 $2\le w\le z$ 上
$$
 \prod_{w\le q\le z,\,q\in E}(1-g_q)^{-1}
 \le(\log z/\log w)(1+O(1/\log w)).
$$
补齐奇素数、与 Mertens 乘积比较即可，两者逐素之比 $1+O(q^{-2})$。特别有 $V_E\gg1/L$。下文也用 $\sum_{q\le z}(\log q)/q\ll\log z$。均为经典 Mertens 估计。[Friedlander–Iwaniec，Opera de Cribro，引理 6.11、第 11 章](https://www.ams.org/books/coll/057/) · [筛权与两条余项的明文陈述，§2.1 定理 2.1、2.2](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/superscars-for-arithmetic-point-scatters-ii/3CCB969E058792C1803466AE0EF29136) · [Iwaniec，Rosser's sieve](https://doi.org/10.4064/aa-36-2-171-202)

把 $d$ 的各因子规定为“出现”，把与 $d$ 互素的 $E\subset Q$ 规定为“避开”。对满足 $d\mid N-p$ 的子序列施用这些筛权，$e$ 阶倍数和就是 $A_{de}$。若 $dD\le N^{1/2-\delta}$，每侧余项绝对值 $\ll D\sqrt N L^2$，相对于 $Xg(d)V_E$ 为 $O(N^{-\delta}L^4)$，因为 $X\gg N/L,\,g(d)\ge1/d$。于是当 $\sigma\ge6$，每个这样规定的事件，其概率（除以 $X$）相对于 $g(d)V_E$ 的误差为
$$
 O(\sigma^{-\sigma/2}+N^{-\delta}L^4).                             \tag{4}
$$
这对任何指定的 $d,E$ 一致。以下求和时用主项加权，毋须再除以一个极小的层概率。

**第一个范围的证明。** 对 $j=k-1,k,k+1$，枚举 $Q$ 的 $j$ 元子集，其积为 $d$，并避开 $Q$ 中其余的素数。这些事件互斥。取 $D=N^{1/2-\delta}/d$，故 $\sigma\ge s$，(4) 的模型质量之和为 $P_j$。若 $j\le |Q|$，任选其中一个图样即给 $XP_j\gg N/(L^2B_{k+1})$，所以加回 $\omega(N)$ 个例外后的相对误差也可吸收。只需考虑 $k\le L/\log 2$，因每个不同素因子至少为 2。取 $C$ 充分大，(4) 的两项之和小于 $1/(20(k+1))$，用 (1) 即得模型内部的结论。若 $k=|Q|\ge1$，则 $c_{k+1}\le\omega(N)$，$c_{k-1}\le X$，而 $c_k\gg N/(L^2B_{k+1})$，其平方比 $X\omega(N)$ 大至少 $N^{2\delta}/O(L^5)$。更高的中心没有正三连项。最后，素数定理给 $\log B_{k+1}\le\sum_{q\le z}\log q\le(1/2-\eta/2)L$ 对所述全部小 $z$ 成立。取 $\delta<\eta/2$，则 $s\gg_\eta L/\log L$。证毕。

## 4　用正权控制超预算的因子图样，证明 (2)

以下所有常数可依赖 $A$。设 $u\ge U_A\ge 64$。当 $k$ 小于一个只依赖 $A$ 的常数时，增大 $U_A$，第一个范围（例如 $\delta=1/8$）已适用。以下设 $k\ge k_A$ 足够大。把 $Q$ 在 $w=z^{1/(k+1)}$ 处分成 $S=\{q\le w\}$ 和 $T=Q\setminus S$（均限于 $Q$）。在 $j\le k+1$ 层，小因子图样的积 $a$ 总不超过 $z$。写 $E_i=e_i((h_q)_{q\in S})$。

1. **层间的代价。** Mertens 给 $\sum_T h_q\le\log(k+1)+O(1)$。$w<2$ 时由 $\log z<(k+1)\log2$ 同样成立。任意至多 $k+1$ 个 $h_q$ 之和又是 $O(\log(k+2))$，因为按大小递减的第 $i$ 项至多 $1/i$。由 $k\le A\lambda$，从 $S$ 删除任意 $i\le k$ 个顶点后的总权至少为 $k/(2A)$。逐个增广 $i$ 元集并计数 $(i+1)$ 次，得 $(i+1)E_{i+1}\ge E_i k/(2A)$。所以 $E_j>0$ 且 $E_i/E_j\le B^{j-i}$ 对 $0\le i\le j\le k+1$ 成立，可取 $B=4(1+A)$。特别，$P_j\ge V_S V_T E_j$，且 $1/V_T\ll(k+2)^{C}$，后式由 $-\log(1-g_q)\le h_q$ 得到。

2. **小积的准确质量。** 固定 $j\in\{k-1,k,k+1\}$。写每个恰好 $j$ 因子的图样为 $a b$，分别由 $S,T$ 组成。若 $b\le N^{1/8}$，则 $ab\le zN^{1/8}$。在 (4) 取 $D=N^{1/8}$ 和 $\delta=1/8$，把其余的 $Q$ 全部筛掉，可见这些图样的总真实质量与总模型质量之差至多
   $$
     XP_j\,O((u/8)^{-u/16}+ N^{-1/8}L^4).                       \tag{5}
   $$
   每个图样的 $\sigma=u/8$，这里 $|Q|$ 可以增长。

3. **真实样本中的大积。** 取 $K=2B$，$\alpha=(\log u)/(17\log z)$。若 $b>N^{1/8}$ 且 $b$ 确实整除某个 $N-p$，则 $b\le N$。顺次把 $b$ 的素因子放进一组，每到积 $\ge N^{1/16}$ 就封组。每组积至多 $N^{1/16}z\le N^{1/8}$，至多有 16 个封好的组及一个末组。令 $r=\omega(b)$。把 $\log K$ 乘以各组大小再加 $\alpha$ 乘以各组对数积，至少一组不小于总分的 $1/17$。故有 $t\mid b,\ t\le N^{1/8}$ 满足
   $$
     K^{17\omega(t)}t^{17\alpha}\ \ge\ K^r N^{\alpha/8}.          \tag{6}
   $$
   对给定小图样 $a$，$i=\omega(a)$，这类 $j$ 层样本的数目至多为
   $$
    K^{-(j-i)}N^{-\alpha/8}\!
    \sum_{\substack{t\mid\prod_{q\in T}q\\ t\le N^{1/8}}}
       K^{17\omega(t)}t^{17\alpha}
       \#\{p:at\mid N-p,\ (N-p,\prod_{q\in S,\ q\nmid a}q)=1\}.
   $$
   这是通过 (6) 逐样本得到的正权上界。内部只筛 $S$ 的余素，取 (4) 的 $D=N^{1/8}$（仍可用上端 $z$），内部计数 $\ll X V_S h(a) g(t)$。所有 $t$ 的权非负，可以把和扩成乘积。由凸性 $q^{17\alpha}\le1+(u-1)\log q/\log z$。Mertens 给
   $$
     \prod_{q\in T}(1+K^{17}q^{17\alpha} g_q)
          \le\exp\{C_A(\log(k+2)+u)\}.                             \tag{7}
   $$
   对 $a$ 求和，用 $\sum_{i\le j}K^{-(j-i)}E_i\le2E_j$ 和第 1 步的 $P_j$ 下界，真实大积总数除以 $XP_j$ 至多为
   $$
      O_A\!\left(\exp\{-u\log u/136+C_A(u+\log(k+2))\}\right).     \tag{8}
   $$

4. **模型中的大积。** 模型允许 $b>N$，单独处理。给定 $a$ 后，对所有 $\omega(b)=r=j-i,\ b>N^{1/8}$，在 $\prod_{q\mid b}h_q$ 上乘 $K^{\omega(b)-r}(b/N^{1/8})^\alpha\ge1$。对 $b$ 扩和所得 Euler 乘积至多 $\exp\{C_A(\log(k+2)+u)\}$，证明同 (7)，用 $h_q\ll1/q$、$q^\alpha\le q^{17\alpha}$。再对 $a$ 求和，连同 $V_S V_T$ 得到同一相对尾界 (8)。

(5) 与两种尾界给出三层各自相对于 $P_j$ 的误差。取 $U_A$ 大到 $C_Au\le u\log u/544$，再把 (2) 中的常数取得充分大，使这些误差之和至多 $1/(40(k+1))$（亦吸收绝对常数）。其中 $k\ll_A H$ 来自 Mertens。加回例外素数时，任取一种正的 $S$-图样即可得 $XP_j\gg N/(L^2z)$，所以误差仍在 (1) 的容许量内。应用 (1) 即证 (2)。$\lambda$ 的简式也由相同的倒数和得到。$q\mid N$ 且 $q\le L^2$ 的倒数和为 $O(\log(H+2))$，其余至多 $O(L/L^2)$。$h_q-1/q=O(1/q^2)$（对奇素数），由 Mertens 得所述估计。证毕。

## 5　固定 $u$ 的判据及 $u=8$ 的可核算值

固定 $u>4$ 和 $j\ge0$。在 $w=N^{1/\sqrt H}$ 处分出 $S$ 与 $T$，充分大时 $w<z=N^{1/u}$。任何 $j$ 元小图样 $a$ 都有 $a\le N^{j/\sqrt H}=N^{o(1)}$。取筛水平 $D_a=\sqrt N/(a L^{10})$，把 $Q$ 中其余的素数全部筛去。由 (3)，除以 $Xg(a)V_{Q\setminus a}$ 后的余项为 $O(L^{-6})$（$Q\setminus a$ 指剔除 $a$ 的素因子）。筛参数 $\log D_a/\log z=u/2+o(1)$ 对全部这类 $a$ 一致。线性筛函数连续，因此所有**只含** $j$ 个小因子、无 $T$ 因子的样本之和在
$$
 XV e_j(h_S)\,[f(u/2)-o(1),\ F_{\rm lin}(u/2)+o(1)] .
$$

若含 $T$ 中的素因子，在第 $j$ 层最多有 $j-1$ 个小因子。只筛至 $w$、取同样的 $D_a$，这时筛参数趋于无穷。基本引理把这些样本数上界为 $O_j(XV_S\sum_{i<j}e_i(h_S))$。$j=0$ 时没有漏项。Mertens 的乘积界给 $V_S/V\ll_u\sqrt H$，且 $\lambda\sim H,\ \sum_{q\in T}h_q=O_u(\log H)$。固定 $j$ 时，因为 $\sum_{q\in S}h_q\sim\lambda$，将该和的 $j$ 次幂展开便得 $e_j(h_S)\sim\lambda^j/j!$。这里重复一个素数的有序项对 $j\ge2$ 的贡献至多 $\binom j2 (\sum h_q^2)(\sum h_q)^{j-2}$，而 $\sum h_q^2=O(1)$。故含 $T$ 因子的上界为 $O_{j,u}(XV H^{j-1/2})$，加回 $\omega(N)$ 也可忽略。总结为
$$
 f(u/2)-o(1)\le \frac{c_j}{XV\lambda^j/j!}
                    \le F_{\rm lin}(u/2)+o(1).                    \tag{9}
$$
在 $j=k-1,k,k+1$ 用 (9)，得比值下极限至少 $(1+1/k)(f/F_{\rm lin})^2$，严格大于 1 即证。这个证明没有假定单个粗筛计数在固定 $u$ 有渐近等号。

[已知定理+出处] 标准归一化 $sF_{\rm lin}(s)=2e^\gamma$（$1\le s\le3$），$sf(s)=2e^\gamma\log(s-1)$（$2\le s\le4$），以及 $(sF_{\rm lin}(s))'=f(s-1)$（$s>3$）给
$$
 F_{\rm lin}(4)/f(4)=
 \frac{1+\int_0^1\log(1+x)/(2+x)\,dx}{\log3}.
$$
给一个可用有理数重算的上界。被积函数凹，因为把二阶导数乘以 $(2+x)^3$ 得
$-(2+x)^2/(1+x)^2-2(2+x)/(1+x)+2\log(1+x)<0$。故 16 等分中点和是积分的上界。在 $x_i=(2i+1)/32,\ i=0,\ldots,15$ 以 $v=x_i/(2+x_i)$ 计算，其有理上界
$$
 \frac1{16}\sum_{i=0}^{15}\frac{2}{2+x_i}
 \left(\sum_{j=0}^6\frac{v^{2j+1}}{2j+1}
              +\frac{v^{15}}{15(1-v^2)}\right)<0.14730
$$
来自 $\log(1+x)=2\operatorname{arctanh}v$。同一展开在 $v=1/2$ 保留 $j=0,\ldots,8$ 给 $\log3>1.09861$。因此比值的平方小于 $(1.14730/1.09861)^2<12/11$，一次覆盖 $k=1,\ldots,11$。对 $u=4,3,2,1.5,1$，此判据用不到正的下筛函数。它界定的是本证法。[Iwaniec，On the error term in the linear sieve](https://matwbn.icm.edu.pl/ksiazki/aa/aa19/aa1911.pdf)
