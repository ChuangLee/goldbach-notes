# T10 的两项推导

本工程证明草稿，待独立审稿。P、B7 是两个独立的条件命题。以下按工程章程使用 RH 与 Dirichlet GRH。只有 P 的素数进展估计和 B7 的幂次版本需要 Dirichlet GRH。这两个推导都不调用反射 CK。

## P　循环置换迹的短除数部分

设 $N$ 为偶数，$3\nmid N$，$L=\log N$，$0\le y<N$。Dirichlet 卷积记作 $*$，令 $b=\mu*\mu$，$\psi(y;m,N)=\sum_{n\le y,\ n\equiv N\bmod m}\Lambda(n)$。定义

$$
T_{\le D}(y)=\sum_{\substack{d\le D\\3\nmid d}} b(d)
\big(\psi(y;d,N)-\psi(y;9d,N)\big).
$$

**命题 P（草稿）。** $D=\lfloor N^{2/5}\rfloor$ 时，对每个 $\epsilon>0$，
$\max_{0\le y<N}|T_{\le D}(y)|\ll_\epsilon N^{9/10+\epsilon}$。

**逐项恒等式。** $b(1)=1$，$b(p)=-2$，$b(p^2)=1$，更高次幂取零，且 $b$ 乘性。$1*b=\mu$。令 $v=N-n$，$\kappa=v/3^{v_3(v)}$。于是
$$
\sum_{3\nmid d} b(d)\big({\bf1}_{d\mid v}-{\bf1}_{9d\mid v}\big)
={\bf1}_{9\nmid v}\sum_{d\mid\kappa} b(d)
=(1-2{\bf1}_{3\mid v})\mu(v).
$$
当 $9\mid v$，最后一项为零。乘 $\Lambda(n)$ 后求和，$T_{\le N-1}(y)=-2\Delta_3(y)$。这里的每个指示都是 $m$ 点循环置换的归一化固定点迹，构造见主笔记。

**普通进展。** 对 $(d,3N)=1$，模 $d,9d$ 的主项之差为 $5y/(6\varphi(d))$。Dirichlet GRH 的进展显式公式给每对模数的误差 $O(\sqrt N\log^2(2N))$，对 $d\le D$ 和 $0\le y<N$ 一致，小 $y$ 也可直接用平凡界。对 $3\nmid d$ 但 $(d,N)>1$，两条进展中的每个有权 $n$ 必为整除 $(d,N)$ 的同一个素数的幂，若此公因子含两个素数则全空，每条的质量至多 $\log N$。由 $|b(d)|\le\tau(d)$ 得
$$
T_{\le D}(y)=\frac{5y}{6}\sum_{\substack{d\le D\\(d,3N)=1}}\frac{b(d)}{\varphi(d)}
+O\big(D\log(2D)\sqrt N\log^2(2N)\big).
$$
主项必须合并，单独对各主项取绝对值会损失所需的消去。[Ernvall-Hytönen–Palojärvi，进展显式公式](https://arxiv.org/abs/2003.01925)

**移动的互素条件。** 记 $M=3N$，$c_M(d)={\bf1}_{(d,M)=1}b(d)d/\varphi(d)$，$M_0(x)=\sum_{k\le x}\mu(k)$。RH 给 $M_0(x)\ll_\eta x^{1/2+\eta}$。对 $b$ 的双和作双曲线分拆，得
$$
\sum_{d\le x} b(d)=2\sum_{m\le\sqrt x}\mu(m)M_0(x/m)-M_0(\lfloor\sqrt x\rfloor)^2
\ll_\eta x^{3/4+\eta}\quad(0<\eta<1/4).
$$
在 $\Re s>1$ 写 $\sum c_M(d)d^{-s}=\zeta(s)^{-2}H_M(s)$。令 $z=p^{-s}$、$w_p=p/(p-1)$。$H_M$ 的局部因子为
$$
\begin{cases}
(1-2w_pz+w_pz^2)/(1-z)^2,&p\nmid M,\\
(1-z)^{-2},&p\mid M.
\end{cases}
$$
第一式在 $z^j$（$j\ge1$）的系数是 $-(j+1)/(p-1)$。所以对任一固定 $\sigma>0$，其非恒定项的绝对 Dirichlet 质量为 $O_\sigma(p^{-1-\sigma})$。第二式的绝对质量是 $(1-p^{-\sigma})^{-2}$，对充分大 $p$ 至多 $p^\eta$。故 $H_M(s)=\sum h_M(d)d^{-s}$ 满足 $\sum|h_M(d)|d^{-\sigma}\ll_{\sigma,\eta}M^\eta$。用 $c_M=b*h_M$ 和上式，有
$$
C_M(x)=\sum_{d\le x}c_M(d)\ll_\eta M^\eta x^{3/4+\eta}.
$$
固定 $M$ 时分部求和允许令 $s\downarrow1$。$H_M(1)$ 有限且 $\zeta(s)^{-2}\to0$，从而 $\sum_{d\ge1}c_M(d)/d=0$。再用同一个带 $M$ 一致性的界估计 $D$ 以后的尾部，
$$
\left|\sum_{d\le D}\frac{c_M(d)}{d}\right|
\ll_\eta M^\eta D^{-1/4+\eta}.
$$
代回并取足够小的 $\eta=\eta(\epsilon)$ 即得 P。P 处理到普通除数 $N^{2/5}$，长除数仍可与短除数在有限样本中强烈抵消。

## B7　单条等差数列上的线性状态维数

给定固定互素整数 $1\le a\le h$，$h\ge1$。取 $s_j=\mu(a+hj)$ 或 $s_j=\lambda(a+hj)$。允许维数、矩阵和初始向量全依赖 $m,a,h,N$。对 $0\le j\le2m-2$，设 $g_j=\ell(T^j x)$，其中 $T$ 为一个 $r$ 维复线性算子，$\ell$ 为线性泛函。固定 $T$ 的迹 $g_j=\operatorname{Tr}(B T^j)$ 也在以下结论内。对每个 $m$ 可以重新选择整套表示。

**命题 B7（草稿）。** 若 $\sum_{j=0}^{2m-2}|g_j-s_j|^2=o(m)$，则无条件地对每个固定 $A>0$ 有 $r\gg_{a,h,A}(\log m)^A$。在 Dirichlet GRH 下，对每个 $\epsilon>0$ 有 $r\gg_{a,h,\epsilon}m^{1/2-\epsilon}$。特别包括逐项精确读出。

**解析输入。** 记 $e(t)=e^{2\pi it}$。Davenport 给出 $\sup_\alpha|\sum_{n\le x}\mu(n)e(n\alpha)|\ll_A x/(\log(2x))^A$。Baker–Harman 在 Dirichlet GRH 下给 $\ll_\eta x^{3/4+\eta}$。限制到 $n\equiv a\bmod h$ 只须用 $h$ 个加性特征平均，$e(j\theta)=e(-a\theta/h)e(n\theta/h)$。对 $\lambda$ 使用 $\lambda(n)=\sum_{d^2\mid n}\mu(n/d^2)$。幂次界中 $\sum d^{-3/2-2\eta}$ 收敛。对数界中用 $d\le x^{1/4}$ 与 $d>x^{1/4}$ 分拆，后段平凡界 $O(x^{3/4})$，前段每个内和的长度至少 $\sqrt x$。故对 $S(\theta)=\sum_{j=0}^{2m-2}s_j e(j\theta)$，亦有同样的界，以 $m$ 代 $x$，常数依赖 $a,h$。[Davenport 原文](https://doi.org/10.1093/qmath/os-8.1.313) · [Baker–Harman 原文](https://doi.org/10.1112/jlms/s2-43.2.193)

**矩阵能量。** 取 $H=(s_{i+j})_{0\le i,j<m}$、$G=(g_{i+j})$。$G$ 的秩至多 $r$，因行、列分别由 $\ell T^i$ 和 $T^jx$ 给出。迹版本由 Cayley–Hamilton 给出阶至多 $r$ 的同一线性递推。逆序读取有限段只需同时倒转行列。把两个单位向量的三角多项式与 $S$ 配对，由 Parseval 和 Cauchy–Schwarz 得 $\|H\|_{\rm op}\le\|S\|_\infty$。这是上界，包括格点之间的所有实频率。

$\lambda$ 情形 $\|H\|_F^2=m^2$。$\mu$ 情形在 $m/2\le i+j\le 3m/2-2$ 上每一项有 $\gg m$ 个原像，且这段上 $\mu^2(a+hj)$ 的均值趋于 $c_h=\prod_{p\nmid h}(1-p^{-2})>0$。后式从 $\mu^2(n)=\sum_{d^2\mid n}\mu(d)$ 直接得到，每个 $(d,h)=1$ 的计数为区间长度除 $d^2$ 加 $O(1)$，取 $d\le\sqrt{O_h(m)}$ 即可。所以 $\|H\|_F^2\gg_h m^2$。另一方面，$\|G-H\|_F^2\le m\sum |s_j-g_j|^2=o(m^2)$。

设 $P$ 为到 $G$ 的列空间的正交投影，则
$$
r\|H\|_{\rm op}^2\ \ge\ \|PH\|_F^2
=\|H\|_F^2-\|(1-P)H\|_F^2
\ \ge\ \|H\|_F^2-\|H-G\|_F^2\gg_h m^2.
$$
代入两个一致指数和界，按需缩小 $\eta$、增大 Davenport 的对数指数即得。

**在本列中的位置。** 在 $v_3(N-n)=0$ 支取 $h=18$，$N\equiv1\pmod3$ 取 $a=5$，$N\equiv2\pmod3$ 取 $a=1$。这使 $n=N-a-18j$ 为奇数且 $3\nmid n$。可取 $m\asymp N$（例如 $m=\lfloor N/40\rfloor$），全段在 $1\le n<N$ 内。对沿 $n\mapsto n+9$ 用一个线性推进的对象，两步给 $T^2$，逆序的秩界相同。这里只要求在一条整列读余因子，完全不需要第二个反射目标。若只在 $\Lambda(n)\ne0$ 的稀疏位置规定输出，或只规定乘权后前缀的误差，上述 Frobenius 范数下界不能用于误差矩阵。非线性读出、逐步变化的转移矩阵、带外部输入的算法和高维低成本谱抵消也在 B7 的结论之外。

**频率系数的版本。** 若 $g_j=\int e(j\theta)\,d\nu_m(\theta)$，同样的均方误差使 $|\sum s_j\overline{g_j}|\gg_h m$，而右边至多 $\|S\|_\infty\|\nu_m\|_{\rm TV}$。因此在 GRH 下频率系数总变差至少为 $\gg_\epsilon m^{1/4-\epsilon}$，无条件地超过每个固定对数幂（渐近意义）。这个费用本身仍可小于 T8 对单个模数容许的费用。秩、系数质量、各原子实际的素数和界须分别核算。

## H　固定 Hecke 模中的平方倍数回返

**命题 H（草稿）。** 取有限环 $R$（例如 $\mathbb Z/2^k$），一个有限的 $R$-模 $V$，其元素有 $R$ 值的 Fourier 系数，且 $T(\ell^2)$ 保持 $V$。设在 $\ell^2\mid m$ 时标准 Hecke 公式为
$$
a_{T(\ell^2)f}(m)=a_f(\ell^2m)+c\,a_f(m/\ell^2),\qquad c\in R^\times .
$$
对固定正整数 $s$，存在 $J>0$ 使 $a_f(s\ell^{2J})=a_f(s)$ 同时对所有 $f\in V$ 成立，还可取 $J$ 为任一给定正整数的倍数。

事实上在 $V^\vee$ 中置 $v_j(f)=a_f(s\ell^{2j})$。对 $j\ge1$ 有 $v_{j+1}=v_j\circ T(\ell^2)-c v_{j-1}$。$(v_{j-1},v_j)\mapsto(v_j,v_{j+1})$ 是有限集的双射，逆向由 $c^{-1}$ 给出。初始对 $(v_0,v_1)$ 必回返，返回时间的任意倍数都可以。整个论证不需要 $T(\ell^2)$ 本身可逆。

例如固定标量权 $k+1/2$（$k\ge1$）、级与特征 $\chi$，在奇好素数 $\ell$ 上，标准公式的中间 Kronecker 项在 $\ell\mid m$ 时为零，$c=\chi(\ell)^2\ell^{2k-1}$ 是模 $2^b$ 的单位。可取在系数数域整数环上的 Hecke 稳定整格再模 $2^b$。固定空间中整系数的格可由有限个 Fourier 系数嵌入有限秩自由模，故其模 $2^b$ 有限。对不同特征或权的有限族可分别取返回时间的公倍数。取 $s$ 为好素数且 $s\ne\ell$，再令 $\ell^{2J}\equiv1\pmod M$（选 $\ell\nmid M$）。素数 $s$ 与含平方因子合数 $s\ell^{2J}$ 的所有这些系数及固定模 $M$ 的整数坐标完全相同。这排除了用这类有限套系数同余在**全部整数**上判素或逐项读 $\mu$。另给平方自由掩码时，这对输入会被区分。结论不涵盖一般 mock 形式、任意随 $s$ 变的 Hecke 模或取系数的仿射重编号。[Shimura 的半整权 Hecke 算子](https://doi.org/10.2307/1970831) · [Hurwitz 系数的平方指标递推](https://arxiv.org/pdf/2010.14315#page=7)
