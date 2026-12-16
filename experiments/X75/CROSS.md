# 把真正的无标记列换成两条 Möbius 长端

2026-12-16 [B]。状态 [证过] §§1–3 的基础等式，[推过] §4 的越界等式。越界版的新增输入和逐项核对见 [STRIP](STRIP.md)，该稿中的 (S) 属于 Aquila (I) 证明层的变体。所有估计逐个大偶数。本文尚未对最后的有号量给出所需下界。

## 1　运算和读数

取固定内区间 $I=[\alpha,\beta]\subset(0,1)$，$N$ 偶，$L=\log N,H=\log L$，记
$$
     [f,g]=\sum_{x/N\in I} f(x)g(N-x),\qquad
     S(N)=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}\left(1-\frac1{(p-1)^2}\right).
$$
用 $G=[\Lambda_{\rm pr},\Lambda_{\rm pr}]$ 记真实有序素数对的对数权，$\Lambda_{\rm pr}(p)=\log p$，其余为零。$z\ge1,\ R_z(x)=1_{P^-(x)>z}$。两端用同一个截点 $U$。定义
$$
 \begin{split}
  A(x)&=R_z(x)\sum_{d\mid x,\ d\le U}\mu(d)\log(\sqrt x/d),\\
  B(x)&=R_z(x)\sum_{d\mid x,\ d>U}\mu(d)\log(\sqrt x/d).
 \end{split}                                                     \tag{1}
$$
在窗内 $A+B=R_z\Lambda$，由 $1*\mu(x)=0$ 对 $x>1$ 成立。把 $\Lambda$ 与 $R_z\Lambda$ 或 $\Lambda_{\rm pr}$ 互换时，只要 $z=N^{o(1)}$，素数幂和所有固定次除数权的代价为 $N^{1/2+o(1)}$。因此
$$
     G=[A,\Lambda]+[\Lambda,A]-[A,A]+[B,B]+O(N^{1/2+o(1)}).        \tag{2}
$$
同一个 $A$ 同时用于校准两端。这一点对有号长长项很重要。

令 $E$ 固定。下列两种基础版均有
$$
     G=|I|N S(N)+[B,B]+O_{I,E}(NL^{-E}).                         \tag{3}
$$
* $z=1,\ U=\sqrt N/L^C$，先取 $C=C(E)$ 充分大。
* $z=L^b,\ U=\sqrt N\exp(-H^3)$，$b>3$ 固定。

在 [STRIP](STRIP.md) 的条件下，可固定足够大的 $b$ 和一个足够小的常数 $\epsilon>0$，改取
$$
         z=L^b,\qquad U=\sqrt N\exp(L^\epsilon)
$$
并把 (3) 的误差改成 $o(N)$。也可以取 $\sqrt N\exp(H^4)$。这时余下的每一项都满足
$$
 \begin{split}
 [B,B]&=\tfrac14\sum_{\substack{mn+rs=N,\ mn/N\in I\\m,r>U}}
 R_z(mnrs)\,\mu(m)\mu(r)\log(m/n)\log(r/s),\\
 &m,r>\sqrt N,\quad n,s<\sqrt N,\qquad
 \frac{N}{ns}>\frac{U^2}N.                                      \tag{4}
 \end{split}
$$
两对数均正。因 $m,r$ 有效时与 $N$ 的非平凡公因子都大于 $z$，可把 $mnrs$ 与 $N$ 不互素的项删去，代价 $O(NL^{-3})$，先取 $b$ 充分大。依据是 $x$ 或 $N-x$ 有 $p\mid N,p>z$ 的行数 $O(NL/z+L)$，再用 Cauchy 和固定除数矩。因此在每条直线 $n m+s r=N$ 上，$(n,s)=1$。无剩余标记素数参与 (4)。若 (4) 全和大于 $-(1-\nu)|I|NS(N)$，某个固定 $\nu>0$，则真表示数 $\gg_{I,\nu} NS(N)/L^2$。这是所需的新估计。

## 2　短端的两个校准

写 $\ell_x(d)=\tfrac12\log x-\log d$。考察 $[A,\Lambda]$。在 $R_z(x)$ 中按 $\omega$ 截去含至少 $T=\lceil H\rceil$ 个不同小素数的容斥项。$z=1$ 时直接用常数 1。$z=L^b$ 时，按 Bonferroni，逐点误差至多 $\binom{\omega_{\le z}(x)}T$。其非零行比例至多
$$
           T!^{-1}\big(\sum_{p\le z}p^{-1}\big)^T=L^{-\omega(1)}.
$$
绝对值用 $\tau(x)$ 代价吸收，Cauchy 和固定除数矩给任意负对数幂。这同时适用于两个 $A$ 的乘积。截断后 $k\mid \prod_{p\le z}p,\ \omega(k)<T$ 与 $d$ 互素，因为只保留 $R_z(d)=1$。$kd\le U z^T$ 仍有 [Bombieri–Vinogradov (6)](https://mathworld.wolfram.com/Bombieri-VinogradovTheorem.html) 需要的余量。模 $kd$ 的分法唯一。对不互素的 $N,kd$，$\Lambda(N-x)$ 只可能来自整除 $N$ 的素数幂，全部 $O(N^{o(1)})$。对其余各模，用最大端点误差、部分求和及 $O_I(L)$ 的系数代价，将 $[A,\Lambda]$ 换为
$$
  \int_{NI} C_1(z,N)
     \sum_{d\le U,\ (d,N)=1} R_z(d)\frac{\mu(d)}{\phi(d)}\ell_x(d)\,dx,
   \qquad C_1(z,N)=\prod_{p\le z,p\nmid N}(1-1/(p-1)).                \tag{5}
$$
恢复局部乘积的尾由 $\sum_{p\le z,p\nmid N}1/(p-1)=O(\log H)$ 和同样的阶乘估计控制。

在 $[A,A]$ 中，外因子 $d,e$ 均为 $z$-粗。两个小模 $k,l$ 的联合条件与 $d,e$ 独立。CRT 每组误差带权 $O_I(L^2)$，总误差 $\ll_I L^2(U z^T)^2$。故在上述两种基础参数下，$[A,A]$ 换为
$$
 \int_{NI} C_2(z,N)
 \sum_{\substack{d,e\le U\\(d,e)\mid N}}\!
 R_z(de)\frac{\mu(d)\mu(e)}{[d,e]_{\rm lcm}}\ell_x(d)\ell_{N-x}(e)\,dx,
 \quad C_2(z,N)=\prod_{p\le z}\left(1-\frac{2-1_{p\mid N}}p\right).      \tag{6}
$$
恢复小模双乘积尾时可以按 $p\mid k$ 或 $p\mid l$ 的并集截，局部绝对总权 $\le 3/p$。外部绝对总权至多 $O(L^5)$，使用 $\sum_{d,e\le N}1/[d,e]_{\rm lcm}\ll L^3$。

## 3　Euler 因子

(5) 中 $d$ 的无对数系数的 Dirichlet 级数记为 $\zeta(1+t)^{-1}H_1(t)$，(6) 中 $d,e$ 的同类系数写成 $\zeta(1+t)^{-1}\zeta(1+v)^{-1}H_2(t,v)$。对 $p>z$，乘入 zeta 因子之前的局部式分别为
$$
 1-1_{p\nmid N}\,p^{-t}/(p-1),\qquad
 1-p^{-1-t}-p^{-1-v}+1_{p\mid N}p^{-1-t-v}.
$$
$p\le z$ 的局部式均为 1。故
$$
               C_i(z,N)H_i(0)=S(N),\qquad i=1,2,                    \tag{7}
$$
其中 $H_2(0)$ 指两参数均为零。

补充一致性的细节。取 $\sigma=1/(10\log(3zL))$，以系数绝对值在各变量 $-\sigma$ 处计，$H_i$ 的绝对级数为 $L^{O_b(1)}$。$p\le\max(z,L^2)$ 的额外因子之积由 $\sum 1/p$ 控制。更大的 $p\mid N$ 额外因子之积亦有界，因至多 $O(L)$ 枚。其余为 $1+O(p^{-2+2\sigma})$。所以任一坐标大于 $N^{1/8}$ 的系数绝对和有任意负对数节省。余下卷积中的每个 Möbius 变量截点 $Y\ge N^{1/4}$。用经典素数定理的
$\sum_{d\le Y}\mu(d)/d\ll_A L^{-A}$ 和 $\sum_{d\le Y}-\mu(d)\log d/d=1+O_A(L^{-A})$，每个单独的 $\ell_x$ 卷积都给 $1+O_A(L^{1-A})$，其中常数项即使为 $O(L)$ 也足够。故 (5)、(6) 和反向的 (5) 各给 $|I|NS(N)+O_E(NL^{-E})$。这证明 (3)。

## 4　越过平方根与变更系数的边界

写 $A_D$ 为 (1) 的截点取 $D$。从 $U_-=\sqrt N e^{-H^3}$ 移到 $U_+=\sqrt N e^{L^\epsilon}$。一端变化时，(5) 真实侧之差为 $[A_{U_+}-A_{U_-},\Lambda]$，反面同样。由 [STRIP §4](STRIP.md) 得 $o(N)$。对 (6) 的真实侧作两次线性替换。凡一侧在 $(U_-,U_+]$ 而另一侧至多 $U_0=\sqrt N e^{-2L^\epsilon}$，仍有 CRT 完整余量，且 (7) 对不同截点均成立，取差得 $O_E(NL^{-E})$。余下两侧的 $d,e$ 都在 $(U_0,U_+]$，由 [STRIP §5](STRIP.md) 得 $o(N)$。因此 (3) 延伸到 $U_+$。若改取 $U_+=\sqrt N e^{H^4}$，把 $U_0$ 中的 $L^\epsilon$ 同样改为 $H^4$。

对 $z=1$，$A_U$ 属于 [X54 MOMENTS §1](../X54/MOMENTS.md) 短除数读数添一个 $\log x$ 权后的线性张成。固定次数整数幂记录本身不包含精确对数；在内窗可将 $\log(x/N)$ 统一逼近成多项式。$z=L^b$ 时再用 §2 的小筛截断。若在真素数表上用 $A(x)/L$ 做近似，这类线性权还会遇到 [X56 §1](../X56/PROOF.md) 的近似障碍。(2) 无需逐点逼近。余下的是两个确定的非线性残差的配对。对 $x$ 素数，$B(x)=\tfrac12\log x$，对 $x=uv$ 为两枚粗素数之积且 $u<\sqrt x<v,\ v>U$，$B(x)=\log(v/u)/2-\tfrac12\log x=-\log u$。故 (4) 不等于按 $\Omega$ 分类后的任何常数系数，也不同于 R19/X20 中直接读 Liouville 或对末端平方自由投影后仅读单个 Möbius 值的操作。R19/X20 的本地位置为主工作树 x/kg/research-mark-r19.md 第 1–20 行。
