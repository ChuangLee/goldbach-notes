# 允许约数内部标记后，正权扣除量可固定在 8 附近

2026-12-16 [B]。[推过] **主路线为 §§1–3、6、5**，§6 给统一的整数误差 (S11)，只需通常 BV、CRT 和本篇的初等上界筛。§4 是沿 [PAIRED](../X75/PAIRED.md) 的极限版本。§7 是另加 Bettin–Chandee 的扩展。[证过] §§2、5 的实变构造与极值。[COST](COST.md) 的反面只适用于单一子集和上的交替权。本篇在约数内部保留两份可能重叠的因子选择，使用经典 Selberg 平方。结论中的新要求是**只读两端均为合数、层数有界的真实格子，所有已读值非负，层数增加时扣除量固定，层尾绝对值超指数衰减**。

## 1　结论

取偶中心 N、固定内窗 $I\subset(0,1)$、$x+y=N$、$x/N\in I$、$L=\log N$。只读两侧都平方自由的整数，$t_i=\log p_i/\log x$ 为 k 枚左因子的长度，$w_i=\log q_i/\log y$ 为 $\ell$ 枚右因子的长度。记
$$
 S=\prod_{p\mid N}\frac p{p-1}\prod_{p\nmid N}\left(1-\frac1{(p-1)^2}\right),\quad
 [A,B]_N=\mathcal M_N(AB)=\frac{L^2}{S|I|N}\sum_{x/N\in I}\mu^2(x)\mu^2(N-x)A(k,t)B(\ell,w).
$$
$P=1_{k=1}$ 是素数列，$g_N=[P,P]_N$ 是真实有序双素数计数乘 $L^2/(S|I|N)$。若使用 §4，则 $[\ ,\ ]$、g 表示 [HIGH](HIGH.md) 中的子列极限。给任意 $\epsilon>0$，可固定非负光滑 h、$a<1/4$ 和 $4<c<4+\epsilon$，满足 $h(0)=1,\ h(u)=0$ 对 $u\ge a$ 成立，且 $c=\int_0^\infty|h'(u)|^2du$。在 k 枚平方自由形状上用
$$
  W(k,t)=\left(\sum_{J\subseteq[k]}(-1)^{|J|}h(t_J)\right)^2,\qquad
  Q_K=1_{2\le k\le K}W,\qquad t_J=\sum_{i\in J}t_i.
$$
存在 $C=C(I,h)$，使每个 $K\ge2$ 有
$$
 \begin{split}
  \limsup_{N\to\infty,\ N\ {\rm even}}
     \left|g_N-[Q_K,Q_K]_N+c(c-2)\right|
                   &\le \left(\frac{C\log^4(K+2)}K\right)^K,\\
  \limsup_{N\to\infty,\ N\ {\rm even}}
     \left|g_N+[Q_K,P]_N-c\right|
                   &\le \left(\frac{C\log^4(K+2)}K\right)^K.                  \tag{S1}
 \end{split}
$$
反向亦同。完整极限式为
$$
           [W,W]=c^2,\quad [W,P]=[P,W]=c,\quad
           [W-P,W-P]=c(c-2)+g .                                               \tag{S2}
$$
单次平方前的截点为 $a$，平方展开后两份约数的最小公倍数不超过 $N^{2a}$。合并到并集 J 后的系数依赖 J 内部的各枚长度，通常不由 $t_J$ 决定，遂越过 COST 的限制。经典先例为 [Green–Tao 附录 D，定义 D.1 和引理 D.2](https://arxiv.org/pdf/math/0606088#page=66)。以下单独处理逐偶中心、到 $1/4$ 以内任意固定截点及带一端真素数的情形。

## 2　一个固定的光滑核

选 $0<d<a<1/4$ 使 $1/d<4+\epsilon$。取独立均匀变量 $X_0$ 在 $[0,d]$，$X_i$ 在 $[0,(a-d)b_i]$，$i\ge1$，其中 $b_i>0$，和为 1，且
$$
          b_i\asymp ((i+1)\log^2(i+1))^{-1}.
$$
定义 $h(u)=\Pr(\sum_{i\ge0}X_i\ge u)$。总和密度 $-h'$ 的上界为 $1/d$，积分为 1。因此 $1/a\le c\le1/d$。把 $m-1$ 次导数分别放在 $X_1,\dots,X_{m-1}$ 的均匀分布上，每次产生两枚端点质量，最后与 $X_0$ 和剩余尾卷积，仍有连续密度。于是对每个 $m\ge1$，
$$
           \|h^{(m)}\|_\infty\le d^{-1}
                       \prod_{i=1}^{m-1}\frac2{(a-d)b_i}
                \le C_h^m m!\log^{2m}(m+2).                                  \tag{S3}
$$
这也证明了光滑性。因 $(\log(m+2))^{2m}\le C_\delta^m(m!)^\delta$，该核同时属于所有阶 $1+\delta$ 的 Gevrey 类，$\delta>0$。无穷卷积的直接前例为 [Rainer 引理 3.3](https://www.tuwien.at/mg/arainer/wp-content/uploads/2025/03/survey-uet.pdf#page=12)。需要在实轴上紧支撑时，在负半轴加平滑切断，不动非负半轴。

## 3　先在整数上校准平方

写 $L=\log N,\ H=\log L$，取 $z=L^{B_0}$，$B_0$ 为充分大的固定数。定义
$$
          U_N(x)=R_z(x)
             \left(\sum_{d\mid x}\mu(d)h(\log d/L)\right)^2 .
$$
此节 $\mu(d)$ 是 Möbius 函数。暂时用固定 L，下一节恢复 $\log x$。需证
$$
   \frac{L^2}{S|I|N}\sum_{x/N\in I} U_N(x)U_N(N-x)=c^2+o(1),\qquad
   \frac{L^2}{S|I|N}\sum_{x/N\in I} U_N(x)P(N-x)=c+o(1).                       \tag{S4}
$$

按 [CROSS §2](../X75/CROSS.md) 先要求每份 d 为 z 粗数，再展开小素数筛到 $T=\lceil H\rceil$ 枚。漏项只在具有 T 枚小素因子的地址，按阶乘尾和固定次除数矩，任意省对数。平方内把 $d_1,d_2$ 并成 $D=[d_1,d_2]_{\rm lcm}$，$D\le N^{2a}$，总系数绝对值至多 $3^{\omega(D)}$。外乘小素数筛后，每个模数仍称 D，此时 $D\le N^{2a}\exp(O(H^2))$，系数至多 $\tau_3(D)$，因粗、细部分分解唯一。

双端用 CRT，地板误差总量 $O(N^{4a+o(1)})$。一端真素数时，对 $y=N-x$ 用 BV，最远模数有固定幂余量。若 $(D,N)>1$，则 $y$ 素且整除 N，内区间中这样的地址可用固定除数矩或逐个 $N^{o(1)}$ 略去。其余模数可带 $\tau_3(D)$，因普通 BV 的每模绝对误差 $E_D$ 满足
$$
 \sum_{D\le N^{2a+o(1)}}\tau_3(D) E_D
  \le \left(\sum E_D\right)^{1/2}
       \left(\sum\tau_3(D)^2 E_D\right)^{1/2};
$$
后一和用 $E_D\ll NL^2/D$ 和固定次除数矩，前一和取任意对数精度。用真素数的计数形式，主项按 $\int_{NI}dx/\log(N-x)$，即 $|I|N(1+O_I(1/L))/L$。小筛的局部乘积按 CROSS §2 恢复，外部绝对总量至多固定对数幂，因每个素数的局部选择数有绝对上界。

令 $V_z=\prod_{p\le z}(1-1/p)$，$S_z$ 是 S 取到 z。小素数贡献双端 $V_z^2 S_z$，单端 $V_z S_z$。余部用
$$
        h(\log d/L)=\int_{\mathbb R} b(\xi)d^{-(1+i\xi)/L}\,d\xi ,
$$
$b$ 是 $e^u h(u)$ 经负半轴切断后对应的快速下降 Fourier 系数。将每端的两个参数记为 $s,t$，$s=(1+i\xi)/L$ 等，置 $A_p(s,t)=-p^{-s}-p^{-t}+p^{-s-t}$。双端大素数的精确因子为
$$
  1+\frac{A_p(s,t)+A_p(u,v)+1_{p\mid N}A_p(s,t)A_p(u,v)}p .
$$
单端真素数时为 $1+1_{p\nmid N} A_p(s,t)/(p-1)$。对每一组平方变量提取
$$
    Z_z(s,t)=\frac{\zeta_z(1+s+t)}{\zeta_z(1+s)\zeta_z(1+t)},\qquad
                \zeta_z(w)=\prod_{p>z}(1-p^{-w})^{-1}.
$$
余积为 $1+O(\sum_{p>z}p^{-2}+\sum_{p\mid N,p>z}p^{-1})=1+O(L/z)$，对所有频率一致。各级数在上述参数上绝对收敛，先作不带截点的全和，反演后 $h$ 自动截断。$S_z/S=1+O(L/z)$ 亦然。

每个频率在 $|\xi|\le\sqrt L$ 时，
$$
 Z_z(s,t)=\frac{st}{(s+t)V_z}
                     \left(1+O\big((|s|+|t|)\log z\big)\right).
$$
由 $\zeta$ 在 1 的简单极点和 $\sum_{p\le z}\log p/p\ll\log z$。其余频率用绝对 Euler 积界 $O(L^3)$ 和 b 任意次衰减。代入后，每组平方变量的因子积分为
$$
  \iint b(\xi)b(\eta)
           \frac{(1+i\xi)(1+i\eta)}{2+i\xi+i\eta}\,d\xi\,d\eta
      = \int_0^\infty h'(u)^2 du=c .
$$
分母拆成指数积分即证。每组同时给出 $1/(L V_z)$，与前面的系数相消，得到 (S4)。删除两端任一非平方自由行，代价按 $p^2\mid x,\ p>z$ 的行数 $O(N/z)$ 和固定次除数矩，取大 $B_0$ 即可。

## 4　升回真实有界层与统一绝对尾

对 x 的平方自由形状，暂写
$$
    W_N(k,t)=\left(\sum_J(-1)^{|J|}h((\log x/L)t_J)\right)^2 .
$$
将 $W_N$ 或 W 的参数统一记为 t。因为内窗中 $\log x/L\in[1/2,1]$ 对 N 充分大成立，(S3) 同时给出
$$
 \begin{split}
 W_N(k,t)&\le C_h^{2k}(k!)^2\log^{4k}(k+2)\prod_i t_i^2,\\
 W_N(k,t)&\le 4^k\prod_i\min(1,V_k t_i),\qquad
                     V_k=C'_h k\log^2(k+2).                                  \tag{S5}
 \end{split}
$$
第一式把全部差分积分化。第二式只把满足 $V_k t_i<1$ 的 m 枚差分积分化，其余枚直接展开，用 $C_h^m m!\log^{2m}(m+2)\le V_k^m$，平方后把小乘积的一次幂放掉。对 W 同样成立。由
$$
           \int_{\Delta_k}\prod_i t_i^2\,d\nu_k
                    =\frac1{k!(2k-1)!}                                        \tag{S6}
$$
已可从 PAIRED (12) 估计极限形状的联合尾。为同时验证整数到形状的过渡，以下给整数上的一致估计。

先限制 $k,\ell\le100H$，在 $k\ge\ell$ 的一半以 k 为 PAIRED 的分块上界。去掉有 $p\mid N,\ p>Y_0=\exp(H^4)$ 同时整除 x 的行，按 PAIRED §6 和 $W_N\le4^k$，损失 $o(1)$。对反面用第二个 (S5)，将 $V_\ell$ 放大到 $2V_k$。这样 $t_i$ 的 $\log x$ 分母可以换成 L，且 $p>Y$ 的因子可直接丢弃，$p\le Y$ 的因子可再乘 PAIRED 中固定的 $z_0>1$。所以在 PAIRED (5) 反面只需 $4^k$ 倍的 $W_{2V_k}(y)$，该处 W 是小素数乘积上界。若反面为真素数，此项可改成 1。

正面用第一个 (S5)。设有 $j$ 枚不超过 $Y_0$ 的素因子，另有 $r=k-j\ge1$ 枚大素因子。大素数格内的坐标比为 $1+O(k L^{-D})$，$k\le100H$ 时乘积误差有界。正面的 $k$ 枚坐标平方乘积，对 PAIRED (5) 的微小因子求和与大因子单纯形积分后，连同其中的 $z_0^j$，至多
$$
  \ll \sum_{j=0}^{k-1}
       \frac{(C H^8/L^2)^j}{j!}\,
             \frac1{(k-j)!(2(k-j)-1)!}
        \ll \frac1{k!(2k-1)!}.                                               \tag{S7}
$$
第一处用 $\sum_{p\le Y_0}(\log p)^2/p\ll H^8$ 和 (S6)。第二处将阶乘比估成 $(4k^3)^j$，指数级数有界。于是含 $k\ge\ell$ 的整块绝对总量
$$
   \ll_I k^{C_1} V_k^{z_0}4^k C_h^{2k}
               \frac{k!\log^{4k}(k+2)}{(2k-1)!}
     \le \left(\frac{C\log^4(k+2)}k\right)^k.                                \tag{S8}
$$
反面为 P 时仍成立。对换两端后求和，$k>K$ 的总尾也满足 (S1) 右端，只需调整 C。更大的层 $\max(k,\ell)>100H$ 用
$$
       \mathcal M_N(4^{k+\ell}1_{k>100H})
              \ll 2^{-100H} L^{2+(8^2+4^2)/2}=o(1)
$$
及交换式，来自 Cauchy 与 PAIRED §6 的固定次除数矩。

固定 $k,\ell$ 时在内盒上 $W_N\to W$ 一致。趋近单纯形边界的项，若指定第一端有坐标 $<\eta$，用第一端作 PAIRED (5) 的正面，此处取分块上界 $\max(k,\ell)$，无论 $k\ge\ell$ 与否。微小素数项由 (S7) 中 $j\ge1$ 部分趋零，其余用 (S6) 的积分限制到 $\min t_i<2\eta$，随 $\eta\downarrow0$ 趋零。另一端同理。故预筛 $R_z$ 和用 L 代 $\log x$ 均不影响固定层极限。由 (S4)、(S8) 得 (S2)，再把 $W-P$ 截到 K 层即为 (S1)。每个偶中心序列均可继续抽取这样的形状子列，因此得到全序列的 $\limsup$。

## 5　允许非分离平方也有一个精确界

将单一乘积改成
$$
         H(s,t)=\sum_{i=1}^r \alpha_i h_i(s) g_i(t),\qquad H(0,0)=1.
$$
每个因子光滑、实值，满足 (S3) 及固定零阶界。$h_i$ 在 $s\ge a_i$ 为零，$g_i$ 在 $t\ge b_i$ 为零，要求 $a_i+b_i<1/2$。另要求合并后的两轴 $H(s,0),H(0,t)$ 各自支撑在 $1/4$ 以内，可以有消去。作双端联合权
$$
           Z(k,t;\ell,w)=
             \left(\sum_{J,B}(-1)^{|J|+|B|}H(t_J,w_B)\right)^2 .
$$
在 §1 同样的归一化下，截到 $2\le k,\ell\le K$ 后的和为
$$
   g+\mathcal C(H)+O_{I,H}\left(\left(\frac{C_H\log^4(K+2)}K\right)^K\right),\qquad
   \mathcal C(H)=\|H_{st}\|_2^2-\|H_s(\cdot,0)\|_2^2-\|H_t(0,\cdot)\|_2^2 .   \tag{S9}
$$
所有积分取非负轴或象限。证明仍是 §3 的展开，交叉项 i、j 的联合模长至多 $N^{a_i+b_i+a_j+b_j+o(1)}$，CRT 有固定余量，每端的 c 换成两导数的内积。某端是素数时先在该端完成差分，只剩合并后的单轴函数，再平方，故 BV 所需范围由两轴各自满足。两个素数时的值为 1。§4 的尾界对有限线性组合由 Cauchy 和每一乘积项的平方给出。

有
$$
                   \boxed{\quad \mathcal C(H)\ge8,\qquad
                              \inf_H \mathcal C(H)=8.\quad}                    \tag{S10}
$$
令 $D=\{s,t\ge0,\ s+t\le1/2\}$，$F=H_{st}$，$r_F(s)=\int F(s,t)dt$，$c_F(t)=\int F(s,t)ds$。则 $\iint F=1$，$r_F,c_F$ 分别是相应轴导数的反号，均在 $1/4$ 之外为零。写
$$
                  B(F)=\|F\|_2^2-\|r_F\|_2^2-\|c_F\|_2^2 .
$$
任意支撑在 D 内的 F 都有 $B(F)\ge\iint_D(s+t)|F(s,t)|^2 dsdt$，因两种边际的平方各用边长 $1/2-s$ 或 $1/2-t$ 的 Cauchy。取 $F_0=16\cdot1_{[0,1/4]^2}$，则 $B(F_0)=8$。因 D 内方形以外的两块不相交到零测集，并由两边际条件各自积分为零，$\iint_{[0,1/4]^2} F=1$。故 $B(F_0,F-F_0)=0$，这里用极化的双线性型。于是
$$
                 \mathcal C(H)=8+B(F-F_0)
                        \ge8+\iint_D(s+t)|F-F_0|^2 dsdt .
$$
以 §2 的 $h(s)h(t)$ 并让 $a,d\to1/4$ 即得下确界。这个 8 是该类联合平方和所用模长范围中的必付量。要进一步降低，需要改变可用校准或正权类型。

§1 的 W 在每个物理地址非负，且在 k 枚都超过 $a$ 时等于 1。近等四枚和三枚、二枚都确实出现这样的形状。因此保全正性并不自动推出超过 (S10) 的下界。

## 6　直接在整数上得到一致误差

本节可替代 §4，且不需要先取任何形状极限或调用 PAIRED 的筛界。只用 §3 的通常 BV、CRT 和本节内的初等上界筛。有更强的
$$
 \boxed{\quad
  g_N=[Q_K,Q_K]_N-c(c-2)
     +O_{I,h}\left(\frac{\log\log N}{\log N}
               +\left(\frac{C\log^4(K+2)}K\right)^K\right)
                    \quad(K\ge2).\quad}                                       \tag{S11}
$$
K 可随 N 变。单端和 (S9) 有同样的一致误差。平方内核固定，使用 $\log x$、$\log y$ 各自归一，不在 $Q_K$ 中额外预筛。$C$ 只依赖窗口和核。证明中用 $B_0$ 足够大并固定。§3 的 $o(1)$ 可取 $O_{I,h}(H/L)$，因 BV 与小筛处任意省对数，素数计数的对数换元只付 $O_I(1/L)$，Mellin 核积分中的误差用 $\int(1+|\xi|)^4|b(\xi)|d\xi<\infty$ 得 $O_h((\log z)/L)$。这也解释为何测量的归一化要保留 $g_N$。

### 6.1　整数筛界

考虑第一端恰有 $k\ge1$ 枚素因子，第二端不超过 k 枚，两端平方自由，$k\le100H$。令
$$
          Y=N^{1/(1000k^2)},\qquad x=AP,\qquad P=P^+(x).
$$
以下大写 P 在本小节是最大素因子。$P\ge N^{1/(2k)}$。删去任意 $p\mid N,\ p>Y$ 且 $p\mid x$ 的行。此类行对全部 k 的总数 $O(NL/N^{1/(10^7H^2)})$，乘 $L^2 4^{2k}$ 归一后比任意负对数幂小。记
$$
     r=(A,N),\quad d=\prod_{\substack{p\mid y\\p\le Y}}p=r d',\quad
     (d',AN)=1,\qquad d'\le N^{1/(1000k)}.
$$
第一等式中 $d$ 的分解因 $p\le Y,\ p\mid N$ 时 $p\mid y$ 等价于 $p\mid A$，而 $P>Y$。若 $p\mid A$ 且 $p\mid y$ 则必 $p\mid N$。

固定 $A,d'$ 时 P 满足 $AP\equiv N\bmod d'$，令 P 沿此类变动，参数区间长至多 $X=N/(A d')$ 且 $X\ge N^{.499/k}$。对 $p\le Y,\ p\nmid A d'$，排除 $P\equiv0$ 与 $AP\equiv N\bmod p$，共 $\nu(p)=2-1_{p\mid N}$ 个禁类。N 偶使 $\nu(p)<p$。满足的个数
$$
           \ll X\prod_{\substack{p\le Y\\p\nmid A d'}}(1-\nu(p)/p)
                     +O(Y^{64})\ll \frac{k^{C_1}S N}{A d' L^2}.              \tag{S12}
$$
第二处用 Mertens，$1/\log^2Y=10^6 k^4/L^2$。跳过至多 $2k$ 个素数，每个损失 $(1-\nu(p)/p)^{-1}\le(1-1/p)^{-4}$，按第 i 个素数至少为 $i+1$ 合计只付 k 的固定幂。$Y^{64}$ 由 X 的下界吸收。

给出 (S12) 第一处的证明。只在实际筛选的素数的平方自由乘积上记 $g(p)=\nu(p)/p,\ b(p)=g(p)/(1-g(p))$，按乘法延拓，取 $R=Y^8$，$G=\sum_{r\le R} b(r)$。按概率 $\propto b(r)$ 不截断时，$\log r$ 的期望为 $\sum g(p)\log p\le 2\log Y+O(1)$，故 $G\gg\prod(1+b(p))$。取系数 $\lambda_d$ 由
$$
           \sum_{\substack{r\mid d\\d\le R}}\lambda_d g(d)
                    =\frac{\mu(r)b(r)}G\qquad (r\le R)
$$
决定。整除反演给 $\lambda_1=1,\ |\lambda_d|\le b(d)/g(d)\le3^{\omega(d)}\le d^2$。对每个参数取所有禁类命中素数的乘积，把它的 $\lambda$ 约数和平方，即为通过全部筛的指示上界。展开平方，因
$$
      g([d,e]_{\rm lcm})=g(d)g(e)\sum_{r\mid(d,e)}1/b(r),
$$
主项为 $X/G$。余项至多 $(\sum_{d\le R}|\lambda_d|\nu(d))^2\ll R^8$，其中 $\nu$ 也乘法延拓。这就给出所用筛界。

### 6.2　每一层的绝对和

对右端用 (S5) 的第二个上界，只保留 $d'$ 的坐标，$V=2C'_h k\log^2(k+2)$。固定 A 后将 (S12) 按 $d'$ 求和，额外损失至多
$$
     4^k\prod_{p\le Y}\left(1+\frac{V\log p}{p L}\right)
           \ll_h 4^k
$$
因为 $V\log Y/L\ll_h\log^2(k+2)/k$ 有界。若右端只取真素数，仍有同一上界。对第一端用 (S5) 第一式，最大素因子的坐标直接去掉，其余坐标以 $2\log p/L$ 为上界。结合 (S12) 并除以 $S|I|N/L^2$，需估的量至多
$$
 k^{C_2} C_2^{k}(k!)^2\log^{4k}(k+2)
 \sum_{\substack{A\le N,\ \omega(A)=k-1\\ A\ {\rm squarefree}}}
             \frac1A\prod_{p\mid A}\left(\frac{\log p}L\right)^2 .
$$
对最后的和插入 $(N/A)^{2k/L}\ge1$ 并去掉素数间的不同限制，
$$
 \sum_A\cdots
       \le\frac{e^{2k}}{(k-1)!}
          \left(\sum_p\frac{(\log p)^2}{L^2p^{1+2k/L}}\right)^{k-1}
       \le\frac{e^{2k}}{(k-1)!}(C/k^2)^{k-1}.                                 \tag{S13}
$$
最后由 $\sum_{p\le u}\log p/p\ll\log u$ 部分求和。于是 $k\ge\ell$ 的第 k 块总量至多 $(C\log^4(k+2)/k)^k$。求和得所需层尾。$k>100H$ 或 $\ell>100H$ 时只用
$$
      2^{-100H}L^{2+(8^2+4^2)/2}=O(L^{-20}),
$$
如 §4。以上每一式都可用于只取任意子表的上界。

### 6.3　两个归一化的差与小素数

将每端中 $h(u)$ 换成 $h(\alpha u)$，$\alpha\in[1/2,1]$ 可依赖地址。对参数微分后出现的 $u h'(\alpha u)$ 在 $0\le u\le1$ 也满足 (S3)，因多出一个阶数只需把常数 $C_h$ 略增。由乘积法则和 $2|uv|\le|u|^2+|v|^2$，(S5) 的两种界对微分后的平方也成立，常数统一。§6.2 对这些项的全和有界，故将 $\alpha=\log x/L$ 恢复至 1 只损 $O_{I,h}(1/L)$。另一端同理。

若 $k\ge\ell$ 而第一端含 $p\le z$，因 $P>Y>z$，在 (S13) 的素数和中至少一次只取到 z。用 $\sum_{p\le z}(\log p)^2/p\ll \log^2 z$，对 (S13) 所列上界只多出因子 $O(k^3 H^2/L^2)$，$k=1$ 时该例外为空。若第二端含 $p\le z$，在 (S5) 第二式的推导中保留小乘积的两次幂。第一次仍按 $d'$ 求和，第二次只留这枚素数，额外因子 $\ll_{h} k\log^2(k+2) H/L$。即使它属于 r，第二次也可保留。对 k 求和后总损失 $O_{I,h}(H/L)$。这说明 §3 的粗筛可删去。对换两端处理 $k<\ell$。将平方自由的全体物理地址按是否素数展开，真素数上的 W 恒等于 1，故由 (S4) 直接得到 (S11)。整个推导不需要联合形状分布的存在性。

## 7　允许两个模数同时越过平方根

若另用 [GATE §2 (6)](../X75/GATE.md) 的 Bettin–Chandee 估计，可将 §5 每个 $a_i,b_i$ 的支撑上限放宽到同一个 $A\in(1/4,17/66]$ 以内，不再要求 $a_i+b_i<1/2$。两轴合并后仍取严格小于 $1/4$，真素数侧依旧只用普通 BV。固定 r 及各支撑与上限的正间隔。(S9)、(S11) 同样成立。此段是额外的校准范围，不参与 §§1–6。

原因是双端各自在平方后模长均小于 $N^\theta$，固定 $\theta<17/33$。§3 展开的系数绝对值至多固定倍的 $\tau_3(D)$。预先把 $\tau_3(D)>L^B$ 的模数扔掉，实际平均的绝对损失由
$$
 \sum_{\substack{D\mid x\\\tau_3(D)>L^B}}\tau_3(D)
       \le L^{-B}\sum_{D\mid x}\tau_3(D)^2
$$
与固定除数矩控制。主项用 $\sum_{D,E\le N}\tau_3(D)^2\tau_3(E)/[D,E]_{\rm lcm}\ll L^{C_0}$，取 Euler 上界即可。故可先选 B 大，再用 GATE (6) 的任意对数精度。余下 Euler 积与 §6 不变。

在这个方形区域中，最小扣除量满足
$$
                 \boxed{\quad\inf_H\mathcal C(H)
                        =8-(4-1/A)^2.\quad}                                  \tag{S14}
$$
确实，在 $[0,A]^2$ 上正交分解
$$
        F(s,t)=\frac{r_F(s)+c_F(t)}A-\frac1{A^2}+G(s,t),
$$
G 的两种边际为零。于是
$$
   \mathcal C(H)=(1/A-1)(\|r_F\|_2^2+\|c_F\|_2^2)-1/A^2+\|G\|_2^2
          \ge 8(1/A-1)-1/A^2 .
$$
两边际均积分为 1 且支撑于 $[0,1/4]$。取 h 逼近 $(1-4u)_+$，l 逼近 $(1-u/A)_+$，均按 §2 取固定光滑核后再使参数趋至端点。轴值按 1 归一，导数在 $L^2$ 中趋于相应常量截断，因导数平方积分趋于 Cauchy 下界。令
$$
              H(s,t)=h(s)l(t)+l(s)h(t)-l(s)l(t).
$$
两轴合并后恰是 h，且极限中 $G=0$，得下确界。取 $A=17/66$ 时为 $8-4/289$。这个结论限定在所列联合平方中。

## 8　复现与变形

本目录运行 `python3 -B square_test.py`。只调用 Python 标准库与 [cross_test.py](../X75/cross_test.py) 的整数表。输出 [square_test.json](square_test.json)。外部文献见 [square_sources.json](square_sources.json)。

**光滑核的有限实现。** 在 §2 取 $b_i=1/((j+1)(j+2)2^j)$，$2^j\le i<2^{j+1}$。写 $\delta=a-d$，总变量为 $X_0+\delta Y$，其中 Y 的各均匀分量宽为 $b_i$。程序精确卷积前 7 枚，并把归一化尾部换成其均值 $1/8$。该尾部方差
$$
      \frac1{12}\sum_{j\ge3}\frac{2^{-j}}{(j+1)^2(j+2)^2}\le\frac1{19200}.
$$
因前两枚密度卷积的 Lipschitz 常数至多 $2/(d\delta)$，这个近似的 h 逐点误差至多 $\delta/(19200d)$。$d>\delta$ 时独立复制 Y 得
$$
        c=1/d-(\delta/d^2)\mathbb E|Y-Y'|.
$$
这是两个宽 d 区间平移后的交长积分。近似密度 $\rho$ 还满足 $\|\rho'\|_2^2\le4/(d^2\delta)$。恢复尾部相当于再随机平移取平均，平方积分的损失是两份独立平移后平方差积分的一半，至多 $4\delta/(19200d^2)$。两条核用相同的 Y 和 $\delta$，宽度 $d<D$ 且 $d+\delta<D$ 时，导数内积为 $1/D-\delta\,\mathbb E|Y-Y'|/(2dD)$，由过渡带交长同样得到。程序用有理数算出前七枚的绝对差期望及这些区间的端点，再在 JSON 中给小数值。

在 $d=1/4-2\cdot10^{-6}$、$D=17/66-2\cdot10^{-6}$、$\delta=10^{-6}$ 时，普通平方的扣除量在 $(8.00017550,8.00017554)$，§7 形状的扣除量在 $(7.98633419,7.98633439)$。另在三角形和方形上分别作 20 组有理扰动，逐个核对 (S10)、(S14) 正交分解。用 $N=120,128,182,210$，小素数取至 13，逐个模 $30030$ 的地址核对 (S12) 中构造的 Selberg 平方，平均均精确为 $1/G$。

**层尾和实际误差。** JSON 的 derivative 栏按二倍组求 (S3) 的导数上界 $D_k=d^{-1}\prod_{i<k}2/(\delta b_i)$，列出
$$
     T_k=\frac{4^k D_k^2}{k!(2k-1)!},\qquad
     \frac{T_{k+1}}{T_k}=\frac{16}{\delta^2 b_k^2(k+1)(2k)(2k+1)} .
$$
这里只检验导数和 (S6) 的阶乘尺度。$d=.19,\ \delta=.01$ 时，取 $k=2^{32}$，此比仍为 $11.72\ldots$，$k=2^{40}$ 降为 $.10788\ldots$。最坏导数给的渐近速率在可枚举的层数上不紧。

真实表取 $I=[1/4,3/4]$、$N=8192,65536,200002,294912,600006$，素数积算到 N，使用 $d=.19,D=.245,\delta=.01$ 的七枚近似。两种平方先比较全部整数组合，再按 $2\le K\le7$ 截断。保留右端在同一整数窗中循环平移两位的读数。最后一个 N 的普通平方，第 2、3、4、5 层后尚余的非负总量依次为 $3.140087,.387170,.005970,.000008785$ 左右。全量中两端均合数的读数为 $5.879491\ldots$，错位为 $3.853961\ldots$。这一有限表上的准确扣除量为 $4.751433\ldots$，而近似核的渐近扣除量约 $16.771477$。因此截断很准时仍需另行处理校准误差。此处有限量只表示所用七枚近似，未将无限光滑核的逐点误差当作总表误差。把平方挪入单个约数系数也会出错，$x=2049$ 的正确值为 $.535811\ldots$，错法为 $.928171\ldots$。

当前状态 [推过]。式 (S11) 将目标化为非负合数和超过独立确定的基线。尚缺该实际和的严格下界。
