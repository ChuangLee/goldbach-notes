# X59　用一颗大素数处理独占乘积，用一层连续点代替局部渐近展开

2026-12-16 [B] 独立审稿分路。[证过]。这里的 JD 是 [OpenAI，The joint Dickman law for consecutive integers，2026-09-24，84 页](https://github.com/openai/math/blob/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf)，原文件 blob 为 a213750a1589b891e36184313e16df52f14df5dd。页码、读到的行和先例差异见 [sources.json](sources.json)。

以下分别给出两条可独立替换的证明。

* §1–2 同时给出 JD (7.2)、(7.3) 与 [TWIST](TWIST.md) 式 (3)，跳过 JD 引理 7.3 和对独占积的逐格大阶展开。保留无符号单端的有界密度即可。
* §3–4 直接给出 JD 命题 3.3 需要的 (3.2)–(3.5)，取一组新的平滑密度，因而也可略去 JD 引理 3.1、3.2。密度不要求等于原文给出的有限展开。§2 引用的单端上界在 §3 另证，后者不使用 §2。

## 1　连续素数点与余类

沿用 $P_0=B^{1000}$，$\mathcal P=(P_0,e^{4B}]\cap\mathbb P$，$R=B/\log P_0$，固定 $0<\rho\le1$。$\nu_\rho$ 是把 $\mathcal P$ 中每个 $p$ 以概率 $\rho/p$ 独立纳入的素数乘积。以下 $B$ 趋向无穷。$d\le B^{15}$ 是任一指定正整数，各 $p$ 为模 $d$ 的单位。

取 $B^{-1/2}\le a\le1$。**只在 $a<\log p/B\le4$ 这段**，把选中的素数替换成强度 $\rho\,dt/t$ 的 Poisson 点 $t\in(a,4]$，每点独立附一个均匀的模 $d$ 单位类。对任意固定 $D$，可使至少 $1-O_D(B^{-D})$ 的概率下，两边选中点一一配对，余类相等、个数相等、坐标误差的绝对值之和 $\le B^{-D}$。低段保留原有离散变量及其独立性。该结论对每个 $d$ 一致，无需同时对齐不同模的余类。

证明时先将大段的 Bernoulli 指示改成均值 $\rho/p$ 的 Poisson 计数，总变差 $\ll\sum_{p>\exp(\sqrt B)}p^{-2}$。再把 $(a,4]$ 切成长度 $\le B^{-D-3}$ 的 $O(B^{D+3})$ 个小格。由 [Siegel–Walfisz 定理，Tao Notes 2，Exercise 64](https://terrytao.wordpress.com/2014/12/09/254a-notes-2-complex-analytic-multiplicative-number-theory/)，去素数幂后分部求和，对大段内任意区间 $J$ 和单位类 $r$ 有
$$
  \sum_{\substack{p\equiv r\bmod d\\(\log p)/B\in J}}\frac{\rho}{p}
    =\frac{\rho}{\varphi(d)}\int_J\frac{dt}{t}+O_A(B^{-A})
$$
对任意固定 $A$ 成立。确实 $d\le (\log p)^{30}$，$\log p\ge\sqrt B$，所以 Stieltjes 积分中任意固定的幂次损失可先在素数定理中吸收。这里用绝对误差。把每个小格和余类上多出的强度作为独立稀薄过程，所有格和余类上的误差总和取 $A$ 足够大后小于 $B^{-D-1}$。配对后点数为 $O(B)$ 以外的概率小于任意固定负幂，因为均值为 $O(\log B)$。这就得到所需耦合。

只要大段非空，条件于其计数，随机排序后的第一点 $V$ 独立于其余点。它的坐标密度及余类分布为
$$
 k_a(v)=\frac{1_{a<v\le4}}{v\log(4/a)},\qquad r_V\sim\operatorname{Unif}((\mathbb Z/d)^\times).
 \tag{P1}
$$
有 $\|k_a\|_\infty+\operatorname{Var}_{\mathbb R}(k_a)\ll 1/a$。给定其他点后，对加上常量的总对数用至多固定多项式个区间分类，任一区间边界处宽 $B^{-D}$ 的概率由 (P1) 求和控制。只要 $D$ 先取得足够大，由耦合得到的**全部格和余类绝对误差之和**小于任意指定负幂。这对每个给定平移一致，只需大段非空。在空事件上低段保留原值。

## 2　通道的直接 Schur 界

令 $S$ 中各素数以概率 $1/p$ 独立出现，给定 $S$ 后公平选择子集，乘积记 $b$。$I=[1/2,3]$，细格长 $\delta_B\asymp B^{-11/10}$，细分固定 $m$ 个等长粗格，输出格 $A$ 为细区间乘一个模 $d\le B$ 的单位类。每格测度 $\mu=\delta_B/\varphi(d)$。对 $|z|=1$ 定义
$$
 U_d^z h(A)=\mu^{-1}\mathbb E[h(S)z^{\Omega(b)}1_{\{(\log b/B,b\bmod d)\in A\}}].
$$
输出取该格测度下的 $L^2$ 范数。写 $P_{\rm av}$ 为余类平均，$P_m$ 为粗区间平均。则
$$
 \begin{split}
 \|U_d^1\|&\ll1,\qquad
 \|(1-P_{\rm av})U_d^1\|\ll B^{-1/40},\\
 \limsup_{B\to\infty}\|(1-P_m)U_1^1\|&\ll m^{-1/10},\\
 \|U_d^z\|&\ll B^{-1/40}
       +\exp\left[-\tfrac18(1-\Re z)
          \sum_{P_0<p\le\exp(B^{.4})}\frac1p\right]\qquad (|z|=1).
 \end{split} \tag{P2}
$$
最后一行在 $z=-1$ 时为 $O(B^{-1/40})$。一般固定 $z\ne1$ 给任意 $\kappa<\min(1/40,(1-\Re z)/20)$ 的 $O_z(B^{-\kappa})$。这里的投影范数是直接估计，未声称它们在 $z\to1$ 时一致趋零。

**共同的一步。** 平方 $U_d^z(U_d^z)^*$。两个公平拆分的乘积按 JD 引理 7.2 耦合成 $CE_1,CE_2$，三者 $C,E_1,E_2$ 独立且均为 $\nu_{1/4}$。在每个素数上把互斥的三个命中类别替换成三个独立命中，总代价 $O(1/P_0)$。即使把格积分核逐点除以 $\mu^2$，损失也只有 $O(B^5/P_0)$。公共部分的相位抵消。令
$$
 p_C^z(A)=\mathbb E_E z^{\Omega(E)}
  1_{\{(\log(CE)/B,CE\bmod d)\in A\}},\qquad E\sim\nu_{1/4}.
$$
平方后的核为 $\mu^{-2}\mathbb E_C[p_C^z(A)\overline{p_C^z(A')}]$，略去上述耦合误差。均匀地
$$
       \mathbb E_C |p_C^z(A)|\le\Pr(CE\in A)\ll\mu
$$
由 $CE$ 与 $\nu_{1/2}$ 的同一耦合及单端上界 (P4) 得出。取 $D$ 为恒等或上述任一平均投影的补。对前一因子有 $\mathbb E_C |Dp_C^z(A)|\ll\mu$，后一因子按格求和，列估计由共轭对称自动取得。因此 Schur 给
$$
       \|D U_d^z\|^2
       \ll \sup_C\sum_A|D p_C^z(A)|+B^5/P_0 .                      \tag{P3}
$$
$C$ 遍及该离散公共乘积的全支撑。取恒等，右侧总质量至多 1 再加小量，得第一界。

**余类平均。** 对 $E$ 取 §1 的 $a=B^{-.2}$。大段空的概率 $(a/4)^{1/4}\ll B^{-.05}$。其余情况下 (P1) 使每个细格内余类均匀，整个余类投影误差只剩空事件的两倍及耦合误差。代回 (P3) 并开平方即得。

**对数粗化。** 取 $d=1,z=1$，$a\in(0,1]$ 暂时固定。大段空的概率 $\ll a^{1/4}$。否则按 §1 只留第一点待平均，给定其余点后总对数的密度为 $k_a$ 的平移。任一固定粗格分割的宽度记 $\Delta=|I|/m$。该密度在 $I$ 上与各粗格平均的 $L^1$ 差至多 $\Delta\operatorname{Var}_{\mathbb R}(k_a)\ll\Delta/a$，因为每个粗格内的积分误差至多格长乘局部变差。再按细格积分只会减小误差。故 (P3) 的上极限 $\ll a^{1/4}+\Delta/a$。取 $a=m^{-4/5}$ 即得 (P2)。

**相位。** 取 $a=B^{-.2}$，将 $E$ 中 $\log p\le B^{.4}$ 的小段乘积记 $E_s$。大段非空时只留下第一点与小段待平均。其余类均匀，第一点自身恰乘常数 $z$。小段给平移 $H=(\log E_s)/B$，且 $\mathbb E H\ll B^{-.6}$。在所有格上合计，去掉该平移但保留其相位的代价至多
$$
       \mathbb E\|k_a(\cdot-H)-k_a\|_1
                \le\operatorname{Var}(k_a)\mathbb E H\ll B^{-.4}.
$$
此时可独立求小段相位均值，其模为
$$
 \prod_{P_0<p\le\exp(B^{.4})}\left|1+\frac{z-1}{4p}\right|
 \le \exp\left[-\tfrac14(1-\Re z)\sum_{P_0<p\le\exp(B^{.4})}p^{-1}
                                     +O(1/P_0)\right].
$$
加上空事件再用 (P3)，得到最后一界。每个平移和剩余类乘子上都一致，无需把空事件的概率乘以格数或模数。

## 3　直接构造全部局部密度

下面证明存在与 $d$ 无关的非负光滑 $f_{\rho,B}$，使任意 $J\subset[B^{-.1},3.2]$ 区间与单位类 $r\bmod d$，$d\le B^{15}$，都有
$$
 \Pr_{\nu_\rho}\{\log n/B\in J,\ n\equiv r\bmod d\}
   =\frac1{\varphi(d)}\int_J f_{\rho,B}(s)\,ds+O(B^{-100}).           \tag{P4}
$$
而且 $f_{\rho,B}(s)\ll s^{\rho-1}$ 在所用范围内成立，在 $(0,4)$ 内每个正紧区间上连同每个固定阶导数收敛到
$$
       f_\rho(s)=\frac{e^{-\gamma\rho}s^{\rho-1}}{4^\rho\Gamma(\rho)} .
$$
需要处理更小的负幂误差时，按同样方法加深耦合精度和末端平滑精度即可。

取 $a=B^{-1/2}$。按 §1 保留低段的精确总对数 $W=\sum_{\log p\le aB}1_{\{p\ \mathrm{选入}\}}\log p/B$，高段改成强度 $\rho\,dt/t$ 的 Poisson 点，其坐标和记 $V_a$。低段指数矩满足
$$
 \mathbb E e^{W/a}
 \le \exp\left(\rho\sum_{\substack{p\in\mathcal P\\\log p\le aB}}
              \frac{\exp((\log p)/(aB))-1}{p}\right)\ll 1.
$$
故 $W>B^{-.4}$ 的概率 $\ll e^{-B^{.1}}$。在其余事件上，若总对数落入所用区间，高段一定非空，余类条件概率恰为 $1/\varphi(d)$。取 §1 的 $D=220$，坐标错位引起的边缘误差可由第一点的有界密度控制，任一边缘宽 $B^{-220}$ 的代价 $\ll a^{-1} B^{-220}$。不需要区间具有最小长度。

写 $F_a$ 为 $V_a$ 的分布函数。零点有原子 $(a/4)^\rho$。对任意有界 Borel 函数 $h$，依点数展开 Poisson 级数并标记一个点可得
$$
 \mathbb E[V_a h(V_a)]=\rho\int_a^4\mathbb E h(V_a+t)\,dt .
$$
故 $V_a$ 在 $0<s<4$ 上的密度有精确形式
$$
        k_{\rho,a}(s)=\frac{\rho}{s}F_a(s-a).                       \tag{P5}
$$
在 $s<a$ 处为零。$s=a$ 的单点取值对积分无影响。由大于 $s-a$ 的点必须全部缺席，$F_a(s-a)\ll s^\rho$ 在 $a\le s<4$ 上成立，故 $k_{\rho,a}(s)\ll s^{\rho-1}$。

令 $a\downarrow0$，$V_a$ 单调耦合到 $(0,4]$ 上同一过程的点和 $V_0$，删去段的期望为 $\rho a$。$V_0$ 无原子，因为任意 $(b,4]$ 中有点时有连续密度，无点概率 $(b/4)^\rho$ 趋零。故 $F_a$ 一致收敛于连续的 $F_0$。由 (P5) 得 $k_{\rho,a}$ 在正紧区间上一致收敛到 $\rho F_0(s)/s$，并有 $F'_0(s)=\rho F_0(s)/s$。由
$$
    \mathbb E e^{-tV_0}
      =\exp\left(\rho\int_0^{4t}\frac{e^{-u}-1}{u}\,du\right)
      \sim e^{-\gamma\rho}(4t)^{-\rho}
$$
与密度 $c\,s^{\rho-1}$ 的拉普拉斯首项 $c\Gamma(\rho)t^{-\rho}$ 比较，即得常数。这里 $\int_0^x(1-e^{-u})\,du/u=\log x+\gamma+o(1)$ 也由分部积分及 $\Gamma'(1)=-\gamma$ 直接得到。

对固定正紧区间和任一固定非负整数 $j$，当 $a$ 足够小时，(P5) 可在此紧区间反复微分 $j$ 次。具体地，对表达式中出现的 $F_a(s-a)$ 用 $F'_a(s-a)=k_{\rho,a}(s-a)$，每递推一次只向左平移 $a$，只须区间左端大于 $(j+2)a$。故各阶导数在该紧区间上一致收敛到对应极限导数。这样避开了 $s$ 靠近 $a$ 时单个有限 $B$ 的微分问题。

先在 $0<s<4$ 取
$$
       g_{\rho,B}(s)=\mathbb E[1_{\{W\le B^{-.4}\}}k_{\rho,a}(s-W)]
$$
并以零延拓。$W$ 取精确离散值，未用其极限近似。在 $[B^{-.1}/2,3.3]$ 上 $s-W\asymp s$，故 $g_{\rho,B}(s)\ll s^{\rho-1}$。取一个支撑在 $[-B^{-180},B^{-180}]$、非负且积分为 1 的光滑卷积核，和 $g_{\rho,B}$ 卷积得到 $f_{\rho,B}$。区间积分只改变两个宽 $2B^{-180}$ 的端带，其总量 $O(B^{-179})$。每个正紧区间上的导数极限由上段、$W\le B^{-.4}$ 和低段尾界保持。于是 (P4) 得证。取 $J$ 为 §2 中的任一细格，结合 $\mu\gg B^{-2.1}$，立得所用的单端上界。

## 4　原系数、实频率与余项

令 $Q_{\rho,B}=\prod_{p\in\mathcal P}(1-\rho/p)$，$A_0$ 与 JD 第 15 页一致。对 $n\le\exp(3.2B)$ 且为平方自由、所有素因子在 $\mathcal P$ 的整数，有
$$
 \nu_{1/2}(n)= Q_{1/2,B}\,\frac{2^{-\omega(n)}}{n}
                   \prod_{p\mid n}(1-1/(2p))^{-1},\qquad
 A_0(n)=\beta_B\,B\,n\,\nu_{1/2}(n)(1+O(B/P_0)),
$$
$$
       \beta_B=\frac{(\log P_0)\sqrt R}{B Q_{1/2,B}}\ \longrightarrow\ 2 .
$$
最后一个极限用 Mertens 积 $Q_{\rho,B}\sim(4R)^{-\rho}$。$n=1$ 同样成立。在其余整数上两边同时为零。于是 JD (3.5) 得到。$\Pr_{\nu_\rho}(\log n/B\le\delta)$ 至多大于 $\max(P_0,e^{\delta B})$ 的点全部缺席的概率 $\ll(\delta+1/R)^\rho$，即 JD (3.4)。

取
$$
                m_B(s)=\beta_B f_{1/2,B}(s).
$$
它在正紧区间上连同固定阶导数收敛于 $e^{-\gamma/2}s^{-1/2}/\Gamma(1/2)$。对 $0.9B\le\log X\le 2.2B$、$q\le B^{15}$、$(u,q)=1$、$|\xi|\le B^{14}$，紧支撑光滑 $w$，用上式将
$$
   \sum_n A_0(n) w(n/X)e(un/q+\xi n/X)
$$
化为 $\beta_B B X$ 乘 $\nu_{1/2}$ 对函数 $H(s)=t w(t)e(\xi t)$ 及相位 $e(un/q)$ 的期望，$t=e^{Bs}/X$。乘积校正代价 $O_w(X B^2/P_0)$。对每个单位类将 (P4) 分部求和，$H$ 的总变差 $\ll_w1+|\xi|$，因为更换单调变量 $s\mapsto t$ 不改变总变差。所有余类合计的估计误差
$$
        O_w\big(X B\,q(1+|\xi|) B^{-100}\big)=O_w(XB^{-70}).
$$
主项用 $\sum_{r\bmod q}^{*}e(ur/q)=\mu_{\rm Mob}(q)$ 与 $ds=dt/(Bt)$ 化为
$$
  X\frac{\mu_{\rm Mob}(q)}{\varphi(q)}
       \int w(t)m_B(\log(Xt)/B)e(\xi t)\,dt .
$$
这给出 JD (3.2) 所需的形式与余项。常数只用 $w$ 的固定支撑、上确界范数和一次变差。§3 已给 (3.3)。$m_B$ 在所用的正紧区间上有全部固定阶导数界，可直接用于 JD 第 60 页 (8.7) 前的 Schwartz 估计。

## 5　用途与先例边界

随机整数的素因子与尺度不变 Poisson 点的配对见 [Arratia，2013](https://arxiv.org/pdf/1305.0941#page=1)，其摘要陈述全局配对与插入、删除代价。这里用的是独立 Bernoulli 部件，从对数至少 $\sqrt B$ 的地方开始按指定单位类配对，低段完全保留，可给极短格的绝对误差。用局部大素数平均替代完整 Selberg–Delange 展开，靠的是 JD 的特殊支撑 $B^{1000}<p\le e^{4B}$、固定幂次的模和频率以及只需局部密度的用途。这里没有推出无粗糙限制的一般 Selberg–Delange 定理。原 JD §3.2 的降权上筛、§6 的稀疏行二阶矩和 §9 的抽样仍要独立使用。
