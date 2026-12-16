# X65　两个大素数均可预先指定子集，余因子不含小素数

2026-12-16 [B]。状态 [推过]。依赖 Dirichlet GRH 及 [VISIBLE](VISIBLE.md) 所列输入。这里给出两处改变及其全部参数。对应的实测、反例和文献边界另列。JD 证明位置见 [sources.json](sources.json)，本稿的根耦合使用 JD 第 39–42 页的形状及 [LONG §3](../X65/LONG.md)。低素数使用 [X63 SIFT §§2–7](../X63/SIFT.md) 的有限恒等式和 [RESIDUE §§5–6](../X63/RESIDUE.md) 的三频率变换，下文改算所有幂次和归一口径。

## 1　可检验结论

设 $N$ 为任意趋于无穷的偶数，$\gamma_E$ 为 Euler 常数。取
$$
  L=\log N,\quad \epsilon=.001,\quad \tau=L^{-\epsilon},
  \quad \beta=.00002,\quad P_0=\exp(L^\beta),\quad P_*=N^{1-\tau}.
$$
固定内窗 $J\subset(0,1)$。允许从 $(P_*,N]$ 的全部素数中独立任取两组复权 $A(p),B(q)$，模长不超过 1。对 $s,t\in\{0,1\}$，
$$
 \begin{split}
   &\sum_{\substack{ap+bq=N,\;ap/N\in J\\p,q>P_*\ {\rm prime}\\
       P^-(ab)>P_0,\;(ap,N)=1}}
       A(p)B(q)(-1)^{s\Omega(a)+t\Omega(b)}\\
   &= |J|\,N\, e^{-2\gamma_E} L^{-2\beta}\mathfrak S(N)
      \left[
        1_{s=t=0}
           \left(\sum_{P_*<p\le N}\frac{A(p)}p\right)
           \left(\sum_{P_*<q\le N}\frac{B(q)}q\right)
          +o(\tau^2)\right],
 \end{split}                                                           \tag{R1}
$$
其中求和的 $a,b$ 为正整数，$P^-(1)=+\infty$，$\mathfrak S(N)=\prod_{p\mid N}p/(p-1)\prod_{p\nmid N}(1-1/(p-1)^2)$。误差对两组权一致。因 $p,q>\sqrt N$，从原输入 $n=ap$、$y=N-n=bq$ 可以唯一恢复 $a,b,p,q$。$(ap,N)=1$ 等价于 $(ap,bq)=1$，特别保证 $p\ne q$ 且 $(a,b)=1$。所有余因子均 $\le\exp(L^{.999})$。若取两组指示，且两组的素数倒数和各自 $\gg\tau$，则四种余因子奇偶组合都占 $1/4+o(1)$。

证明允许先看完整配对表再给每个大素数各放一个权。每个 $p$ 在所有重复出现的行中使用同一权。单侧权不能另读同一行上与之配对的素数。下文不强制某个余因子为 1。

## 2　低、中、远三段分开

令 $U=N,\ z=L^{83}$。固定 $N$ 充分大后 $z<P_0$。低素数 $S_0'=\{p\le z:p\nmid N\}$，中段 $S_1=\{z<p\le P_0:p\nmid N\}$，用
$$
    C_i(n)=\prod_{p\in S_i}1_{p\nmid n}\quad(i=0,1),\quad
    C(n)=1_{(n,N)=1}C_0(n)C_1(n).
$$
在本式及下文，把 $S_0'$ 简写为 $S_0$。设
$$
   \kappa=\varphi(N)/N,\quad
   \nu=\prod_{S_0}(1-1/p),\quad
   \theta=\prod_{S_1}(1-1/p),\quad
   \Delta_Q=\prod_{p\in S_0}(1-\nu_p(Q)/p),\quad
   \nu_p(Q)=1_{p\mid Q}+2\cdot1_{p\nmid Q}.
$$
每步位移 $N\mid Q,\ 1\le|Q|/N\ll L^{11}$。故中段全部素数不整除 $Q$。放大树上按 SIFT §7 保持 $J_0(Q)=\prod_{p\in S_0,p\mid Q}p/(p-1)\le C_*$，此处常量可逐层改变，与 JD 高尾常量分设。写 $J_1(j)=|j|/\varphi(|j|)$。由 SIFT (S2) 与 Mertens，
$$
 \kappa^{-1},\nu^{-1}\ll\log L,\quad
 \theta\sim83(\log L)L^{-\beta},\quad
 \Delta_Q\asymp\nu^2,\quad
 \Delta_{jQ}\ll\nu^2 J_1(j).
$$
$C$ 的单端密度为 $\kappa\nu\theta$，双端 $n,Q\pm n$ 的密度为 $(1+o(1))\kappa\Delta_Q\theta^2$。中段独立的相对误差为 $O(1/z)$。在 $Q=N$ 时，
$$
          \kappa\Delta_N\theta^2
                  \sim e^{-2\gamma_E} L^{-2\beta}\mathfrak S(N),        \tag{R2}
$$
因 $p\le P_0$ 的各因子恰为 $\prod_{p\le P_0}(1-1/p)^2$ 乘局部奇异级数，另有 $O(1/z)$ 相对差。$p>P_0$ 处 $\sum_{p\mid N,p>P_0}1/p\ll L/P_0$ 且 $\sum_{p>P_0}p^{-2}\ll1/P_0$。

远段 $\mathcal D$、$E(n)$、$W(n)$ 同 VISIBLE 及 ROOT，禁区下界 $D=\exp(2L^{.999})$。取标签 $G,F$ 如 (G2)，只将辅助带换为 $P_0<p<\exp(2L^{.68})$ 且 $p\nmid N$。置
$$
    b(F)=\frac{\sum_{u\le N} C(u)F(u)}{\sum_{u\le N} C(u)} .
$$
目标是对平滑内窗 $\phi$ 证明
$$
 \frac1N\sum_n C(n)C(N-n)G(n)F(N-n)\phi(n/N)
     =\kappa\Delta_N\theta^2
       \left[1_{\zeta_1=\zeta_2=1}b(G)b(F)\int\phi+o(\tau^2)\right]. \tag{R3}
$$
单端上界 $|b(F)|\ll\tau$ 由 (H4) 对非负 $C$ 给出。中心化 $F_*=F-b(F)$，或有相位时直接用 $F$，均满足 (G3)。预筛条件 $C$ 独立列在标签以外。

## 3　筛余条件与小记录

使用 VISIBLE 的 $B,T,32$ 层；这里只改变 $P_0$。中段比全部辅助素数更小。把每个 $p\le P_0$ 的 $O(T)$ 个端点及 $O(T^2B^{1.41})$ 个商根地址放进两轮记录。在 $p\le L^\sigma$ 处可直接问全部余类，$\sigma=.000001$，仍在每轮 $L^{.78}$ 界内。$p\mid N$ 的单位条件用 Möbius 展开，因 $\tau_2(N)=N^{o(1)}$，整段误差 $N^{-1/2+4k\gamma+o(1)}$ 不变。这里只对与 $N$ 互素的素数提出其他地址询问。辅助带中本来 $p\mid Q$ 的系数禁用，端点命中与未禁用模型的差按 LONG §3，至多多项式乘 $L/P_0$。在 $(u,N)=1$ 时 $p\mid Q,\ p>P_0$ 不能整除 $u+iQ$。商上也不会命中这些素数，因换元后分母和系数均与 $Q$ 互素。所有触及这些素数的候选先按真实条件排除，再按 LONG §3 恢复 JD 模型。

故 (H3)–(H4) 可在互素条件乘入后使用，主项多 $\kappa$。中段上对给定 JD 候选及低段记录，所有端点和商的模 $p$ 根分别为 $-iQ$ 和 $Q(B'/c-i)$，且 $A,B',c$ 的素因子均大于 $P_0$。两个端点总不相撞。每个商根与自己的两个端点也绝不相撞，故每个候选取中段的三次通过概率
$$
                 \prod_{p\in S_1}(1-3/p)
                          =\theta^3(1+O(1/z)).
$$
当需全部候选一起耦合，先按 ROOT §5 排除有理根相同的不同候选。一个商根与其他端点也不可能在有理数上相同，因 $(B',c)=1,c>1$。任意不同两根的交叉差除去 $Q$ 后为模长 $\exp(O(B))$ 的非零整数，故在中段发生模碰撞的素数倒数和 $\ll B/z$。无碰撞时单个素数的互斥命中可改为独立 Bernoulli，误差 $\ll (T+T^2B^{1.41})^2/p^2$。总耦合代价
$$
                 \ll (T+T^2B^{1.41})^2 B/z
$$
乘全部确定性矩阵质量平方仍 $<L^{-60}$。因此中段可视为每个端点、每个无序商候选各有独立通过位，均值 $\theta$，且独立于 JD 模型。这里只为无权矩阵界作耦合。对实际任意标签，仍先用割范数或正包络。

计数 $\ell=\log(B/L^\beta)=(\alpha-\beta+o(1))\log L$。复核变化如下。

* $h=(1-\log2)/2+.005\log2$，六因子单项的 $L$ 指数为 $-(1-6h)\alpha+(3-6h)\beta<-.05\alpha$。$\sup A(A)K(\ell_A)\ll B^{.32}$ 不变。JD 第二矩中 $B R_B^{-1.6\log2}=o(1)$ 因 $(1-\beta/.09)1.6\log2>1$。COMPACT 的耦合误差只会更小，最后的幂次条件同上。
* 站点合并后的 $L$ 指数 $-(2.24\log2-1.5)\alpha+(2.24\log2+.5)\beta<-.05\alpha$。$c$ 下尾节省 $(.5(1-e^{-.6})-.26\cdot.6)(\alpha-\beta)>.06\alpha$。
* JD 第二系数矩的 $B$ 损失指数 $\le.25+.75\beta/.09<.251$，Montgomery–Vaughan 归一乘子指数 $\le.5+.5\beta/.09<.501$。故大分母与次弧仍能取 $B^{-.14}/T$。相位估计 (P2) 中的小段倒数和换作 $(.4-\beta/\alpha+o(1))\log B$，$1/40$ 的节省仍成立。余项估计见 §5。

## 4　三根正包络与两种商权

在一层的原尺度 $X$ 上，假设与 (G4) 对应的量乘 $C(n)C(Q+\sigma_0 n)$ 后绝对值
$$
                         \gg\kappa\nu^2\theta^2\tau^2 .
$$
方向 $\sigma_0\in\{\pm1\}$。初始正权的鞅误差由 (H4) 提供 $\tau^2$，CRT 再按端点条件提供 $\kappa\Delta_Q\theta^2(1+O(1/z))$。故可选一个候选仍有同量级下界。在 Cauchy 外层保留 $C(m)|U_1(m)|$，分母 $V\ll\kappa\nu\theta\tau B/T$ 由单端版正包络给出。于是 (A3) 再以 $BT$ 归一的下界为
$$
                         \gg\kappa\nu^3\theta^3\tau^3 .              \tag{R4}
$$

取 SIFT §4 的非负平方权 $W_{\rm lo}(m)$。其局部素数为 $p\in S_0,5\le p\le L^\sigma,p\nmid Q$，概率上限 $1/(p-2)$，截断 $D_0=L^{4\sigma}$。这里的 $\sigma=.000001$ 只控制模数大小。则
$$
  C_0\le W_{\rm lo},\qquad
  W_{\rm lo}(m)=\sum_{b\mid m}\xi_b,\qquad
  b\le L^{8\sigma},\quad\sum|\xi_b|\le L^{16\sigma}.
$$
在 Cauchy 后的整个正平方中按下式换外层
$$
    C(m)|U_1(m)\mathcal H_1(m)|
      \ll 1_{(m,N)=1}C_1(m)W_{\rm lo}(m)[W(m)+\tau].
$$
对角忽略低中段指示，保留 $\sup W_{\rm lo}\le L^{16\sigma}$，由 GIANT §4 的单根平均界为 $O(L^{16\sigma} B^{.32}/T)=o(\kappa\nu^3\theta^3\tau^3)$。

对非对角 $n'=u+iQ,\ n'+jQ=u+kQ$，所有系数与 $N$ 互素，故 $(m,N)=1$ 等价于 $(u,N)=1$。两端的 $C$ 条件可原样移到两个新位置。固定一份候选，中段贡献 $\theta^3(1+O(1/z))$，远带贡献 $O(\tau^3)$。另按 SIFT (S9)，低段求平均恰给
$$
  \mathbb E C_0(n')C_0(n'+jQ)W_{\rm lo}(m)=\Delta_{jQ}W_j,\quad
   W_j=\sum_b \xi_b\prod_{p\mid b}\frac1{p-\nu_p(j)},\quad
   0\le W_j\ll\nu.                                                   \tag{R5}
$$
因为给定两个端点通过后，在模 $p$ 处商根命中概率为 $1/(p-\nu_p(j))$。均值上界及固定周期逼近由 SIFT (S5)–(S7) 给出。故三段的乘积加互素因子上界为 $O(\kappa\nu^3\theta^3\tau^3 J_1(j))$。JD 给每滞后 $\Sigma(j)/T\ll J_1(j)/T$；$J_1$ 各固定矩平均有界，故旧乘子替换、小滞后和位置矩形损失均可在 (R4) 的实际尺度上处理。正包络时保留 $W_{\rm lo}$ 的完整非负平方。

下一步用 VISIBLE §3 去 $W(m)-w_0$。只在此步、Bernstein 和 CUT 的幂次误差上允许忽略低、中段密度。具体地，先以不含 $C_i,W_{\rm lo}$ 的 JD 图定义度数与剪枝。对每条边的中心化权乘上给定小记录后固定的 $C_i$ 和 $L^{-16\sigma}W_{\rm lo}(m)$，模长至多 1。迹和端点算子界不变，恢复低权最坏损失 $L^{16\sigma}$。两处所需的严格余量为
$$
   .09\cdot.002-3\beta-16\sigma>0,\qquad
   \frac{.09\cdot.048-.32/1000-3\epsilon}{2}-3\beta-16\sigma>0.
$$
前项控制剪枝，后项控制 (V1)。因此损失 $o(\kappa\nu^3\theta^3\tau^3)$，除去 $w_0+\tau\asymp\tau$ 后保留下界 $\gg\kappa\nu^3\theta^3\tau^2$。

此时按 §3 的独立模型，把每个商的 $K(m)C_1(m)$ 一起换成 $k_B\theta$。给定端点类型及全部低段记录时，每个候选的这两个附根独立，且在所有不同无序候选之间独立；其中 $k_B$ 是原正则截断下 $K$ 的均值。可以把 JD 高尾留至此步以后。按 JD (5.12) 及 LONG §3，先把 $L^{-16\sigma}W_{\rm lo}$ 放在系数中，候选上界与条件方差和均不增加。故归一割误差 $\ll L^{16\sigma}B^{-.025}+L^{-20}$，足够因为
$$
        .09\cdot.025-2\epsilon-3\beta-16\sigma=.000174>0 .
$$
除去 $\theta$ 后下界为 $\gg\kappa\nu^3\theta^2\tau^2$。

接着用 VISIBLE §4 的整站点与浅 $c$ 限制替换，保留 $k_B$。所有新加项按正包络，JD (8.1) 的高尾 $O(e^{-c_3 C_{\rm tail}})$ 及总计数 $o(1)$ 损失，先乘 (R5)、两端中段的 $\theta^2(1+O(1/z))$ 和 (H4) 的 $\tau^2$，再以 $J_1(j)^2$ 的普通平均控制。保持 $C_{\rm tail}$ 固定充分大。若此处先用 $\sup W_{\rm lo}$，将无法在固定截断常量下控制误差。

## 5　保留小模掩码到余类投影

给定全部低、中段端点记录，展开 $W_{\rm lo}$。当 $b\mid m$，
$$
    B'\equiv vc\bmod b,\qquad v=n'/Q\bmod b .
$$
$Q$ 在这些模上可逆，通过两个端点条件后 $v,v+j$ 均为单位。此模只加在现在的潜在核上，真实端点标签仍任意。分别对每个 $b$ 比较割误差，最后乘 $\sum|\xi_b|$。CUT 的无符号平方包络可直接忽略该同余条件，所以 §3 和 VISIBLE 的 (G7) 仍有效。

对于总体双线性型，在按正包络去掉 $c$ 浅截断及互素限制后，按 RESIDUE §5 用
$$
       b^{-1}\sum_{\xi\bmod b}e(\xi(B'-vc)/b)
$$
作额外检测。三频率分别为 $\alpha_0,-\alpha_0+\xi/b,-j\alpha_0-v\xi/b$。按第三频率取弧，次弧和大分母的 Parseval 损失不变。对小分母 $k_0\le B^{.4}$，两端投影的模 $D'=|j|bk_0\le L^{.357}$。给定 $\xi,k_0$，把全部可能的既约分数及抬升一起嵌入模 $D'$ 的频率，逐端均无重复。确实第三频率由第一端及 $\xi$ 唯一给出，第二端与第一端为一一的反射平移。因此 RESIDUE (R6) 取 VISIBLE (P2) 的 $1/40$ 余量，得到
$$
      \ll_\eta\frac1{|j|}\sum_{k_0\le B^{.4}}\frac{D'}{\varphi(D')\varphi(k_0)}
               (B\delta_B+B^{-.025})
                 \ll_\eta B^{-.025+o(1)}/T .
$$
对 $\xi$ 取平均。此处允许 $(b,k_0)>1$。

按 RESIDUE (R7) 对第三分母延至无穷。尾界 $O_\eta(b^{3/2}B^{-.2}J_1(j)/T)$。对 $p\mid b$，平方自由的局部因子为 SIFT (S10)，
$$
  \frac1p\sum_{u,w\bmod p}r_p(u)r_p(w-u)r_p(-ju-wv)
       =\frac{S_p(j)}{p-\nu_p(j)},\quad
   r_p(0)=1,\quad r_p(u)=-1/(p-1)\ (u\ne0).
$$
这是三单位 $a',b',c'$ 满足 $a'=b'+jc'$ 及 $b'=vc'$ 的双正交计数。对给定 $c'$，$a',b'$ 都唯一且非零。其余素数贡献普通 $S_p(j)$。故逐 $b$ 得到的实核为 (G8) 乘
$$
      \prod_{p\mid b}\frac1{p-\nu_p(j)}
$$
及两端低中段通过掩码、整站点计数掩码。行列平方和界不变。按符号求回 $\xi_b$，得到 (G8) 乘 $W_j$ 和上述端点掩码。包括 (G7)、CUT 及第三分母尾在内的全部幂次误差可界为
$$
 L^{16\sigma} O_\eta\big(B^{-.025+o(1)}+B/\sqrt T
               +L^{12\sigma}B^{-.2+o(1)}+L^{-3}\big)
        =o(\kappa\nu^3\theta^2\tau^2).
$$
当两侧相位相乘为 $-1$，取零主矩阵，两个通道的 $B^{-.025}$ 分别相乘，再乘 $J_1(j)/|j|$，也被此界吸收。

实核的 $L^1$ 误差仍按 VISIBLE §5 顺序处理。此时 $W_j\ll\nu$，直接以 (H4) 和双端条件上界乘得 $O(\kappa\nu^3\theta^2\tau^2J_1(j))$。按 SIFT (S7) 以固定周期替换 $W_j/\nu$ 时，余量可在乘 $J_1(j)^2$ 后按普通平均任意缩小。恢复实际端点只须这两个正包络，未作低记录和实际标签独立的假设。

## 6　末端以相对密度归一

经固定有限特征和 Cauchy，把 $W_j$ 的 $\nu$ 提到前面，得到 (G10) 形式的单端能量，$Z=C F_*\mathcal H$，
$$
       \frac1{|Q|}\sum_{u\le|Q|}
        \left|\frac1T\sum_{\substack{i\in I\\i\equiv b_0\bmod D_1}}
                  Z(u+i|Q|)\right|^2\gg \kappa\nu^2\theta^2\tau^2 .
$$
对每次移动中长度 $\delta T$ 的边带，利用 (H4) 与 SIFT §6，均方损失
$$
   \ll\delta^2\kappa\nu^2\theta^2\tau^2
               +\kappa\nu\theta\tau/T+O_A(L^{-A}).
$$
非对角多出的 $J_1(h)$ 可用普通平均。故扩张到全部起点的能量有同一下界。去掉 $J_1(h)$ 太大者，因二阶平均有界，仍有固定正比例 $h\asymp T$ 给出连续窗的新相关，且 $J_0(hQ)\ll J_0(Q)J_1(h)$ 有逐层固定上界。参数分类与迭代同 VISIBLE。

末端测度取未经相对密度归一的原 $\mu=|\widehat Z|^2d\theta/Y_f$。总质量 $\ll\tau$，正命中质量 $\gg \kappa\nu^2\theta^2\tau^2=L^{-2\epsilon-2\beta+o(1)}$。原阈值 $L^{2\epsilon}/T$ 和比例下限 $L^{-2\epsilon}$ 分别只损失 $O(L^{-5\epsilon})$ 和 $O(L^{-3\epsilon})$，故仍取得 (G12) 形状及新的质量下界。对任意 $a_0\le L^{12\epsilon}$，$C(n)=1$ 保证 $(n,a_0N)=1$。平凡相位用 $N^{-1}\sum_{n\le N}C(n)F_*(n)=0$，负相位仍可用 VISIBLE §6，因标记段及相位消去段均包含在辅助删除带，$C$ 对此处倍乘不变。故主、非主以及端带总误差仍由 VISIBLE §6 的 $O(L^{-.016})$、$O(L^{-3})$ 和 $O(L^{-.008})$ 控制，均小于新的命中下界。这给出两侧的中心化估计。交换两侧再用 (R2) 处的准确密度口径，得到 (R3)。固定开区间的两条端带由同一双端正包络控制。

## 7　从筛余整数到任意大素数权

在 $n\le N$ 上，取 $f_A(n)=1_{P^+(n)>P_*} A(P^+(n))$。当 $C(n)f_A(n)\ne0$ 时 $n=ap$，$a\le\exp(L^{.999})$，且 $a$ 的素因子均大于 $P_0$。$E(n)=1$ 自动成立。$f_A$ 可由 $R(n)$ 读出，因为删去的素因子全都小于 $P_*$。如果把删除上端扩大至 $D$，此时 $R(n)$ 就是素数 $p$ 本身。在 $n\le C'N L^{11}$ 的全部证明工作域，仍有 $a\le D$，用闭上端保证这一说法。

对 $A_0\ge\exp(L^{.4})$，按 $p\le P_0$ 的整段容斥截至 $L^{.2}$ 阶并对 $p\mid N,p>P_0$ 作并界，得
$$
       \sum_{a\le A_0} C(a)=\kappa\nu\theta A_0+O_K(A_0 L^{-K})
$$
对任何固定 $K$。清单长度对数 $O(L^{.2+\beta})$，素数倒数和 $O(\log L)$，未查询大素数的总误差 $\ll A_0 L/P_0$。于是
$$
   \frac1N\sum_{n\le N}C(n) f_A(n)
      =\kappa\nu\theta\sum_{P_*<p\le N}\frac{A(p)}p+O(L^{-.6}).
$$
只须对 $A_0=N/p\ge\exp(L^{.4})$ 使用整段式，余下的素数倒数和 $\ll L^{-.6}$。若 $p\mid N$ 且 $p>P_*$，所漏至多 $1/P_*$。除以单端密度得 $b(f_A)=\sum A(p)/p+o(\tau)$，对 $|A|\le1$ 一致。两端直接代 (R3)，再用 $\Omega(a)=\Omega(n)-1$，得到 (R1)。


## 8　强制一侧真素数时，必须改变测试的量词

固定 $a=1$ 后，$p$ 唯一决定 $N-p$，从而唯一决定 $q=P^+(N-p)$。即使取这张子表的真实边际再相乘，仍可能把有符号主项判错几乎整个子表的量。确切地，令子表有 $m>0$ 行，每个 $q$ 的重数为 $w_q$，$w_*=\max w_q\le N^\tau$。按 $q$ 从小到大选前缀，取正负号 $B(q)$ 使 $|\sum w_q B(q)|\le w_*$。令 $A(p)=B(P^+(N-p))$，只在子表出现的 $p$ 上这样定义。则
$$
    \frac1m \sum A(p)B(q)=1,\qquad
    \left(\frac1m\sum A(p)\right)\left(\frac1m\sum B(q)\right)
                               \le (w_*/m)^2 .
$$
若 $m\gg N^{1-o(1)}$，右端趋零。此论断对任何有限的单侧函数图均准确。另一种可能是子表本身远比所期望的密度小，亦无法支持带正主项的统一结论。故下一步应只允许 $q$ 有任意权，$p$ 取固定平滑窗。此障碍与 (R1) 相容，因 $p\asymp N$ 一段的素数倒数和只有 $O(1/L)$。

运行 `python3 -B rough_test.py` 得 [rough_test.json](rough_test.json)。代码复用 [real_check.py](real_check.py) 的筛和整数八次根。在 $N/4<n<3N/4$ 取 $(\alpha,P_0)=(5/8,5),(6/8,7)$，大素阈值换作 $N^\alpha$，去掉 $(P_0,N^{1-\alpha}]$ 中不整除 $N$ 的所有素数幂。基准与迁移一共 10 组，126842 个两端命中逐行验证还原出的恰为两个不同素数，两个余因子互素。强制 $a=1$ 的 82722 个命中逐行验证上述构造。在未用于定法的 $N=1500058,\alpha=5/8$，筛余 63636 行，双大素 22842 行，强制 $a=1$ 剩 12386 行。$q$ 的最大重数为 6。构造的两侧符号边际均为 0，其配对乘积恒为 1。固定这些标签，只将子表以外的 $p$ 置零，回到原双端表时有符号和除以行数为 $12386/22842$。小规模的强制子表占比不代表主定理的渐近比例。

### 与单侧七带工作的关系

[Wren Aquila，Conditional results at N−p](https://hexagonmath.org/pdf/2611.00959v1) 第 1–2 页文本 L0–161 区分单个反射中心和固定平移，$N=p+aq$ 的结论另用反射双线性假设 RE。三份 [K1](https://zenodo.org/records/24915629)、[K2](https://zenodo.org/records/24891561)、[K3](https://zenodo.org/records/24925633) 的 Zenodo 原件本次页面不可达，读内部前例整理 notes/15-trajectory.md 第 5、58、63、72、135、146、154–157 行和 [稀疏化前例](../X60/SPARSE-SOURCES.md) 对照。依此记录 K1 给一侧真素数、另一侧余因子为七个指定带各一枚的渐近，K2 给固定 $\delta$ 的 $N^{1-\delta}$ 以内逐目标几乎全模普通分布，K3 给固定 $j\ge8$ 的下界。(R1) 保留两枚余因子，考察两组真大素数的任意矩形权，且两个余因子全部素因子均大于 $\exp(L^\beta)$。没有用 K1–K3 作为证明输入。
