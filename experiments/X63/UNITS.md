# X63　逐个固定共同最大公因子，保持相对精度

2026-12-16 [B]。状态 [推过]。沿 [MIX](MIX.md) 与 X59 所用 JD 的有限尺度估计、Dirichlet GRH 的特征素数和。此处保持原 $P_0=B^{1000}$、原 360 层、原删去素数段。主特征独立证明在 [AUDIT](AUDIT.md)。原文引用范围见 [sources.json](sources.json)。

## 1　统一命题

令 $L=\log N$、$t=\lfloor\sqrt{\log L}\rfloor$、$M=t!N$，与 MIX 原式一致。写
$$
 \mathcal P=\{L^{83}<p<\exp(5L^{.09}):p\ {\rm prime},\ p\nmid N\},
\quad R(n)=n\prod_{p\in\mathcal P}p^{-v_p(n)} .
$$
选择任意 $d\mid N$，置
$$
            X=N/d,\qquad \log X\ge L^{1/3},\qquad \kappa=\varphi(X)/X.
$$
对 $y=N+\sigma n$ 的两种符号，条件 $(n,N)=d$ 与 $(y,N)=d$ 等价。对 $G=A(R(n))\zeta_1^{\Omega(n)}$、$F=B(R(y))\zeta_2^{\Omega(y)}$，$A,B$ 任意模长至多 1 的变化标签，$\zeta_i$ 为固定单位相位。$P$ 仍取 MIX (1) 在 $[1,N]$ 上的原公因子投影。则
$$
 \boxed{
 \frac1{\varphi(X)}
   \sum_{(n,N)=d}\phi(n/N)\,
   \left(G(n)F(y)
       -1_{\zeta_1=\zeta_2=1}\,PG(n)PF(y)\right)=o(1).}              \tag{U1}
$$
$\phi$ 的支撑按 MIX 固定，任意附加固定剩余类 $n\equiv a\bmod m$ 也成立。误差对全部 $d,A,B$ 一致。若区间固定有正长度，且剩余类中确有互素样本，上式可改为按此组真实样本数平均。它也适用于任意指定的一族合格公因子，以各组真实质量作加权平均。特别地，只取 $(n,N)=1$ 时，按原样本的密度 $\varphi(N)/N$ 归一仍成立。若 $N$ 含适当的大因子，所取单组的原密度甚至可低至 $\asymp X\kappa/N$，其中 $X$ 仅有 $\exp(L^{1/3})$ 的量级。

若 $d$ 中含删去段的素数，按这里的定义这些素数整除 $N$，故保留在 $R$ 内。如果改用连这些素数都删掉的版本，较少的读数仍是当前 $R$ 的函数。投影比较针对各指定标签重新计算即可。

## 2　约化和整数样本

令 $n=du$，$y=d(X+\sigma u)$，$G_d(u)=G(du)$，$F_d(u)=F(du)$。$u$ 只取 $(u,X)=1$，记其指示 $\mathcal C(u)$。对于每个 $p\in\mathcal P$ 有 $G_d(pu)=\zeta_1 G_d(u)$、$F_d(pu)=\zeta_2 F_d(u)$。$P_d$ 为原公式中把 $(N,M)$ 换为 $(X,t!X)$ 的投影，精确有
$$
         (du,M)=d(u,t!X),\quad
         PG(du)=P_dG_d(u),\quad PF(du)=P_dF_d(u).                    \tag{U2}
$$
每一个原公因子组中的整数都必为 $d$ 的倍数，故空组约定也一致。原固定模条件若非空则化为 $u$ 在一条模 $m/(m,d)$ 的固定剩余类上。

对任意长度为 $H$ 的连续整数段，
$$
      \sum\mathcal C(u)=\kappa H+O(\tau(X)).
 \tag{U3}
$$
若另限 $u$ 在一个与 $X$ 互素的模 $q$ 的指定类中，则主项为 $\kappa H/q$，误差仍为 $O(\tau(X))$。两式均由 $\mathcal C(u)=\sum_{e\mid(X,u)}\mu(e)$ 直接得到。固定模 $m'$ 不一定与 $X$ 互素时，若类值被 $(m',X)$ 的某个素数整除则没有解，否则主项为
$$
      \frac{\kappa H}{m'}\prod_{p\mid(m',X)}(1-1/p)^{-1}.
$$
这些公式在 $H\ge X^{1/2}$ 时有相对 $o(1)$ 误差，因 $\tau(X)=X^{o(1)}$ 且 $\kappa^{-1}\ll\log L$。

## 3　带条件的两轮 CRT

每次放大仍按原 $L$ 取 $.084<\delta_i<.089$、$B_i=\lfloor L^{\delta_i}\rfloor$ 和 $T_i=\lfloor B_i^{.32}\rfloor$。所有放大系数都加 $(abc,N)=1$，即便此时 $Q$ 只保证为 $X$ 的倍数。原要求 $(abc,Q)=1$ 一并保留。用到的辅助素数满足 $p>L^{83}$。令 $P_{\min}$ 为所有所用段的最小下端。删掉 $p\mid NQ$ 的一次、二次命中及额外根，其总损失仍由
$$
       \sum_{p\mid NQ,\ p>P_{\min}}1/p\ll L/P_{\min}
$$
及 X59 AMPLIFY §4 的 $O(TBL/P_{\min})$ 控制。前者包括 $p\mid N$ 而 $p\nmid Q$，在这些素数上还需恢复模型中可能漏读的 $c$。如果原 $K$ 仍读取了被删素数的商信息，先在条件样本中剔除任一参与候选命中的事件。$p\mid X$ 时由于 $Q$ 为 $X$ 的倍数且输入为单位，端点和额外商都不可能被 $p$ 整除。$p\mid N$ 而 $p\nmid X$ 时可与其他非禁用段一起先做 (U3) 的 CRT，再以相同的倒数和并界删去。后续模型补回时一并支付。这样真实记录只对与 $X$ 共素的模使用 (U3)。

此处需要比 X59 记下的 $O(B^4)$ 更具体的候选计数，直接用 JD 第 39 页第 1–5 行。任一有效端点的辅助素因子数至多 $(1+2\tau)\ell$，$\ell=\log(B/\log P_0)$。一对端点选出两子集就决定 $a,b,c$，全块候选数至多
$$
 C T^2 2^{2(1+2\tau)\ell}
          \ll B^{.64+2(1+2\tau)\log 2}\ll B^{2.1}.                  \tag{U4}
$$
取 JD §6 所需充分小的 $\tau\le.01$ 即可，端点含平方时总点数界仍成立。无效端点可以一概不问第二轮。对固定有限组尺度，第一和第二轮每素数询问的类总数可用 $O(L^{.187})$ 控制，因为 $.089\cdot2.1=.1869$。令
$$
     J_0=\big\lfloor{\log X}/{(1000 L^{.09})}\big\rfloor,\qquad
     \Lambda\ll L^{.187}\log L=o(J_0^{.8}).
$$
最后一式用 $.8(1/3-.09)>.187$。采用 X59 MARTINGALE §§4–5 的正清单和 $J_0$ 阶截断容斥。模型尾至多
$$
       O\big(e^{2\Lambda}\Lambda^{J_0}/J_0!\big)
                      =O\big(\exp(-cJ_0\log J_0)\big).
$$
真实区间的每份矛盾外清单由 (U3) 与独立模型的概率相差 $O(\tau(X)/(\kappa H))$。全部清单的误差
$$
   \ll \frac{\tau(X)}{\kappa X^{1/2}}
              (1+2e^{12L^{.09}})^{3J_0+3}=O(X^{-1/3}).
$$
故模型转移的误差比分母的任何固定对数负幂都小。此处只改变了候选数与截断次数，JD 的 $P_0$、筛估计、正则网格和两端点模型完全保留。$Q/X$ 在迭代中会增长，但在每层 $Q$ 与本层基准 $X_i=X\prod_{\nu<i}T_\nu$ 的比例仍属固定正紧集。

## 4　保持互素样本的增长

放大输入和 (A3) 的归一化统一从 $X_i$ 改为 $\kappa X_i$，只对 $\mathcal C=1$ 的整数求和。最初的鞅正交在该条件模型上完全相同，因 §3 的转移已经对 $\kappa$ 归一。以 $n_0=am$ 切开后 $\mathcal C(n_0)=\mathcal C(m)$，可在 Cauchy 的外层保留它，不可直接删掉。其分母估计仍是 $O(B/T)$，因为每个商区间长 $\gg X_i/(Te^{2B})\ge X^{1/2}$，无条件的 $K(m)$ 平均改为 (U3) 的条件平均。对角用条件版一阶矩，正下界和对角损失的比例均未改变。

换元后 $n'=b(Q+\sigma am)/c$，$n'+jQ=a(Q+\sigma bm)/c$，且 $Q$ 为 $X$ 的倍数、$abc$ 均为模 $X$ 单位。因此
$$
 \mathcal C(m)=\mathcal C(n')=\mathcal C(n'+jQ)
           =\mathcal C(u)\qquad(n'=u+i|Q|).
$$
$1\le u\le|Q|$ 的可用起点恰为 $\kappa|Q|$ 个。由 §3 的 CRT，$u$ 的条件平均上可使用 JD 的同一割范数估计、非负质量上界和端点逼近。翻面 $Q<0$ 时把位置反序。若 $\zeta_1\zeta_2\ne1$，X59 TWIST 在这一层即给出矛盾。

其余情形取 $Z_*=F_*HG_{B,v}$，无相位时 $F_*=F_d-P_dF_d$，非平凡共轭相位时 $F_*=F_d$。位置求和中的标签改为
$$
         z(t)=\mathcal C(t)Z_*(t)1_{0<t\le CY},\qquad Y=X_iT.
$$
从 $u$ 平均扩张到所有起点的做法保持有效，因为平移 $hD Q$ 不改变 $\mathcal C$。所得 (7) 及 (6) 用 $\kappa Y$ 为分母。Parseval 的全质量上界为 $4C+o(1)$，来自 (U3)。自相关展开后的绝对值仍为 $O(1)$，切去宽 $\epsilon Y$ 的边带仅损失 $O(\epsilon)+o(1)$，同样由 (U3)。因此至少固定比例的子位移 $hQ$ 给出下一轮的相关。所有子位移继续为 $X$ 的倍数。位置切分、360 层的有限分类以及乘积频率引理逐字适用，末端取 $M'=a_0 X$，$a_0$ 为固定有界正整数。得到
$$
  \frac1{\kappa Y}\int_{\|M'\theta\|\le A M'/Y}
       |\widehat{\mathcal C F_*H1_{(0,CY]}}(\theta)|^2\,d\theta
            \gg1,\qquad XL^{9.5}\le Y\le XL^{10.5}.                 \tag{U5}
$$
这里的 $Y$ 是全部 360 层的末端。重复乘积按有序路径计数。$\mathcal C$ 和 $F_*$ 都是所有路径通用的单个标签。

## 5　互素末端

按原证明化为每条进程的平方和
$$
 \frac{M'}{\kappa Y^2}\sum_{a\bmod M'}
    \left|\sum_{n\equiv a\bmod M'}
       \mathcal C(n)F_*(n)H(n)V(n/Y)\right|^2 .                    \tag{U6}
$$
平滑端带损失由 (U3) 控制。按 $(n,M')$ 分层，主特征贡献至多常数乘
$$
    \frac1{\kappa Y}\sum_{j\mid M'}
            \left|\sum_{(n,M')=j}
              \mathcal C(n)F_*(n)H(n)V(n/Y)\right|.
$$
令 $W$ 读这些和的共轭单位相位。因 $M'\mid t!X$，这仍是 $W((n,t!X))$ 的形式。采用 [主特征证明](AUDIT.md) 的 (A3)，无相位时 $F_*$ 在每个公因子组内准确中心化，$\mathcal C$ 也只读公因子。非平凡相位时由 (A3) 后的相位平均得到相同的 $o(1)$。旧权删去 $p\mid N$ 的损失至多 $O(\kappa^{-1}L/L^{83})=o(1)$。

非主部分用同一 $J$ 上的 $\omega_J/K$ 近似 1。条件二矩见 (A1) 的证明，由逐类 Cauchy，(U6) 的范数误差 $O(K^{-1/2})$。每个素数盒的 Mellin 分离同 MIX (7)，只是把 $1/(1+\omega_J(v))$ 换为 $1/K$，商标签多 $\mathcal C(jv)$。$q=M'/j$，商长度 $\le C'Y/(jP)<q$。非主素数和界 $\ll\sqrt P\log^2(2qP)\ll\sqrt P L^2$ 可用，因为 $q\le a_0X$，而 $P\ge e^{L^{.0893}}/2$。每盒特征均方根 $\ll_V \sqrt{Y/j} L^2$，共 $O(L)$ 盒，级和总贡献
$$
             \ll \frac{M' L^6}{\kappa Y}\sum_{j\mid M'}\frac1j
             \ll \frac{M' L^7}{\kappa Y}=o(1).
$$
所以 (U5) 不成立。无相位时再交换两端，将 $G_d-P_dG_d$ 也代入相同证明。由 (U2) 即得 (U1)。

## 6　概念边界与可再减小的尺度

这里的稀疏性来自保留下来的共同最大公因子。只给任意稀疏标签的密度一个下界并不保证能重复此证。关键是样本权在 $n_0,m,n',u$ 上完全相同，归一化无需经历 Cauchy 的平方损失。两数都是素数时一般位于 $d=1$ 组；(U1) 给该整组的相对误差，未给组内单个孤立行的相对误差。

$1/3$ 只用于两轮 CRT 预算。保留同一 $P_0$ 和 (U4)，若 $\log X\ge L^{.29}$，则 $J_0\gg L^{.20}$ 且 $\Lambda=o(J_0^{.95})$，仍可复用上证。若希望把 $P_0$ 改为更大的移动门槛，则需要另核 JD 的局部渐近、上筛、正则截断、行二阶矩和通道紧性。此稿的陈述不需要该调整。
