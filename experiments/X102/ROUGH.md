# 直接数粗整数上的同层合数对，省掉 Selberg 权

[B] [推过，条件证明]。用 [KERNEL (1)–(2)](KERNEL.md) 同一个显式函数 $K_{k_0}$ 和常数 $C_{k_0}$。无须将 [SELBERG](SELBERG.md) 的权带入未知量。代价是对粗筛深度再取一次极限。以下是可单独使用的前件，结论与 KERNEL 第 1 节相同。

## 1　同一厚窗里的一条非负计数上界

沿用 KERNEL 第 1 节的 N、$L=\log N$、$I=[1/3,2/3]$、$\rho=\varphi(N)/N$、$H=\lceil L^{12}\rceil$、A、B 和 a、$a'$ 的范围，额外只取 $6\mid h=a'-a$。仍有 $0<|h|<H$。令 $0<\xi<\min(\eta/10,10^{-5})$，$Z=N^\xi$。记
$$
  V_\xi=\prod_{p\le Z}(1-1/p),\qquad
  D_N^*(h)=\prod_{p\nmid N}
      \left(\frac p{p-1}\right)^2
      \left(1-\frac{2-1_{p\mid h}}{p-1}\right).                      \tag{1}
$$
这里 $p\nmid N$ 时 b 先限于单位类，两个坏根均在单位类上，$p\mid h$ 时它们相同。$6\mid h$ 避开了模三的空情况。$D_N^*(h)\ll\prod_{p\mid h}(1+C/p)$，因为 $p\nmid h$ 处偏离一只有 $O(1/p^2)$。令 $J=[B,2B)\cap NI/a\cap NI/a'$，$y=N-ab,y'=N-a'b$。取
$$
     Q_\xi(a,a')=\rho^2\sum_{b\in J,\ (b,N)=1,\ P^-(b)>Z}
                       (\log y)(\log y') K_{k_0}(y,y').
$$
假设
$$
 \boxed{\displaystyle
  \lim_{\xi\downarrow0}\limsup_{N\to\infty,\ 2\mid N}
   \frac1L\sum_{A,B}\frac{L^3}{ABH}
      \sum_{a,a'}[Q_\xi(a,a')-C_{k_0}|J| V_\xi D_N^*(h)]_+=0
             \quad\text{对每个固定充分小的 }\eta>0.}                 \tag{U}
$$
固定 $\xi$ 时，$V_\xi\sim e^{-\gamma}/(\xi L)$。由 SELBERG §3 末段的粗斜率对上界，归一化后的比较总量为 $O_\eta(1/\xi)$。例如对每个固定 $\eta$，沿足够小 $\xi$ 的相对正超额上极限为 $o_\eta(\xi)$ 即足够。取 $k_0=4$ 时，未知量只对两份各自至少有四枚不同素因子的合数计权，且两份素因子数必须相等。$a,a'$ 是普通粗整数，b 也只作整除检验。

**结论。** 在 Dirichlet GRH 和 (U) 下，$k_0=4$ 时有 [PAIRS §1](PAIRS.md) 的两个下界，分别引用 X89 和 X93 的归约。$k_0=3$ 时得到二元渐近。以下不使用 (P)、(S) 或 (K)。

## 2　单式和模型的校准

令 $z=H$，取 PAIRS §3 的 $w(y)=W_z1_{(y,P_z)=1}$。先固定一个非负光滑紧内形状 g，沿用 PAIRS (1) 中的 $\mathcal G$ 和 $c_g$。下列两次求和都在 $b\in J,(b,N)=1,P^-(b)>Z$ 上。记
$T_0=|J|V_\xi D_N^*(h)$，则
$$
 \begin{aligned}
  \sum_b w(y)w(y')&=T_0(1+O(\varepsilon_\xi))+O_\xi(B L^{-8}),\\
  \rho\sum_b\mathcal G(y)w(y')&= c_g T_0(1+O(\varepsilon_\xi))
                                      +O_{g,\xi}(B L^{-8}),         \tag{2}\\
  \varepsilon_\xi&\ll \exp(-c\xi^{-1}\log(1/\xi)).
 \end{aligned}
$$
相对误差常数与所选 g 无关。绝对误差可依赖固定 g 的支撑下端，先取 N 极限。这一区分对最后放开紧集重要。

第一行同时筛去 $p\le Z$ 的 $p\mid b$ 以及 $p\le z,p\nmid N$ 的 $p\mid yy'$。当 $p\le z,p\nmid N$ 时合计 $3-1_{p\mid h}$ 类，否则一类。$p>Z$ 且 $p\mid N$ 的附加剔除至多 $O_\xi(BN^{-\xi}+1)$ 行。对模数 $d\le N^{1/100}$，余项至多 $3^{\omega(d)}$。用 [Ford 定理 3.6](https://ford126.web.illinois.edu/sieve2023.pdf#page=38) 的筛基本引理，筛限 Z，水平 $N^{1/100}$。局部比例小于一，由 $3/p$ 支配，维数条件的常数一致。得筛后主项乘 $W_z^2$ 为
$$
      |J|V_\xi\prod_{p\le z,p\nmid N}
        \left(\frac p{p-1}\right)^2
        \left(1-\frac{2-1_{p\mid h}}{p-1}\right).
$$
$|h|<z$，截尾相对误差 $O(1/z)$，且 $D_N^*(h)\ll\log H$。由基本引理的 $s=1/(100\xi)+o(1)$ 得 (2) 第一行。

第二行先忽略 $p\mid N$ 对 b 的所有限制。若 $p\mid b,N$ 且 $\mathcal G(y)\ne0$，则 $p\mid y$ 迫使 $p\ge N^\tau$，其中 $\tau>0$ 由 g 固定。按 PAIRS §3.1 这类行只损固定幂。对 $p\le Z,p\nmid N$，坏类 $b\equiv0$ 总给 y 的单位类。若另有 $p\le z$，$y'\equiv0$ 的坏类在 $p\nmid h$ 时也给 y 的单位类，与前者不同。$p\mid h$ 时该类使 $p\mid y$，由 $p\le z<N^\tau$ 在 g 权下没有贡献。故可用局部比例
$$
                \frac{1+1_{p\le z,\ p\nmid h}}{p-1}
                        \qquad(p\le Z,\ p\nmid N).
$$
它同样严格小于一且由 $3/p$ 控制。关键是 $z<p\le Z$ 时，只筛 $b\equiv0$，这个条件始终给 y 的单位类，不需要 $\tau>\xi$。

任一平方自由 $d\le N^{1/100}$ 的坏类交，至多有 $2^{\omega(d)}$ 个对应的 y 类，全部是模 $ad$ 单位类。由 PAIRS (3)，未筛主系数为 $c_g a|J|/\varphi(a)$，乘上述比例的乘积。平方根余项求和至多 $N^{.51+o(1)}$。混合余项求和用
$\sum_{d\le N^{1/100},\ \mu^2(d)=1}2^{\omega(d)}/\varphi(d)\ll L^2$，
故总误差 $O_{g,\xi}(B L^{-10})$，$B\gg N^{.66}$。可用同一筛基本引理，乘回 $\rho W_z$。

比较局部乘子。对 $p\le z,p\nmid N$，有
$$
     \frac p{p-1}\left(1-\frac{2-1_{p\mid h}}{p-1}\right)
            =\left(\frac p{p-1}\right)^2
                       \left(1-\frac{3-1_{p\mid h}}p\right).
$$
对 $z<p\le Z,p\nmid N$，两主项的局部比是 $1-1/(p-1)^2$。$p\mid N$ 的因子由 $\rho$ 提供，$p>Z$ 的多余因子只损 $O_\xi(N^{-\xi})$。再用 $a/\varphi(a)=1+O_\eta(N^{-\eta})$，得 (2) 第二行。所有有限筛幂余量均可吸收 $W_z^2$。

## 3　按平方和恢复

沿用 KERNEL §§2–3。将 $V(b)$ 换成 $1_{P^-(b)>Z}$，先在每个长度 H 的小段内按 a 模 6 再分，Cauchy 至多多付固定因子 6。实际的 $v_b$ 在所选粗筛上恒被保留。固定有限个截断函数后，对角由 $O_g(BL^2)$ 控制。非对角在 (2) 中保持符号计算，KERNEL (6) 改为
$$
         Q_\xi(a,a')-C_{k_0}T_0+
           (e(\mathcal F,\delta)+O(C_{k_0}\varepsilon_\xi))T_0
             +O_{\mathcal F,\delta,\xi}(B L^{-8}).
$$
这里用完整合数核的非负性支配有限截断，$6\mid h$ 只为始终避免模三空情形。KERNEL (7) 的模型误差便换成
$O_\eta((e(\mathcal F,\delta)+\varepsilon_\xi)/\xi)$。按章节顺序，先对 $\eta,\xi,\mathcal F,\delta$ 固定取 N 上极限，再对固定 $\xi$ 耗尽指标并令 $\delta\downarrow0$。刚才确认了单式估计不需要紧支撑下端超过 $\xi$。最后用 (U) 令 $\xi\downarrow0$，$\varepsilon_\xi/\xi\to0$。余下恢复全部高层和双素下界的推导与 KERNEL 相同。
