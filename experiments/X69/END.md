# X65　稀疏放大末端的带速率投影与大素因子均值

2026-12-16 [B]。状态 [推过]。沿 [GIANT](GIANT.md)、[ROOT](ROOT.md) 的符号，本文只需 Dirichlet GRH、Mertens 及常规的整段同余计数。原文阅读范围见 [sources.json](sources.json)。

## 1　中心化在几乎全部样本上都保留上界

$L=\log N$，$\epsilon=10^{-11}$，$\tau=L^{-\epsilon}$，$t=\lfloor L^{20\epsilon}\rfloor$，$M=N t!$。取 $M'=a_0 N$，$a_0\le L^{12\epsilon}$，则 $M'\mid M$。有 $\log M=(1+o(1))L$，$\tau_2(M)=N^{o(1)}$，这里 $\tau_2$ 为约数函数。$M$ 与远带 $\mathcal D$ 互素。

设 $|F(n)|\le E(n)$，$PF$ 为 $1\le n\le N$ 内按 $(n,M)$ 的平均，$P^0F=PF\cdot 1_{(n,M)\le N^{.01}}$。对 $j\mid M,\ j\le N^{.01}$，互素展开给
$$
    \#\{n\le N:(n,M)=j\}=\frac Nj\frac{\varphi(M/j)}{M/j}
                                      +O(\tau_2(M)).
$$
对此组用 ROOT (H1) 的上界 $E\le W$，在互素展开中 $W(jv)=W(v)$，每个远带除数与 $M$ 互素。将 $W$ 展开为至多 $N^{2\gamma}$ 项，各项系数模长至多 1，得到
$$
    \sum_{\substack{n\le N\\(n,M)=j}}E(n)
           \le w_0\,\frac Nj\frac{\varphi(M/j)}{M/j}
                         +O(\tau_2(M)N^{2\gamma}).
$$
由 ROOT (H2)，$|P^0F|\ll\tau$。大组中 $n$ 为 $M$ 的某个 $>N^{.01}$ 的因子的倍数，故
$$
    \frac1N\sum_{n\le C N L^{11}}|PF(n)-P^0F(n)|
          \le C L^{11}\sum_{\substack{j\mid M\\j>N^{.01}}}\frac1j
                       \ll N^{-.009}.                              \tag{E1}
$$
中心化项对 $\mathcal P_*$ 中素数的倍乘不变，因它们与 $M$ 互素。$F-P^0F$ 在基准 $1\le n\le N$ 上对任何模长至多 1 的公因子权 $W_0((n,M))$ 的加权均值 $\ll N^{-.009}$。

## 2　标记段与尺度平移

置
$$
   a=L^{.03},\qquad b=L^{.2},\qquad h=L^{.02},\qquad
   \mathcal J=\{p:a<\log p<b,\ p\nmid N\}.
$$
此段包含在 $\mathcal P_*$ 内，且避开所有放大所生的旧权。令 $|U|\le 2$，$U(pv)=\zeta U(v)$ 在 $\mathcal J$ 上成立。令 $0<Y_0$ 满足 $|\log(Y_0/N)|\le h$，$V$ 支撑于 $[L^{-.001},C]$，上确界和总变差均 $\ll L^{.001}$。则
$$
    \frac1{Y_0}\sum_n U(n)V(n/Y_0)
     =\left(\int V\right)\frac1N\sum_{n\le N}U(n)+O(L^{-.008}).       \tag{E2}
$$

证明沿 [SIFT §9](../X63/SIFT.md)。用
$$
        \mathfrak m(n)=\sum_{p\in\mathcal J,\ p\mid n}
                         (1+\omega_{\mathcal J}(n/p))^{-1}
$$
替代 1。无标记的整数密度 $\ll L^{-.17}$，用第一轮容斥到 $\lfloor L^{.4}\rfloor$ 项，素数乘积至多 $\exp(O(L^{.6}))$，倒数和 $O(\log L)$，主上界 $\prod_{p\in\mathcal J}(1-1/p)\ll a/b$。平方损失 $\ll e^{-a}$。两者对 $Y_0\ge N^{1/2}$ 足够。令 $n=pv$ 得
$$
      \zeta\int V(s)\sum_v\frac{U(v)}{v(1+\omega_{\mathcal J}(v))}
          k(\log(Y_0s/v))\,ds,\qquad k(x)=1_{a<x<b}/x
$$
作为主表达式。素数定理与一次分部求和的误差 $\ll_A L^{.001} b a^{-A}$，删去 $p\mid N$ 的损失 $\ll L^{1.001}e^{-a}$。可取 $A=20$。$\log(Y_0s/N)$ 的模 $\le 2h$，核的一范数改变量 $\ll h/a$。$v>N^{1/2}$，以 $1/v$ 加权的离散绝对差也 $\ll h/a+N^{-1/3}$，故替换成 $\log(N/v)$ 后的损失 $\ll L^{.001}h/a\ll L^{-.009}$。剩余常数不依赖尺度和 $s$。

识别常数时另取 $Y_0=N,\ V=1_{[L^{-.03},1]}$。这一个测试左端更小，$\log s=O(\log L)$ 仍成立，且上确界、变差均有界。上面的误差对它可取 $O(L^{-.01})$，舍弃 $n<N L^{-.03}$ 仅损失 $O(L^{-.03})$。乘回原 $\int V$ 即得 (E2)。同一论证给 $V=1_{(0,1]}$ 的版本，先截到 $L^{-.03}$ 即可。

## 3　主特征

写 $\mathcal H(n)=\prod_{p\mid n} h_p$ 为所有旧权的乘积。先舍去 $p\mid N$ 的部分，所改行数除以 $Y_f$ 至多 $O(L/L^{83})$，在全局 Fourier 均方中按 Parseval 只需一次此上界。其余 $h_p\ne1$ 均在 $\mathcal P_*$，$\log p\le4L^{.005}$，而
$$
                  \sum_p|h_p-1|/p\ll 1.
$$
原因是各个 $G_{B,v}$ 的贡献不超过 $(v/(2B))\sum_{p\le e^{4B}}\log p/p=O_v(1)$，总个数固定。

取任意 $W_0$ 只读 $(n,M)$ 且模长至多 1。令 $U(n)=W_0((n,M))F_*(n)$，平凡相位时 $F_*=F-P^0F$，双负相位时 $F_*=F$。它在所有 $\mathcal P_*$ 素数下有倍乘因子 $\zeta=1,-1$。因此
$$
         U\mathcal H=U*\alpha,\quad
         \alpha(p)=\zeta(h_p-1),\quad
         \alpha(p^k)=0\ (k\ge2),\qquad \alpha(1)=1
$$
按乘法延拓。$\sum|\alpha(v)|/v\ll1$，对数矩 $\ll L^{.005}$。$\log v\le h/2$ 用 (E2) 于 $Y_0=Y_f/v$，其余尾 $\ll L^{.001+.005-.02}$。得
$$
 \frac1{Y_f}\sum_n U(n)\mathcal H(n)V(n/Y_f)
   =\left(\sum_v\frac{\alpha(v)}v\right)\int V\cdot
      \frac1N\sum_{n\le N} U(n)+O(L^{-.008}).                       \tag{E3}
$$
当 $\zeta=1$，(E1) 后的中心化给主项可忽略。

当 $\zeta=-1$，取 $\mathcal T=\{p:L^{.008}<\log p<L^{.01},\ p\nmid N\}$，定义
$U'=U(-1)^{\Omega_{\mathcal T}}$。则
$$
    U=U'*\beta,\qquad \beta(p^j)=2(-1)^j\quad(p\in\mathcal T,\ j\ge1)
$$
在其余素数幂上为零，乘法延拓。$\sum|\beta(v)|/v\ll L^{.004}$，对数矩 $\ll L^{.014}$，由该段倒数和 $.002\log L+o(1)$。$U'$ 在标记段仍满足 (E2) 的条件。在 $[1,N]$ 的硬截断上用 (E2) 于 $N/v$，尾的损失 $O(L^{-.006})$，小 $v$ 的误差 $O(L^{.004-.008})$。主项乘子模为
$$
             \prod_{p\in\mathcal T}\frac{1-1/p}{1+1/p}
                          \ll L^{-.004}.
$$
故 $N^{-1}\sum_{n\le N}U(n)\ll L^{-.004}$。代入 (E3)，对两种相位一致得
$$
      \frac1{Y_f}\left|\sum_n W_0((n,M))F_*(n)\mathcal H(n)V(n/Y_f)\right|
                             \ll L^{-.003}                            \tag{E4}
$$
用于上面的测试族。常数可依赖既定的旧权个数和参数，独立于 $W_0$。

## 4　排除 (G12)

令 $A_0=L^{12\epsilon},\ M'=a_0N,\ 1\le a_0\le A_0$。将硬窗口换为光滑 $V_0$，在两端宽 $\eta=L^{-.0001}$ 的地带不同，在 $[\,\eta,C+1\,]$ 支撑，各固定阶导数 $O_j(\eta^{-j})$，总变差有界。全局 Parseval 付 $O(\eta)$，加遍 $A_0$ 个模仍 $o(\tau^2)$。同理 $p\mid N$ 旧权的舍去。置 $V_\rho(s)=V_0(s)e(\rho s)$，$|\rho|\le A_0$，满足 (E4) 的测试条件。

把每条频率写为 $a/M'+\rho/Y_f$，对 $a\bmod M'$ 正交，弧不相交。单模均方为
$$
 \frac{M'}{Y_f^2}\int_{-A_0}^{A_0}
     \sum_{b\bmod M'}\left|\sum_{n\equiv b\bmod M'}
             F_*(n)\mathcal H(n)V_\rho(n/Y_f)\right|^2d\rho.         \tag{E5}
$$
在给定 $j=(n,M')$ 的每组取主特征，即组内 $\varphi(M'/j)$ 个类的共同均值。每条类和的绝对值 $\ll Y_f/M'$，故主特征贡献在固定 $\rho$ 处至多常数乘
$$
    \frac1{Y_f}\sum_{j\mid M'}
        \left|\sum_{(n,M')=j}
                   F_*(n)\mathcal H(n)V_\rho(n/Y_f)\right|
               \ll L^{-.003},
$$
用各内和的共轭相位作 $W_0$，因 $M'\mid M$，可用 (E4)。积分与模数求和总付 $O(A_0^2 L^{-.003})=o(\tau^2)$。

只在非主部分将标签乘 $\mathfrak m$。由全局 Parseval 和非主正交投影收缩性，单模代价 $O(L^{-.17})$，不必要求标记误差与旧权独立。确切地，对每个 $\rho$ 先在 (E5) 的类向量上用正交投影范数上界，再将所得全部类的均方换回弧积分并用 Parseval。令 $q=M'/j$，按模 $q$ 的单位群使用非主特征。由 $p\in\mathcal J$ 与 $M'$ 互素，且 $p$ 不进入任何旧权，得到
$$
 \zeta\sum_{p\in\mathcal J}\chi(p)\sum_{v\ge1}\chi(v)
       \frac{F_*(jv)\mathcal H(jv)}{1+\omega_{\mathcal J}(v)}
                 V_\rho(jpv/Y_f).
$$
对每个二倍盒 $P<p\le2P$，$v\le C'Y_f/(jP)<q$。非主素数和由 Dirichlet GRH 与分部求和界为 $O(\sqrt P L^2(1+|t|))$，$t$ 为 Mellin 频率。商的特征均方根由完整正交界为 $O(\sqrt{Y_f/(jP)})$。$V_\rho$ 的 Mellin 变换对 $1+|t|$ 的可积范数 $\ll L^{.001}$，由四次按 $s\partial_s$ 分部积分，导数代价 $O((\eta^{-1}+A_0)^4)$，支撑对数长度 $O(\log L)$。故 $O(L)$ 个盒合计均方根 $\ll L^{3.001}\sqrt{Y_f/j}$。在 (E5) 中积分求和，所有模的非主总贡献
$$
      \ll A_0^3 L^{6.002}\frac{N}{Y_f}
                   \sup_{M'}\sum_{j\mid M'}\frac1j
            \ll A_0^3 L^{7.002}\frac N{Y_f}=o(\tau^2).
$$
因此 (G12) 左侧 $o(\tau^2)$，如需处理硬支撑差等数项，先以三角不等式合并均方根或用固定项数倍的平方和即可。

## 5　大素因子事件的公因子权均值

置 $f(n)=1_{P^+(n)>P_*}$，$P_*=N^{1-\tau}$，$b_*=-\log(1-\tau)$。$f(n)=E(n)1_{P^+(R(n))>P_*}$ 在所需范围都准确成立。证明对任意 $|W_0|\le1$，
$$
 \frac1N\sum_{n\le N} W_0((n,M))\{f(n)-b_*\}
                        \ll L^{-.6}.                                \tag{E6}
$$
令 $g(n)=W_0((n,M))$。有 $g(n)=\sum_{d\mid(n,M)}c_d$，$|c_d|\le\tau_2(d)$，记 $\bar g=\sum_{d\mid M}c_d/d$，即一完整周期上的均值。取 $\theta=1/\log L$。对每个 $A\ge1$，
$$
      \sum_{n\le A}g(n)=A\bar g+
         O\left(A^{1-\theta}\sum_{d\mid M}\tau_2(d)d^{-1+\theta}\right)
         =A\bar g+O\big(A^{1-\theta}(\log L)^{O(1)}\big).             \tag{E7}
$$
首式用 $\min(1,A/d)\le(A/d)^{1-\theta}$。末式展开乘积，$p\le L^2$ 处 $p^\theta\le e^2$，$p>L^2$ 处不同素数至多 $O(L)$ 个，故 $\sum_{p\mid M}p^{-1+\theta}\ll\log\log L$。

$n\le N$ 时大素数唯一，写 $n=ap$。$p\mid M$ 的大素数至多一枚，删去代价 $\ll 1/P_*$。其余 $g(ap)=g(a)$。对 $A=N/p\ge\exp(L^{.3})$ 用 (E7)，误差归一后小于任意固定 $L$ 负幂。剩余 $p>N/\exp(L^{.3})$ 用 $|g|\le1$，由素数定理分部求和其倒数和 $\ll L^{-.7}$。再用
$$
          \sum_{P_*<p\le N}\frac1p=b_*+O(L^{-1})
$$
和 (E7) 在 $A=N$ 的情形，即得 (E6)。

选 $W_0$ 为各组均值差的共轭相位，得到 $N^{-1}\sum_{n\le N}|Pf(n)-b_*|\ll L^{-.6}$。因绝对差仍是公因子函数，用 (E7) 转至任一长度 $O(N)$ 的固定比例区间仍有同样的归一绝对上界。由 (G2)，
$$
      \frac1N\sum_n \phi(n/N) f(n)f(N+\sigma n)
           =b_*^2\int\phi+o(\tau^2).
$$
$b_*\sim\tau$。若以任一侧 $f(n)(-1)^{\Omega(n)}$ 替换，则 (G2) 直接给 $o(\tau^2)$。由于大素数唯一，$\Omega(n)=1+\Omega(a)$，故四类余因子奇偶各占 $1/4+o(1)$。固定进程与内窗的转移见 GIANT §8。
