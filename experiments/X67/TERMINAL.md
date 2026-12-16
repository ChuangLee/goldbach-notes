# X65　长位移预筛的末端，用约分分母和完整回返权消去密度损失

2026-12-16 [B]。状态 [推过]。末端论证以 [SIFT (S14)](../X63/SIFT.md) 型正能量为输入，用 [LONG](../X65/LONG.md) 参数。约分频率和 Ramanujan 投影的思路来自主路。此处写出拒绝高损失项的次序及详细证明。非主特征使用 Dirichlet GRH，精确出处见 [sources.json](../X69/sources.json)。本稿不需要 JD 的矩阵定理，只要求前置放大已给下述输入。

## 1　记号和能量

令 $N\to\infty$，$L=\log N$，$H=\log L$。$X=N/d_*$，$d_*\mid N$，$X$ 偶，$\log X\ge L^{1/3}$。$\mathfrak r$ 为首轮进程模数，允许 $\mathfrak r=1$ 或 $1\le\mathfrak r\le L^{.001}$。置
$$
  Q=\mathfrak r X,\quad \kappa=\varphi(Q)/Q,\quad
  z=L^{83},\quad S=\{p\le z:p\nmid Q\},\quad
  \nu=\prod_{p\in S}(1-1/p),\quad
  C(n)=1_{(n,Q)=1}\prod_{p\in S}1_{p\nmid n}.
$$
也可取 $z=L^c$，其中 $.001\le c\le83$ 固定。$\kappa^{-1},\nu^{-1}\ll H$。$J(h)=|h|/\varphi(|h|)$，$h\ne0$。取 $Y=KQ$，$L^{9.5}\le K\le L^{10.5}$。末端公共标签
$$
              Z(n)=C(n)F_*(n)\mathcal H(n)\,1_{0<n\le C_1Y}
$$
采用 SIFT 的记号。$F(n)=B_N(R(d_*n))\zeta^{\Omega(d_*n)}$，$R$ 只删除 $L^{83}<p<\exp(H^{s_0})$ 且 $p\nmid N$ 的全部素数幂，$|B_N|\le1$，$|\zeta|=1$ 固定。$\zeta=1$ 时 $F_*=F-b(F)$，$b(F)$ 为 $1\le n\le X,\ C(n)=1$ 上的精确平均，$\zeta\ne1$ 时 $F_*=F$。$\mathcal H$ 为有限个 LONG 旧权的乘积，
$$
    \mathcal H(n)=\prod_{p\mid n}h_p,\quad |h_p|\le1,\quad
    \sum_p|h_p-1|/p\ll1,\qquad h_p=1\quad\text{除非}\quad
           L^{83}<p\le \exp(4H^{a_+}).
$$
$a_+<a_h<a_1<a_2<s_0$，$a_+>2$ 固定。实际下界 $a_+>26$。

取固定 $k\ge1$，$T=\lfloor L^{.02}\rfloor$，$M_i$ 满足 $L^{.01}\le M_i\le L^{.04}$，$T\prod_{i=1}^k M_i\asymp K$。LONG 对应 $k=499$，各箱可有固定倍数。记 $\mathbf h=(h_1,\ldots,h_k)$，$1\le h_i\le M_i$，$m=\prod_i h_i$。对正比例的有序元组，已知
$$
   \frac1{\kappa\nu^2Y}\sum_{w\in\mathbb Z}
       \left|\frac1T\sum_{\substack{i\in I\\i\equiv b\bmod D}} Z(w+i m Q)\right|^2
          \gg1,                                                     \tag{T1}
$$
其中 $D\ge1$ 固定，$I$ 是长度 $\le C_2T$ 的整数区间，$b,I$ 可变。这些元组满足 $J_S(m)=\prod_{p\in S,\ p\mid m}p/(p-1)\ll1$，由 SIFT §7 保留。即使只假设正比例的元组有 (T1)，也可先用 $\mathbb E J(m)\le\prod_i\mathbb E J(h_i)\ll_k1$ 删掉 $J(m)$ 太大的元组。

本稿证明此输入导致矛盾。$\kappa^{-1}$ 与 $\nu^{-1}$ 不需要固定，后面主特征也不需要在 $H$ 上获得任何指定的幂节省。

## 2　第一件事是把漏标和硬端放在原始正能量内处理

记 $\mathcal J=\{p:H^{a_1}<\log p<H^{a_2},\ p\nmid N\}$，
$$
        M_{\mathcal J}(v)=
                \sum_{\substack{p\in\mathcal J\\p\mid v}}
                     \frac1{1+\omega_{\mathcal J}(v/p)} .
$$
其值在 $[0,1]$，有标记且无该段平方时为 1。对全局截断取固定光滑 $V_0$，$0\le V_0\le1$，与 $1_{(0,C_1]}$ 只在两端宽 $\epsilon$ 的地带不同，支撑在正紧区间。先在 (T1) 换成
$$
                Z_1(n)=C(n)F_*(n)\mathcal H(n)
                            V_0(n/Y)M_{\mathcal J}(n).                \tag{T2}
$$

理由是约束充分稀疏时，即便在全局 Parseval 上一个小误差，乘一个 $H$ 也可能过大。这里直接在 (T1) 展开差的平方。由 SIFT §2 的第一轮 CRT，在每个长度至少 $X^{1/2}$ 的整段有
$$
 \begin{split}
   \mathbb E C(t)&=\kappa\nu+O_A(L^{-A}),\\
   \mathbb E C(t)C(t+h m Q)&\ll\kappa\nu^2 J(h)+O_A(L^{-A})
                                     \qquad(h\ne0).
 \end{split}                                                         \tag{T3}
$$
此处 $h$ 在两位置之差的范围，$J_S(m)$ 已有界。若再限 $t$ 无标记，第二行的主界另乘 $\ll H^{a_1-a_2}=o(1)$，第一行同样。因为每个标记素数与 $Q\prod_{p\in S}p$ 互素且标记段倒数和为 $(a_2-a_1)\log H+o(1)$。截断容斥的预算可取 $J_0=\lfloor\log X/(1000 H^{a_2+1})\rfloor$，总倒数和 $O(\log H)$，正清单累计的整数误差小于任意 $L^{-A}$。标记段平方的并界 $\ll e^{-H^{a_1}}$ 足够。上述 $O_A$ 均可取任意固定 $A$，不要求固定主项大于某个常数。

故差的归一均方非对角 $\ll\epsilon+o(1)$，只用一端位于端带或漏标以及两端的 $C$，再用 $T^{-1}\sum_{h\ll T}J(h)\ll1$。对角 $\ll1/(\nu T)=o(1)$。取 $\epsilon$ 固定足够小，(T1) 仍有正下界。这个次序允许 $a_2-a_1$ 任意小。如果把漏标的损失留到每个候选模数上分别处理，就会引入一个未被控制的 $H$ 的大幂。

## 3　按乘积回返权做积分

令
$$
    d\mu(\theta)=\frac{|\widehat Z_1(\theta)|^2}{\kappa\nu^2Y}\,d\theta,
    \quad \widehat Z_1(\theta)=\sum_n Z_1(n)e(n\theta),\quad
    g(x)=\mathbb E_{\mathbf h}\min\big(1,(T\|D m x\|)^{-2}\big).
$$
零距离取 1。由几何和上界及 Parseval，(T1) 推出
$$
                  \int g(Q\theta)\,d\mu(\theta)\gg1,\qquad
                  \mu(\mathbb T)\ll1/\nu\ll H .                      \tag{T4}
$$
全箱平均只扩大非负量。$g$ 不可直接替换成每个弧上的 1。

若 $g(x)>H^{-2}$，则 $\Pr\{\|D m x\|\le H^2/T\}\ge H^{-2}/2$。由 SIFT §8 的定量乘积引理，存在固定 $A$，使所有这样的 $x$ 落在
$$
           x=b/d+\rho/K,\qquad (b,d)=1,\quad
            d\le H^A,\quad |\rho|\le H^A .                           \tag{T5}
$$
那里 $L^{.02}$ 的箱长下界可换为 $L^{.01}$，因为证明只需箱长超过任意固定 $H$ 幂，且 $H^2/T=o(L^{-.01})$。$D$ 已吸收到 $d$。所有不同既约分数的弧最终互不相交。弧外的积分 $\ll H^{-1}$。

弧内，若 $d\nmid Dm$，则
$$
  \|D m x\|\ge 1/d-O(H^A/T)\ge 1/(2d).
$$
这部分的贡献至多 $O(H^{2A+1}/T^2)$。若 $d\mid Dm$，则 $\|D m x\|=D m|\rho|/K$。令 $d'=d/(d,D)$。把 $d'\mid m$ 覆盖为所有 $d_1\cdots d_k=d'$ 且 $d_i\mid h_i$ 的情形。对 $0\le\gamma<1$，
$$
  \frac1{M_i}\sum_{\substack{h\le M_i\\d_i\mid h}}(M_i/h)^\gamma
             \ll_\gamma 1/d_i.
$$
因此先取 $\gamma=0$，再以 $\min(1,s^{-2})\le s^{-1/2}$ 取 $\gamma=1/2$，得到
$$
    g(b/d+\rho/K)\ll_{k,D}
       H^{2A}/T^2+\frac{\tau_k(d)}{d(1+|\rho|)^{1/2}}.                \tag{T6}
$$
其中 $\tau_k$ 为有序 $k$ 因子分解数，$\tau_k(d')\le\tau_k(d)$，$1/d'\le D/d$。这个估计把小乘积造成的尾一并计算在内。

## 4　主特征的系数平方和

在 (T5) 抬回 $\theta$，得到
$$
       \theta=a/(dQ)+\rho/Y,\qquad
       a\bmod dQ,\quad (a,d)=1,\qquad d\theta=d\rho/Y .              \tag{T7}
$$
注意并没有要求 $(a,Q)=1$。对 $M=dQ$，模 $M$ 的所有有效样本都是单位，因 $d\le H^A\le z$。记
$$
           S(\rho)=\sum_n Z_1(n)e(\rho n/Y).
$$
把 $Z_1(n)e(\rho n/Y)$ 在模 $M$ 的各单位类求和，并把所得向量投到常向量。其在 (T7) 的加法 Fourier 系数恰为
$$
                      \frac{c_{dQ}(a)}{\varphi(dQ)}S(\rho),
$$
$c_m$ 为 Ramanujan 和。精确有
$$
  \sum_{\substack{a\bmod dQ\\(a,d)=1}}
       \left|\frac{c_{dQ}(a)}{\varphi(dQ)}\right|^2
     =\frac{1_{(d,Q)=1}\,\mu_{\rm Mob}(d)^2}{\kappa\,\varphi(d)} .     \tag{T8}
$$
逐素数证明。若 $p\mid d$，局部频率必为单位。$p^2\mid dQ$ 时对应 Ramanujan 和为零，否则在 $p-1$ 个单位频率上各为 $-1$，平方和归一后为 $1/(p-1)$。当 $p\nmid d$，全部频率由正交给 $p/(p-1)$。相乘即得，$d=1$ 同样涵盖。

由 (T6)–(T8)，忽略已付的 $o(1)$，(T4) 的主特征部分至多
$$
      \ll \left(\sum_{d\ge1}\frac{\tau_k(d)}{d\varphi(d)}\right)
          \int_{|\rho|\le H^A}
                \frac{|S(\rho)/(\kappa\nu Y)|^2}
                         {(1+|\rho|)^{1/2}}\,d\rho .                 \tag{T9}
$$
级数由乘法性和局部 $1+O_k(p^{-2})$ 收敛。主、非主向量加回时用 $|u+v|^2\le2(|u|^2+|v|^2)$，不假设限制 $(a,d)=1$ 后两者仍正交。

有关键的一致界
$$
              \int_{|\rho|\le H^A}
                     |S(\rho)/(\kappa\nu Y)|^2\,d\rho\ll1 .          \tag{T10}
$$
令 $\delta=1/(2H^A)$，将离散测度 $(\kappa\nu Y)^{-1}\sum_n Z_1(n)\delta_{n/Y}$ 与 $\delta^{-1}1_{[-\delta/2,\delta/2]}$ 卷积。结果的一范数有界，因 (T3) 第一行。上确界也有界，因每个窗口的长度 $Y\delta\ge X^{1/2}$，同样适用 (T3)。由 Plancherel 和 $\left|\sin(\pi\delta\rho)/(\pi\delta\rho)\right|\ge2/\pi$ 即得 (T10)。所以 (T9) 在 $|\rho|>R$ 的部分 $O(R^{-1/2})$。对任意固定 $\rho$ 只需要
$$
                      S(\rho)/(\kappa\nu Y)\to0 .                    \tag{T11}
$$
由 (T3) 有统一常数上界，在固定紧区间用控制收敛，最后令 $R$ 趋于无穷。此处无需对 $H^A$ 范围的测试取得点态速率。

## 5　只对固定实频率作主特征换尺度

本节用 $U$ 表示任意模长至多 2 的标签，$U(pv)=\zeta U(v)$ 在 $\mathcal J$ 上成立。写 $a=H^{a_1},b=H^{a_2},h=H^{a_h}$。按 (T3) 第一行及漏标界，对 $|\log(Y_0/X)|\le h$ 和任一固定的正紧支撑有界变差函数 $V$，
$$
 \frac1{\kappa\nu Y_0}\sum_v C(v)U(v)V(v/Y_0)
       =\left(\int V\right)
           \frac1{\kappa\nu X}\sum_{v\le X}C(v)U(v)+o(1).             \tag{T12}
$$
证明沿 [AUDIT §2](../X63/AUDIT.md) 和 [MIX §2](../X63/MIX.md)。插入完整标记，令 $n=pv$，商系数为 $\zeta C(v)U(v)/(1+\omega_{\mathcal J}(v))$。素数定理给左式等于
$$
    \frac\zeta{\kappa\nu}\int V(s)
       \sum_v\frac{C(v)U(v)}{v(1+\omega_{\mathcal J}(v))}
          k(\log(Y_0s/v))\,ds+o(1),\qquad
            k(w)=1_{a<w<b}/w .
$$
对固定 $v$ 的素数和误差 $\ll_{A,V}(Y_0/v)a^{-A}$，相关 $v$ 的倒数和 $O_V(b)$。取固定 $A$ 足够大，连同 $1/(\kappa\nu)$ 可吸收。$p\mid N$ 的剔除代价 $\ll(\kappa\nu)^{-1}L e^{-a}$。

将 $k$ 的参数换成 $\log(X/v)$。平移量 $\le2h$，核的一范数改变量 $\ll h/a$。对绝对值上界保留 $C(v)$，由 (T3) 及分部求和，
$$
  \sum_v\frac{C(v)}v
      |k(\log(Y_0s/v))-k(\log(X/v))|
                  \ll_V\kappa\nu\, h/a+O_A(L^{-A}).
$$
确实所用的 $v$ 都超过 $X^{1/2}$，拆成两个边带和共同内部，每段光滑权导数可积，(T3) 的余量可选任意幂。正核总和同理 $\ll\kappa\nu\log H$。替换后的常数与 $Y_0,s$ 无关。取 $Y_0=X$、$V=1_{[\epsilon,1]}$ 比较，再由 (T3) 舍去 $v\le\epsilon X$ 的损失 $O(\epsilon)$，得到 (T12)。右式中的常数有界也可先以积分为 1 的固定测试和 $|U|\le2$ 得出。

取 $U=F_*$，去掉 $\mathcal H$ 中 $p\mid N$ 的项，代价 $\ll(\kappa\nu)^{-1} L/L^{83}$。其余素数上
$$
         C F_*\mathcal H=(C F_*)*\alpha,\qquad
         \alpha(p)=\zeta(h_p-1),\quad \alpha(p^j)=0\ (j\ge2),
$$
$\alpha$ 乘法延拓。$\sum|\alpha(v)|/v\ll1$ 且其对数矩 $\ll H^{a_+}$。当 $\log v\le h/2$，对 $Y/v$ 用 (T12)。中间尾 $h/2<\log v\le(\log X)/4$ 仍有 $Y/v\ge X^{1/2}$，直接由 (T3) 保留密度后损失 $O(H^{a_+}/h)=o(1)$。其余尾可舍去密度，损失
$$
                  O(H^{a_+}/(\kappa\nu\log X))=o(1).
$$
这里不能一开始把中间尾的 $\kappa\nu$ 也丢掉。于是
$$
    \frac1{\kappa\nu Y}\sum_n C(n)F_*(n)\mathcal H(n)V(n/Y)
       =\left(\sum_v\frac{\alpha(v)}v\right)\int V\,
             \frac1{\kappa\nu X}\sum_{n\le X} C(n) F_*(n)+o(1).
$$
无相位时右式主项精确为零。

若 $\zeta\ne1$，取 $1<a_0<a_+$ 和任意固定 $D_0>0$，令
$$
   \mathcal T=\{p:H^{a_0}<\log p<e^{D_0}H^{a_0},\ p\nmid N\}.
$$
令 $U'=F_*\zeta^{-\Omega_{\mathcal T}}$。$C F_*=(C U')*\beta$，$\beta(p^j)=(\zeta-1)\zeta^{j-1}$ 在 $\mathcal T$ 上，其余素数幂为零。$\sum|\beta(v)|/v\ll_{D_0}1$，对数矩 $\ll_{D_0}H^{a_0}$。同样对 $X/v$ 用 (T12) 和上述尾分解，可得
$$
 \left|\frac1{\kappa\nu X}\sum_{n\le X}C(n)F_*(n)\right|
        \le (2+o(1))\left|\prod_{p\in\mathcal T}
                         \frac{1-1/p}{1-\zeta/p}\right|+o_{D_0}(1).
$$
右侧主乘积模为 $\exp(-(1-\Re\zeta)D_0+o(1))$。先令 $N$ 增大，再令 $D_0$ 增大即得零。固定测试 $V(s)=V_0(s)e(\rho s)$ 适用。将完整标记恢复只损失 $o(1)$，由 (T3) 的单端版。于是 (T11) 成立。

## 6　非主特征的余量够付全部 $H$ 的固定幂

只对非主向量将 (T7) 的全部频率放开，舍掉回返权改用 $g\le1$。设 $M=dQ$。由有限 Fourier 正交和模 $M$ 的单位群正交，非主总贡献至多
$$
 \sum_{d\le H^A}
    \frac{M}{\kappa\nu^2Y^2\varphi(M)}
      \int_{|\rho|\le H^A}
       \sum_{\substack{\chi\bmod M\\\chi\ne\chi_0}}
          \left|\sum_n Z_1(n)\chi(n)e(\rho n/Y)\right|^2 d\rho.       \tag{T13}
$$
直接利用 (T2) 的标记，$p\in\mathcal J$ 时 $p\nmid M$，$\mathcal H(pv)=\mathcal H(v)$，$C(pv)=C(v)$，$F_*(pv)=\zeta F_*(v)$。故内和为
$$
    \zeta\sum_{p\in\mathcal J}\chi(p)
       \sum_v\chi(v)\frac{C(v)F_*(v)\mathcal H(v)}
                                   {1+\omega_{\mathcal J}(v)}
                        V_\rho(pv/Y),\qquad
                     V_\rho(s)=V_0(s)e(\rho s).
$$
$V_\rho$ 的 Mellin 变换对权 $1+|t|$ 的可积范数 $\ll_{V_0} H^{O(A)}$，以固定四阶分部积分可证。对每一盒 $P<p\le2P$，$v\le C'Y/P<M$，因为 $P\ge\exp(H^{a_1})/2$。Dirichlet GRH 的非主素数和及分部求和给
$$
         \left|\sum_{p\in\mathcal J,\ P<p\le2P}
                       \chi(p)p^{it}\right|\ll\sqrt P\,L^2(1+|t|).
$$
用 $\log(2PM)\ll L$，去掉 $p\mid N$ 只需另计 $O(L)$。按 [MIX (7)](../X63/MIX.md) 的方式用 Mellin 分离，商的均方根 $\ll\sqrt{Y/P}$，故该盒的合成均方根 $\ll H^{O(A)} L^2\sqrt Y$。共 $O(L)$ 盒，(T13) 因此
$$
                 \ll H^{O(A+1)} L^6\, Q/Y=o(1).
$$
结合 (T9)–(T11)，与 (T4) 矛盾。整个末端以 $A$ 固定为条件，不要求它与 $a_1-a_h$ 或 $a_2-a_1$ 之间有任何大小关系。

## 7　适用范围与复核

若额外预筛独立的大素数带，(T3) 中 $\nu$ 可换为真实总单端密度除以 $\kappa$，只要其倒数为 $H$ 的某个固定幂，且该带避开所有标记、辅助权、卷积和各层位移乘子的素因子。此时 (T4) 总量改成 $H^{O(1)}$，§3 初始阈值和逆引理的固定幂随之增大。(T8) 仍只需每个 $d\le H^A$ 的素因子都已预筛。若去掉对这些小素数的限制，就必须恢复末端公因子分组。

复现有限检查，见 `python3 -B ramanujan_test.py`，逐分母测试 (T8) 的允许频率取法和 (T6) 的加权整除界。
