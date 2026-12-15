# X63　双端同时预筛到 $\log^{83}N$，再指定一条变化稀疏进程

2026-12-16 [B]。状态 [推过]。采用 [RESIDUE](RESIDUE.md) 中原 $P_0=B^{1000}$、JD 的有限尺度估计和 Dirichlet GRH。JD 及特征和的使用位置、阅读范围见 [sources.json](sources.json)。本稿的两处新计算是正平方上界 (S4) 与 (S9)，以及总量可增长的乘积频率引理。只用有限恒等式构造所需的 Selberg 权。

## 1　命题

令 $N\to\infty$，$L=\log N$，$P=\log L$，$d\mid N$，$X=N/d$ 为偶数，$\log X\ge L^{1/3}$。取
$$
      z=L^{83},\qquad P_z=\prod_{p\le z}p,\qquad
      r\le L^{.00002},\quad (a(X+\sigma a),r)=1,\qquad\sigma\in\{-1,1\}.
$$
$P_z$ 只用于定义取样条件，无需按模 $P_z$ 的完整周期取样。令 $G,F$ 同 RESIDUE §1，$G(n)=A(R(n))\zeta_1^{\Omega(n)}$，$F(n)=B_N(R(n))\zeta_2^{\Omega(n)}$，$R$ 删去 $L^{83}<p<\exp(5L^{.09})$ 且 $p\nmid N$ 的所有素数幂。两标签可任意随输入改变且模长至多 1，相位为固定单位复数。$\phi$ 取固定光滑内窗，$u$ 与 $v=X+\sigma u$ 均正且在 $X$ 同量级。置
$$
 \begin{split}
   \kappa_m&=\varphi(m)/m,\\
   b(G)&=\frac{\sum_{w\le X,\,(w,XP_z)=1}G(dw)}
                   {\sum_{w\le X,\,(w,XP_z)=1}1},\\
   D_{X,r}&=\frac{\kappa_X}{r\kappa_{(r,X)}}
                \prod_{\substack{p\le z\\p\nmid rX}}(1-2/p).
 \end{split}
$$
则一致地有
$$
 \boxed{\quad
  \frac1{XD_{X,r}}
   \sum_{\substack{u\equiv a\bmod r\\(uv,XP_z)=1}}
        \phi(u/X)G(du)F(dv)
       =1_{\zeta_1=\zeta_2=1}\,b(G)b(F)\int\phi+o(1).
       \quad}                                                         \tag{S1}
$$
尤其全部可取进程共享同一个单端均值。可先指定 $(n,N)=d$，再把两数同时除去 $d$，强制所得两端的全部素因子都大于 $L^{83}$，还可按任一相容进程或其任意非空子族抽取。奇数 $X$ 时这一样本为空。若 $X=N$，$r=1$，初始样本密度在 $N$ 的素因子变化下至少为常数乘 $1/(\log\log N)^2$；这里与所有密度相关的量均按真实分母计算。

### 通用参数

用 $U=X$ 表示初始的固定互素模，保留 $U\mid Q$。首轮 $Q=\pm X$，由交换两端处理负向。首轮令
$$
   S=\{p\le z:p\nmid rU\},\quad
   E(m)=\prod_{p\in S}1_{p\nmid m},\quad
   \nu=\prod_{p\in S}(1-1/p), \quad
   \nu_p(j)=\begin{cases}1,&p\mid j,\\2,&p\nmid j,\end{cases}
$$
$$
   \delta_Q=\prod_{p\in S}(1-\nu_p(Q)/p),\qquad
   J(j)=|j|/\varphi(|j|),\qquad
   J_S(Q)=\prod_{p\in S,\ p\mid Q}\frac p{p-1}.
$$
首轮 $\delta_Q$ 即 $D_{X,r}$ 中的乘积。首轮后 $U$ 一次性改成 $[X,r]$，$S$ 保持不变。后续输入不加进程，只要求 $(u,U)=1$ 且 $E(u)E(Q+\sigma u)=1$。在整棵放大树上保持 $J_S(Q)\le C_0$，各层的常数可按已有下界放大，仍独立于 $N$。记 $\kappa=\kappa_U$。因 $2\notin S$，
$$
        \nu^{-1}\ll P,\qquad \kappa^{-1}\ll P,\qquad
        c\nu^2\le\delta_Q\le C_0\nu^2,\qquad
        \delta_{jQ}\le C_0\nu^2 J(j)\quad(j\ne0).                    \tag{S2}
$$
例如 $p\nmid Q$ 处的比为 $1-1/(p-1)^2$，这些因子在 $p\ge3$ 上的乘积严格正。$p\mid Q$ 处的比为 $p/(p-1)$。$J$ 的任意固定阶普通平均有界，由逐素数展开与倍数计数可证。

## 2　预筛条件与模型转移

所需的所有辅助素数均大于 $L^{83}$。在 [UNITS §3](UNITS.md) 的首轮和第二轮 CRT 中，把 $S$ 上的询问一并放入首轮。首轮带进程时先固定模 $r$，它与 $S$ 互素。此后只须固定 $(u,U)=1$。须同时问每个 $p\in S$ 对 $O(T)$ 个位置的整除信息。不同位置在同一 $p$ 上使用一个均匀剩余类，重合照实记录。后文 Selberg 权所需的 $p\le L^{10^{-7}}$ 可一开始读取整个余类，所有这些小素数的乘积至多 $\exp(O(L^{10^{-7}}))$，直接放入 CRT 的固定模。其余 $S$ 上没有第二次附加询问。

为明确误差，UNITS (U4) 的询问总上界仍为每个素数 $O(L^{.187})$ 个类，有效倒数和至多 $O(L^{.187}\log L)$。加上 $S$ 只多 $O(T\log\log L)$。可用原 $J_0=\lfloor\log X/(1000 L^{.09})\rfloor$ 阶截断。固定余类的总数至多 $r\exp(O(L^{10^{-7}}))$，$U$ 上的互素误差至多 $\tau(U)$。这些量均为 $X^{o(1)}$。故原模型转移的误差仍小于 $L^{-A}$，$A$ 可任意固定。这适用于有界事件及行列数、权和由 $L$ 的固定次幂控制的全部模型。实际自适应标签只取条件均值，或通过矩阵割范数处理。

特别地，任意足够长的区间 $H\ge X^{1/2}$ 上，$(u,U)=1$ 且 $E(u)=1$ 的密度为 $\kappa\nu+O_A(L^{-A})$，两端再要求 $E(Q+\sigma u)=1$ 时为 $\kappa\delta_Q+O_A(L^{-A})$。首轮相容进程下乘 $1/(r\kappa_{(r,U)})$，省略的 $p\mid r$ 条件由相容性自动保证。同一结论适用于一枚额外的大标记素数或任一已固定的多项式长度尺度。分部求和给光滑加权版本。以下凡用此说法时可先把区间长度小于 $X^{1/2}$ 的端段直接舍去，只要总长度为 $X^{1-o(1)}$。

## 3　Cauchy 后更换外层的正权

沿 [AMPLIFY](../X59/AMPLIFY.md) 和 RESIDUE §§2–3，先按 $X_i\kappa$ 归一，$X_i$ 为本层基准。首轮置 $g=(r,U)$，$\mathcal R=r^2\kappa_r\kappa_g$，以后各层形式上令 $r=g=\mathcal R=1$。这里 $S$ 是按原始进程固定的集合，不随该形式约定改变。因 §2 已在真实条件样本上转移鞅，带入某一候选权后，相关绝对值若以真实密度归一有固定下界，则以 $X_i\kappa$ 归一有下界
$$
                         \gg \delta_Q/(r\kappa_g).
$$

以 $n=Am$，$A\equiv s\bmod r$ 分开。$(m,U)=1$、$m\equiv a/s\bmod r$、$E(m)=1$ 一并留在 Cauchy 的外层，$E(Q+\sigma A m)$ 留在内层 $J_m$。分母上界为 $O((B/T)\nu\kappa_r/\kappa_g)$。因此 JD 归一平方和乘
$$
                      \mathcal R\,\nu/\delta_Q^2                     \tag{S3}
$$
后有固定正下界。至此一次和及 Cauchy 分母都按原样本计算。

接下来选任意函数 $W(m)\ge0$，满足 $E(m)=1$ 时 $W(m)\ge1$。在平方和中把 $E(m)$ 换成 $W(m)$ 只会增大，因为对于每个外层取值，
$$
                         E(m)|J_m|^2\le W(m)|J_m|^2.                 \tag{S4}
$$
所有真正给内层标签的变换，特别是原第一侧的旧权用商上的权替换，均在此步骤之前完成。新 $m$ 不要求预筛，但两个 $Q+\sigma A m,\ Q+\sigma B'm$ 都仍要求通过预筛。对角使用 $W$ 的上确界，见下节。

## 4　以最坏局部概率构造一个平方

取 $\beta=10^{-7}$，$D_0=L^{4\beta}$，
$$
    S_0=\{p\in S:5\le p\le L^\beta,\ p\nmid Q\},\quad
    \omega_p=\frac1{p-2},\quad
    h_p=\frac{\omega_p}{1-\omega_p}=\frac1{p-3}.
$$
以下 $d_0,e_0$ 等指标只取由 $S_0$ 中素数构成的平方自由数且不超过 $D_0$。$\omega,h$ 按乘法延拓。令
$$
 \mathcal G=\sum_{d_0}h(d_0),\qquad
 \lambda_{d_0}=
   \frac{\mu(d_0)}{\mathcal G}\frac{h(d_0)}{\omega(d_0)}
       \sum_{\substack{e_0\le D_0/d_0\\(e_0,d_0)=1}} h(e_0),\qquad
 W(m)=\left(\sum_{d_0\mid m}\lambda_{d_0}\right)^2.
$$
$\lambda_1=1$，故 (S4) 成立。$|\lambda_{d_0}|\le d_0$，$\|W\|_\infty\le D_0^4$。展开为 $\sum_{b\mid m}\xi_b$，则 $b\le D_0^2$ 且 $\sum|\xi_b|\le D_0^4$。故 (S3) 加上该损失仅为 $r^2 O(P^3 D_0^4)$。RESIDUE §2 的对角界即使粗略不取 $S$ 的密度增益，仍为
$$
   \ll r^2 P^3 D_0^4 B^{2(h_0+\tau\log2)+o(1)}/T=o(1).
$$
可取 JD 允许的充分小 $\tau\le10^{-4}$。

在互相独立的命中概率 $\omega_p$ 下，$\mathbb EW=\mathcal G^{-1}$。直接验证为
$$
 \sum_{d_0,e_0}\lambda_{d_0}\lambda_{e_0}\omega([d_0,e_0])
 =\sum_{b\le D_0}\frac1{h(b)}
       \left(\sum_{d_0:b\mid d_0}\lambda_{d_0}\omega(d_0)\right)^2
 =\frac1{\mathcal G}.
$$
第一步用 $1/\omega((d_0,e_0))=\sum_{b\mid(d_0,e_0)}1/h(b)$，第二步用 Möbius 反演，内和为 $\mu(b)h(b)/\mathcal G$。若先不截 $D_0$，归一后的 $h$ 权正给独立概率 $\omega_p$。其对数期望
$$
         \sum_{p\in S_0}\omega_p\log p\le\beta\log L+O(1)
$$
由 Mertens 和 $\sum_p\log p/p^2<\infty$。截到 $D_0$ 后至少保留一半。因此
$$
   \mathcal G^{-1}\le 2\prod_{p\in S_0}(1-\omega_p)
                   \ll_{\beta,C_0}\nu .                             \tag{S5}
$$
这里遗漏 $p\mid Q$ 的损失最多 $J_S(Q)$，遗漏 $L^\beta<p\le L^{83}$ 的损失为固定常数 $O(83/\beta)$。小素数 3 只影响固定常数。

令 $W_j$ 表示命中概率改成下式后的独立期望，
$$
                   \omega_p(j)=\frac1{p-\nu_p(j)}
                             \le\omega_p,\qquad p\in S_0 .
$$
在每个命中上与最大概率的似然比至多为 1；未命中的比至多 $1+O(p^{-2})$。由非负性，
$$
                       0\le W_j\ll\mathcal G^{-1}\ll\nu .           \tag{S6}
$$
把 $p>R_0$ 处的概率都改回 $\omega_p$，所得期望 $W_j^{(R_0)}$ 仅依赖 $j$ 模 $\prod_{p\le R_0}p$。逐点比较两个似然比，单素数差只在 $p\mid j$ 时出现，绝对值 $O(1/p)$，其余比的乘积一致有界。所以
$$
   \frac{|W_j-W_j^{(R_0)}|}{\nu}
                  \ll \sum_{p>R_0,\ p\mid j}1/p.                    \tag{S7}
$$
即使再乘任意固定次的 $J(j)$，右边在 $1\le j\le K$ 上的平均也 $\ll\sum_{p>R_0}p^{-2}$。证明可用 $J(pv)\le2J(v)$ 及 $J$ 的有界矩。若只取 $j=r l$，这里 $S_0$ 与 $r$ 互素，故右边实际只涉及 $p\mid l$，同一结论对 $J(l)$ 成立。

## 5　先验平均与圆法投影给出同一个 $W_j$

仍用 $A-B'=jc$，$n'=u+iQ$，$n'+jQ=u+kQ$。首轮 $r\mid j$，$y_0=Q+\sigma a$ 与 $r$ 互素，RESIDUE (R4) 中 $e=1,\ q=r$。其余各层无此模条件。$m$ 的逆变换为
$$
           m=\sigma\,\frac{c n'/B'-Q}{A}.                             \tag{S8}
$$
所有 $p\in S$ 处系数均为单位。两端预筛即 $E(n')E(n'+jQ)$。

先验平均时固定候选系数以及 JD 的全部大素数模型，在小素数上平均 $u$。两端预筛的概率为 $\delta_{jQ}$。在 $p\in S_0$ 上，$Q$ 为单位，条件于两端预筛之后，$n'$ 在模 $p$ 的 $p-\nu_p(j)$ 个类中均匀，其中 $p\mid m$ 恰选 $n'=B'Q/c$。此类可用，因为 $B'$ 与 $A=B'+jc$ 都是单位。于是小素数上的平均恰为
$$
                   \mathbb E_u E(n')E(n'+jQ)W(m)=\delta_{jQ}W_j.     \tag{S9}
$$
与首轮 AP 掩码的平均 $1/(r\kappa_g)$ 相互独立。此式只对正包络、正则损失或单点误差等使用。对实际自适应标签保持完整模型，不作独立假设。由 (S2)、(S6)，
$$
      \frac{\nu}{\delta_Q^2}\delta_{jQ}W_j\ll J(l),\qquad j=r l .
$$
这里 $J_S(j)\le J(l)$ 因 $S$ 与 $r$ 互素。故 RESIDUE (R5) 右侧只需把 $J(l)$ 的一阶平均换成二阶平均，仍然有界。相同理由控制小位移、位置分割和正则截断，$C_*$ 仍可固定选取。不能先把 $W$ 展开各取绝对值再做这几步。

随后给定小素数记录，把 $W$ 展开为 $\sum_{b\mid m}\xi_b$。当 $b\mid m$，由 (S8) 与 $(b,Q)=1$，
$$
      B'\equiv n'Q^{-1} c\pmod b.
$$
合并首轮 AP 条件时，$(b,r)=1$，故仍只有形如 RESIDUE (R4) 的单条剩余类，模为 $br$。若 $n'$ 与 $r$ 不互素，可一开始置零。每个 $b\le D_0^2$，故 $br\le B^{.00025}$ 对充分大的 $L$ 成立。RESIDUE §5 的三个 Fourier 和与 (R6) 原样适用。三频率的移位在同一条模 $br$ 的类上处理。所有幂次误差即使乘
$$
               O(r^2 P^3 D_0^4)\le B^{.0006}
$$
仍有正幂节省。注意本节允许 $b\nmid j$，所以不能直接照抄 (R7) 之后 $p\mid q\Rightarrow p\mid j$ 的局部计算。

对 $p\mid b$，令 $v_p=n'/Q\bmod p$，此处 $v_p$ 表示一个剩余类。给定两个通过预筛的端点，$v_p$ 与 $v_p+j$ 都非零。由 RESIDUE (R7) 的局部求和，
$$
 \frac1p\sum_{u_1,w_1\bmod p}
   r_p(u_1)r_p(w_1-u_1)r_p(-ju_1-w_1 v_p)
 =\frac{p}{(p-1)^2}
 =\frac{S_p(j)}{p-\nu_p(j)}.                                        \tag{S10}
$$
双重正交给 $A=B'+jc$ 与 $B'=v_pc$，正好有 $p-1$ 组三单位。$p\mid r$ 仍用 RESIDUE §6，其余为原 $S_p(j)$。绝对尾估计只用各乘子分母至多为 $p$，与 $p\mid j$ 无关，故仍为 (R7) 后的界，模取 $br$。把 $\xi_b$ 按符号加回，恰给
$$
  \sum_b\xi_b\prod_{p\mid b}\frac1{p-\nu_p(j)}
    = W_j.
$$
这说明 (S9) 中的同一个 $W_j$ 也控制投影后的算术因子。新主系数为 RESIDUE (R8) 乘
$$
       \frac{\nu W_j}{\delta_Q^2}\,E(u+iQ)E(u+kQ).                   \tag{S11}
$$
小素数上平均之后再次由 (S9) 控制，故实积分粗化和 $z_{\rm ph}=\zeta_1\zeta_2\ne1$ 时的通道消失均无须幂次速率。

JD §5.3 额外根的耦合与 Bernstein 估计、以及 §9 的自适应抽样，均可采用 RESIDUE §7。条件于全部小素数记录时，大素数端点类型仍独立，实际候选的 $W$ 取值也已确定，总放大倍率从 $r^2$ 换为 $O(r^2P^3D_0^4)$。故逐类粗上界 $\ll B^{.0006}$，行平方和 $\ll B^{-.208}$，坏度概率 $O(B^{-.028})$，坏平方和概率 $O(B^{-.008})$，Cauchy 的坏集代价 $\ll B^{.0006-.004}=o(1)$。其余浓度和熵指数不变。逐类不带幂节省的上界 $E_0$ 在小素数上平均，用 (S9) 与 (S11) 得到固定可调的小量。

## 6　把小素数留在端点，按稀疏密度扩张能量

首轮按 RESIDUE (R9)–(R10) 取 $e=1,\ q=r$，改为
$$
         Q'=rX,\qquad U'=[X,r],\qquad T'=T/r,\qquad Y=X T .
$$
其余轮 $Q'=|Q|,\ U'=U,\ T'=T,\ Y=X_iT$。令 $\kappa'=\kappa_{U'}$，$J_S(Q')=J_S(Q)$。位置指标改记 $h,k$，位移 $l=k-h$。新标签使用同一个
$$
               C(t)=1_{(t,U')=1}E(t)=1_{(t,XP_z)=1}.               \tag{S12}
$$
由 $U'\mid Q'$，每对端点的 $(\cdot,U')=1$ 均只须在起点检查一次。抽出 $1/\nu^2$ 给两个端点后，算术因子在原 $S_{\not r}(l)$ 上只多
$$
             a_l=\frac{\nu^3 W_{rl}}{\delta_Q^2}\ll1 .
$$
$S_{\not r}(l)$ 在无进程时即 $S(l)$。由 (S7)，$a_l$ 一致可按平均绝对误差逼近为一个有界的固定周期序列，允许对每种输入改变该周期上的有限个系数。乘 $J(l)^2$ 后的平均误差仍可任意小。同样可用 RESIDUE §8 的周期逼近替换 $S_{\not r}$，此处额外的 $J(l)$ 因子来自
$$
 \frac1{\kappa' Q'}\sum_{w\le Q'}C(w+hQ')C(w+kQ')
          =\delta_{lQ'}+O_A(L^{-A})\ll\nu^2 J(l), \quad l\ne0.
$$
对周期截断的误差可将逐素数差 $O(p^{-2}+1_{p\mid l}/p)$ 与 $J(l)^2$ 相乘后求平均。位置端点有界移动同理。JD 的有限特征用 $G_{B,v}$ 替换时，先用 §2 使单点误差与小素数掩码独立，再用此式控制所有非对角。标签本身只用模长上界。

从正能量经有界有限项分离与 Cauchy，得到某个固定区间、固定模 $D$ 和一个单独标签 $Z=F_*H G_{B,v}$ 满足
$$
 \frac1{\kappa'Q'}\sum_{w\le Q'}
   \left|\frac1{\nu T'}\sum_{\substack{h/T'\in I\\h\equiv b_0\bmod D}}
          C(w+hQ') Z(w+hQ')\right|^2\gg 1.                          \tag{S13}
$$
若 $Z$ 是端点共轭可对整和取共轭。$F_*$ 在平凡相位下取 $F(d\,\cdot)-b(F)$，非平凡相位下取 $F(d\,\cdot)$。旧权 $H$ 为此前选中的有限个 $G_{B,v}$ 的乘积。

从 (S13) 平移到完整能量时，不能只用逐点上界 $1/\nu$。用长度至多 $\epsilon T'$ 的任一位置子区间代替内和，展开绝对平方，非对角用上式和 $J(l)$ 的有界平均，对角用单端密度 $\kappa'\nu$。其归一均方
$$
              \ll \epsilon^2+\frac1{\nu T'}+o(1).
$$
因此把起点加上 $k_0 DQ'$，$0\le k_0\le\epsilon T'/D$，原窗口的两条边变化在均方根中为 $O(\epsilon)+o(1)$。按 [AMPLIFY §5](../X59/AMPLIFY.md) 的方法保留统一截断 $z_*(t)=C(t)Z(t)1_{0<t\le C_1Y}$，所有这些平移段互不相交，共 $\gg T'$ 段。故
$$
  \frac1{\kappa'\nu^2Y}\sum_{w\in\mathbb Z}
       \left|\frac1{T'}\sum_{\substack{h/T'\in I\\h\equiv b_0\bmod D}}
                   z_*(w+hQ')\right|^2\gg1.                         \tag{S14}
$$

## 7　相关树保持固定比例

展开 (S14)。对任何非零位移 $h$ 有
$$
     \frac1{\kappa'\nu^2Y}\left|\sum_w\overline{z_*(w)}z_*(w+hQ')\right|
                    \ll J(h)
$$
由 (S2) 与 §2。对角的贡献 $\ll1/(\nu T')=o(1)$。各非对角的系数至多 $O(1/T')$。因 $J$ 存在有界二阶平均，可先删 $J(h)>C_2$ 的位移，损失 $O(1/C_2)$。再删 $|h|\le\epsilon T'$，损失 $O(\epsilon)+o(1)$。于是正比例的正位移 $h\asymp T'$ 给出固定下界，且
$$
              J_S(hQ')\le J(h)J_S(Q')\le C_2 C_0 .
$$
这些位移的配对密度 $\kappa'\delta_{hQ'}$ 与 $\kappa'\nu^2$ 可比，固定内窗截断误差也由 §2 控制。故每个子输入均适用 §3，基准 $Y$，互素模从此保持 $[X,r]$，后续不附加进程。把该过程执行到共 360 层，按 [ITERATE §3](../X59/ITERATE.md) 取固定有限参数分类的正比例子树。

所有叶子的最终标签相同，包括 (S12) 的 $C$ 和统一截断。末端尺度
$$
     Y_f=X\prod_{i\le360}T_i,\qquad
       L^{9.5}<Y_f/(rX)<L^{10.5}.
$$
第一层位移箱长度为 $T_1/r$ 的固定倍，其余开放的箱长为 $T_i$ 的固定倍，均介于 $L^{.02}$ 和 $L^{.04}$。

## 8　允许总质量为 $O(P)$ 的乘积频率引理

以下 $P=\log L$。对叶子公共的末端标签 $z_*$ 取测度
$$
            d\mu(\theta)=\frac{|\widehat z_*(\theta)|^2}{\kappa'\nu^2 Y_f}\,d\theta .
$$
Parseval 给 $\mu(\mathbb R/\mathbb Z)\ll1/\nu\ll P$，它可能趋于无穷。最后一层的 (S14) 在频率上乘了模长 $\ll\min(1,1/(T_{360}\|D Q\theta\|))$ 的有限等比和的模平方。取 $\epsilon=P^3/T_{360}$，舍去 $\|DQ\theta\|>\epsilon$ 的代价 $O(P^{-5})$。于是对于正比例的全箱有序元组，
$$
            \mu\{\|D r X\theta\prod_{i<360}h_i\|\le\epsilon\}\gg1.
$$
在全部箱内对频率出现次数取平均，有固定正质量的频率满足命中比例至少 $P^{-2}$。这里使用 $\mu$ 在低比例集上贡献最多 $O(P^{-1})$。

现给 [ITERATE (9)](../X59/ITERATE.md) 的定量版。设 $s$ 固定，$K_i\ge L^{.02}$，且 $0<\epsilon\le L^{-.01}$。若命中事件
$$
        \|\xi h_1\cdots h_s\|\le\epsilon,\quad 1\le h_i\le K_i
$$
的比例至少 $\eta\ge P^{-A}$，则有 $d_0\le P^{A'}$ 使
$$
                   \|d_0\xi\|\le\frac{P^{A'}\epsilon}{K_1\cdots K_s},
                     \qquad A'=A'(A,s).
$$
对 $s=1$，两相邻命中间隔可取 $d_1\le2/\eta$，$\Delta=\|d_1\xi\|\le2\epsilon$。$\Delta=0$ 时已得。否则按 $h\bmod d_1$ 排列，命中总数不超过
$$
 (3d_1+K_1\Delta)(1+2\epsilon/\Delta)
                   \ll d_1\epsilon/\Delta+K_1\epsilon.
$$
非零的 $\Delta\ll d_1\epsilon/(\eta K_1)$。一般 $s$ 时，至少 $\eta/2$ 比例的其余元组对第一坐标有至少 $\eta/2$ 比例的命中。选同一 $d_1$ 的子族，比例 $\gg\eta^2$，新的阈值为 $O(\eta^{-2}\epsilon/K_1)$。归纳即得，指数可很大但固定有限。

应用此引理并取有限幂次的并集，存在某个固定 $A_0$，使
$$
    \sum_{1\le a_0\le P^{A_0}}
       \mu\{\|M'\theta\|\le P^{A_0} M'/Y_f\}\gg1,\qquad
                     M'=a_0 rX .                                    \tag{S15}
$$
因为 $\prod_{i<360}K_i\asymp\prod_{i<360}T_i/r$，且 $D$ 固定，$a_0$ 已吸收 $D$。这一步只在频率上损失 $P$ 的固定幂。

## 9　主特征可节省 $P$ 的任意固定幂

下文记 $\langle G\rangle_X=X^{-1}\sum_{v\le X}G(v)$，标签允许依赖 $N$。先设 $U_0$ 模长至多 2 并在标记素数 $p\in\mathcal J$ 满足 $U_0(pv)=\zeta U_0(v)$。取
$$
     a_J=L^{.0893},\quad b_J=L^{.0899},\quad h_J=L^{.0892},\quad
     \mathcal J=\{p:a_J<\log p<b_J,\ p\nmid N\}.
$$
对 $|\log(Y_0/X)|\le h_J$ 和支撑于 $[P^{-C},C_3]$、上确界与总变差均为 $O(P^C)$ 的测试 $V$，有
$$
  \frac1{Y_0}\sum_v U_0(v)V(v/Y_0)
   =\langle U_0\rangle_X\int V +O_C(L^{-c_4}),\qquad c_4>0.           \tag{S16}
$$
可取 $c_4=10^{-5}$。关键是用完整标记来避免 $1/\sqrt{\log L}$ 损失。

记 $\omega_{\mathcal J}$ 为不同标记素数的个数。用
$$
     \sum_{p\mid n,\ p\in\mathcal J}\frac1{1+\omega_{\mathcal J}(n/p)}
$$
替代 1。此量在 $[0,1]$，有标记且无标记素数的平方时等于 1。无标记的密度由 §2 的第一轮 CRT 至多
$$
       \prod_{p\in\mathcal J}(1-1/p)+O_A(L^{-A})
                     \ll a_J/b_J=L^{-.0006}.
$$
这里 $\log p<L^{.09}$，与原 CRT 的截断预算相容。平方的密度 $\ll e^{-a_J}$。置 $n=pv$ 后商系数精确为 $\zeta U_0(v)/(1+\omega_{\mathcal J}(v))$，与 $p$ 无关。沿 [AUDIT (A2)](AUDIT.md)，换成核积分
$$
  \zeta\int V(s)\sum_v\frac{U_0(v)}
                  {v(1+\omega_{\mathcal J}(v))}
            k\big(\log(Y_0s/v)\big)\,ds,\qquad
            k(w)=1_{a_J<w<b_J}/w.
$$
此处没有 $1/K$。素数定理和分部求和的误差 $\ll_{A,C}P^C b_J a_J^{-A}$，对任意固定 $A$ 成立，剔除 $p\mid N$ 的误差 $\ll_C P^C L e^{-a_J}$。对数平移 $|\log(Y_0s/X)|\le2h_J$ 时，核的一范数改变量 $\le4h_J/a_J$，对应离散和的差也 $\ll h_J/a_J+X^{-1/3}$，用 $v>X^{1/2}$ 和分部求和即可。把自变量换成 $\log(X/v)$ 后剩下与 $Y_0,s$ 无关的同一常数。与 $Y_0=X,V=1_{[L^{-.0001},1]}$ 比较得到 (S16)，这里单独用的 $V$ 有更小的左端，其对数仍为 $O(P)$，原和舍去的部分至多 $O(L^{-.0001})$。上述误差均被 $L^{-c_4}$ 吸收。

令 $U_0=C F_*$，其中 $C$ 如 (S12)。删去 $H$ 的 $p\mid N$ 部分，归一绝对误差 $O_C(P^C L/L^{83})$。其余 $p$ 的单点因子记 $h_p$。如 AUDIT (A3) 有 $U_0H=U_0*\alpha$，$\alpha(p)=\zeta(h_p-1)$、高次幂为零，$\sum|\alpha(d_1)|/d_1\ll1$ 且对数矩 $\ll L^{.089}$。取 $\log d_1\le h_J/2$ 用 (S16)，大于此处的尾 $\ll_C P^C L^{.089}/h_J$。故
$$
 \frac1{Y_f}\sum_v C(v)F_*(v)H(v)V(v/Y_f)
   =\left(\sum_{d_1}\frac{\alpha(d_1)}{d_1}\right)
                         \langle C F_*\rangle_X\int V
           +O_C(L^{-c_4/2}).                                         \tag{S17}
$$
无相位时 $\langle C F_*\rangle_X=0$，因 $b(F)$ 按精确样本定义。

若 $\zeta\ne1$，令 $\mathcal T$ 为 $L^{.04}<\log p<L^{.04}P^R,\ p\nmid N$ 的素数，$R$ 任意大但固定。这些素数仍在删去段，且与 $\mathcal J$ 不交。$U_1(v)=U_0(v)\zeta^{-\Omega_{\mathcal T}(v)}$，有 $U_0=U_1*\beta_1$，$\beta_1(p^k)=(\zeta-1)\zeta^{k-1}$ 于该段，其他素数幂上为零。此时 $\sum|\beta_1(d_1)|/d_1\ll_R P^{2R}$，对数矩 $\ll_R P^{3R}L^{.04}$。同样应用 (S16)，在 $X$ 上的硬边界用上段的截取办法，可得
$$
 \left|\langle U_0\rangle_X\right|
   \le 2\left|\prod_{p\in\mathcal T}\frac{1-1/p}{1-\zeta/p}\right|
            +O_R(L^{-c_4/2})
   \ll_R P^{-R(1-\Re\zeta)}+L^{-c_4/2}.
$$
故 (S17) 的左边对每个固定 $A$ 都 $\ll_{A,C}P^{-A}$。这里的 $R$ 在频率和测试参数都固定后选取，允许依赖固定相位。

## 10　末端模中的所有有效类都是单位

固定 (S15) 的 $A_0$。在 $M'=a_0rX$ 的全部候选中 $a_0\le P^{A_0}\le L^{83}$ 最终成立，故 $C(v)=1$ 强制 $(v,M')=1$。这去掉了末端公因子分层与小组投影。先把 $z_*$ 中的硬截断换成光滑函数 $V_0(v/Y_f)$，在两端宽 $P^{-E}$ 内变化，支撑为 $[P^{-E},C_1+1]$，固定阶导数 $\ll_j P^{jE}$。由 Parseval 与 $\kappa'^{-1},\nu^{-1}\ll P$，每个模的总均方误差 $\ll P^{3-E}+o(1)$，取 $E>2A_0+20$。

记 $Z_0=C F_* H$，$\widetilde V_b(s)=V_0(s)e(bs)$，$|b|\le P^{A_0}$。拆成 $M'$ 个频率窗，按剩余类正交再按特征正交，光滑版的每一项为
$$
   \frac{M'}{\kappa'\nu^2Y_f^2\,\varphi(M')}
        \int_{-P^{A_0}}^{P^{A_0}}
          \sum_{\chi\bmod M'}
       \left|\sum_v Z_0(v)\chi(v)\widetilde V_b(v/Y_f)\right|^2\,db .
                                                                    \tag{S18}
$$
主特征和由 (S17) 后的界，即使乘遍所有 $P$ 的固定幂后仍为 $o(1)$，因为 $M'/\varphi(M')\ll P$。

非主特征按 [UNITS §5](UNITS.md) 和 [MIX §3](MIX.md) 处理。先以完整标记代替 1，漏标与平方的全局 Parseval 误差 $\ll P^3 L^{-.0006}$。标记素数在 $\mathcal J$，与 $M'$ 互素且不进入 $H$，因此 $Z_0(pv)=\zeta Z_0(v)$。每个二倍盒 $p\asymp H_0$ 上，商范围 $\le C'Y_f/H_0<M'$，Mellin 分离后，非主的素数和由 Dirichlet GRH 与分部求和界为
$$
                   \ll \sqrt{H_0}\, L^2(1+|t|),
$$
$t$ 为 Mellin 实频率，去掉 $p\mid N$ 的额外 $O(L)$ 也被吸收。商的均方根由完整特征正交至多 $O(\sqrt{Y_f/H_0})$。平滑测试的 Mellin 变换按权 $1+|t|$ 的可积范数至多 $P^{O(E+A_0+1)}$，因为对数支持长度为 $O_E(\log P)$，固定阶导数有上述界。共 $O(L)$ 个盒，故单个 $b$ 的特征均方根至多
$$
                \ll P^{O(E+A_0+1)} L^3\sqrt{Y_f}.
$$
所有 (S18) 的非主总贡献
$$
             \ll P^{O(E+A_0+1)} L^6\,\frac{rX}{Y_f}=o(1).
$$
上述所有 Parseval 误差加在 $P^{A_0}$ 个模上仍趋零，矛盾于 (S15)。相乘相位不为 1 的情形已在 §5 结束。两相位均为 1 时交换两端，$a$ 换成 $X+\sigma a\bmod r$，必要时采用负向位移。指定的两类均为单位，$C$ 始终相同，$b(G),b(F)$ 因而使用同一基准。取固定光滑测试的单独常量项用 §2，得 (S1)。

## 11　参数与下一步

* $83$ 可换为任意固定 $b\in[.00002,83]$，$z=L^b$。此时仍保留全部进程素因子，(S5) 中 $\beta$ 与 $b$ 的比给固定常数。也可对 $S$ 保留任选的素数子集，只须保证 $C=1$ 排除所有末端 $a_0$ 的素因子。例如保留所有 $p\le\exp((\log P)^2)$，另将进程素因子强制作为两侧单位条件即可。此时命题的预筛、单端均值和 $D_{X,r}$ 都须按所选集合一起改写。
* 该命题证明稀疏样本的相对误差。即使预筛到 $L^{83}$，仍允许 $p>L^{83}$ 的非平凡小因子。两数为素数这个事件相对该样本的质量仍趋于零。若把筛界继续提高到 $\exp(L^\gamma)$，这里 (S5) 右侧的常数失去一致性，且原辅助素数可能也被筛掉。
* 局部核的精确检查见 `python3 -B sift_test.py`，与 RESIDUE 的进程检查互补。
