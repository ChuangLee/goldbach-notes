# 率失真最优后验给出的上界

2026-12-16 [B] X73 独立新稿，状态为推过。下文不调用 CSP.md、SQUARE.md 的编码。保留它们以独立校验命题。这里只用有限集合，最后取有限近似。自然对数计信息。所有常数绝对。

## T0　两个结论

设 $i\le s$，$u\le m$，偏置 $c_{iu}$ 为固定实数，$g_i$ 为独立标准高斯或独立公平符号。记
\[
 Z_i(f)=\max_{u\le m}(c_{iu}+\langle v_{iu},f\rangle).
\]
1. 在 Hilbert 空间中 $\|v_{iu}\|\le1,\ \|f\|\le1$ 时
\[
 E\sup_f\sum_i g_i Z_i(f)\lesssim \sqrt{s\log(2m)} .\tag{T1}
\]
2. 列 $y$ 服从有限概率 $\nu$，$v_{iu}(y,a)\in[-1,1]$，每列 $f_y$ 任取 $[B]$ 上的概率分布。普通 Hilbert 空间 $H=L^2(\nu;\ell_2^B)$，即 $\langle v,f\rangle=E_y\sum_a v(y,a)f_y(a)$。则
\[
 E\sup_f\sum_i g_i Z_i(f)
 \ \lesssim\ \sqrt{s\,\log(2B)\log(2m)\log(2mB)} .\tag{T2}
\]
两式没有样本量或列数的额外对数。T2 右端在 $m$ 或 $B$ 单独小的区间另可用标量估计改进。若 $B=1$ 左侧单边期望为零。

## T3　最优通道与后验

对有限参数先验 $F$ 及可取作均值的紧凸域 $\mathcal D$，考虑重构变量 $Y\in\mathcal D$。失真 $d(f,y)$ 稍后给出。最小化
\[
 I(F;Y)+E d(F,Y).
\]
以下直接证明所用的最优性形式。最大化
\[
 \Psi(Q)= E_F\log \int_{\mathcal D}e^{-d(F,y)}Q(dy)
\]
其中 $Q$ 是重构参考分布。两种失真的 $e^{-d(f,y)}$ 都在紧域上连续，约定 $e^{-\infty}=0$，且至少有使每个正概率 $f$ 的积分都正的分布。向量 $(e^{-d(f,y)})_f$ 的凸包紧，故最优 $Q$ 存在并可取有限支撑。写 $Z_f=\int e^{-d(f,y)}Q(dy)>0$，由向单点 $z$ 移动少量概率的方向导数得到
\[
 E_F[e^{-d(F,z)}/Z_F]\le1\quad\text{对所有 }z.
\]
在 $Q$ 的正概率支撑上必为等号。构造 $P(Y=y|F=f)=Q(y)e^{-d(f,y)}/Z_f$，其输出边缘即 $Q$，目标值为 $-\Psi(Q)$。其他任意通道按其输出边缘作参考，由 KL 非负得到目标值至少 $-\sup\Psi$。于是最优通道的每个正概率后验满足
\[
 E[\exp(d(F,y)-d(F,z))\mid Y=y]\le1 .\tag{T3}
\]
当有无限失真时，给定 $y$ 的后验只含 $d(F,y)<\infty$ 的叶。上式在参考先验求和中只删去非负项，方向正确。

两种失真均为 Bregman 散度，右端点的最优重构是 $Y=E[F|Y]$。直接地，若把每个 $y$ 换成后验均值 $p$，互信息不增，条件期望失真下降 $d(p,y)$，除 $p=y$ 外为严格下降，故必有此等式。

取半正定算子 $G$、尺度 $\tau>0$，用如下失真。Hilbert 情形的域取有限参数的线性张成中的闭单位球，但可把变分点放到整个有限维空间。给定任意通道投影为各后验均值后都在单位球内且目标不增，所以前述最优 $Q$ 在更大域仍最优，T3 对任意有限向量 $z$ 成立。列标签情形以各列概率单纯形之积为域。
\[
 d_\tau(f,p)=\tau^{-1}d_0(f,p)+\frac1{2\tau^2}\langle G(f-p),f-p\rangle,
\quad
 d_0(f,p)=
 \begin{cases}
   \frac12\|f-p\|^2,&\text{Hilbert},\\
   E_y D_{\rm KL}(f_y\|p_y),&\text{列概率}.
 \end{cases}
\]
对任意向量 $h$，T3 蕴含
\[
 \log E[\exp\langle h,F-p\rangle\mid Y=p]
 \le \sup_z\{\langle h,z-p\rangle-d_\tau(z,p)\}.\tag{T4}
\]
证明取右侧的最大点 $z$。列概率情形先限制在各 $p_y$ 支撑的面，正概率坐标上的熵导数保证 $z$ 在这些面内相对内部。其一阶条件为 $h=\nabla_1 d_\tau(z,p)$，可相差一个垂直于该面平行空间的向量。Bregman 恒等式给
$d_\tau(F,p)-d_\tau(F,z)=\langle h,F-p\rangle-\langle h,z-p\rangle+d_\tau(z,p)$。代 T3 即得。

T4 直接给出三种估计。

- 若 $h$ 属于 $G$ 的像空间，舍去 $d_0$ 得 $\langle h,F-p\rangle$ 条件次高斯方差代理 $\tau^2\|G^{-1/2}h\|^2$，逆在像空间取。
- Hilbert 情形对任意 $h$ 的另一代理为 $\tau\|h\|^2$。列概率情形，舍去二次项，用逐列熵的共轭函数得
\[
 \log E e^{t\langle h,F-p\rangle/\sqrt\tau}
 \le\tau^{-1}E_y \log E_{a\sim p_y}
      e^{t\sqrt\tau(h(y,a)-E_{p_y}h(y,\cdot))} .\tag{T5}
\]
  条件仍给定后验码。因此对 $|h|\le1$ 逐点有绝对次高斯代理。对任意 $h$，二阶矩至多 $E_y\sum_a p_y(a)h(y,a)^2$。当 $|t|\sqrt\tau\|h\|_\infty\le1$ 时，右端至多 $C t^2 E_y\sum p_y(a)h(y,a)^2$，由有界区间上指数的二阶余项。
- 上述所有后验矩界对下一步均值增量 $p_{\rm next}-p$ 同样成立，直接用条件 Jensen。

## T6　对逐层互信息收费

为上确界选择有限最优策略 $F=F(g)$。$n=0,1,\ldots$，$\tau_n=2^{-n}$，初始码 $C_{-1}$ 平凡，$p_{-1}=E F$。给定累积码 $C_{n-1}$，对当前后验使用 T3 的最优通道，附加随机性给定 $F$ 后与 $g$ 独立。把新信息加入 $C_n$，记 $p_n=E[F|C_n]$，$\Delta_n=p_n-p_{n-1}$。$p_n$ 的条件均值增量正交，且 $p_n\to F$ 于均方，因为 T4–T5 对固定有限维每方向的后验方差至多常数乘 $\tau_n$。令
\[
 G=\frac1{s m D}\sum_{i,u}v_{iu}\otimes v_{iu},
 \quad D=1\text{ 或 } B
\]
分别对应 Hilbert 与列概率，$\operatorname{Tr}G\le1$。两种情形有
\[
 \sum_n\tau_n I(F;C_n)
 \lesssim 1\quad\text{或}\quad C\log(2B). \tag{T6}
\]
证明与不发消息、重构为 $p_{n-1}$ 比较，后验均值的 Bregman 恒等式给
\[
 \tau_n I(F;C_n|C_{n-1})
 \le E d_0(p_n,p_{n-1})+
       (2\tau_n)^{-1} E\langle G\Delta_n,\Delta_n\rangle .
\]
第一项求和为至多 $1/2$ 或 $\log B$。第二项中 $G$ 的特征值 $\lambda\le\tau_n$ 的部分求和至多 $\frac12\sum_n E\|\Delta_n\|^2\le1/2$。当 $\lambda>\tau_n$ 时必有 $n\ge1$，该特征方向的增量条件方差至多 $\tau_{n-1}^2/\lambda$，乘 $\lambda/(2\tau_n)$ 给 $2\tau_n$。对 $n$ 求和至多 $4\lambda$，再对方向求和至多四。累积互信息按链式展开，几何求和只多因子二。

令 $z_n=E[Z(F)|C_n]$。任何码 $C$ 都有 $E\|E[g|C]\|_{\ell_2^s}^2\le2 I(g;C)$，此处 $\ell_2^s$ 为普通未归一范数。证明每个条件分布对 $t\cdot g$ 用熵变分不等式和 $E e^{t\cdot g}\le e^{\|t\|^2/2}$，再对 $t$ 最优化。故按 $z_n-z_{n-1}$ 望远镜并用 Cauchy，
\[
 E\langle g,Z\rangle
 \le \sqrt{2\sum_n \tau_n I(F;C_n)}
      \left(\sum_n \tau_n^{-1} E\|z_n-z_{n-1}\|_{\ell_2^s}^2\right)^{1/2}.
 \tag{T7}
\]
右侧后一个和至多 $C s+2\sum_n\tau_n^{-1} E\|Z-z_n\|_{\ell_2^s}^2$，因为每行真输出差至多二，且条件均值为最小均方估计。

## T8　把输出误差改成两个谱问题

令 $U_i=U_i(F)$ 为终叶的一个固定最优标签，$F'$ 是给定 $C_n$ 后重新抽的独立后验叶。逐行比较两个极大值，上界用 $U_i(F)$，下界用 $U_i(F')$。对称性与平方三角不等式给
\[
 E|Z_i-z_{n,i}|^2\lesssim
 E|\langle v_{i,U_i},F-p_n\rangle|^2
 +E|\langle v_{i,U_i},F'-p_n\rangle|^2 .\tag{T8}
\]
第一项中，$v_{i,U_i}$ 在同一完整路径上固定，故
\[
 \sum_n \frac{|\langle v_{i,U_i},F-p_n\rangle|^2}{\tau_n}
 \le C\sum_{n\ge0}\frac{|\langle v_{i,U_i},\Delta_{n+1}\rangle|^2}{\tau_n} .
\]
这是核 $2^{-j/2}$ 的 $\ell_1$ 卷积，先对有限末端使用再取极限。第二项中，$F'$ 条件于 $C_n$ 与 $U_i$ 独立，直接用各方向条件方差。以下分别核对两部分。

## T9　Hilbert 最优界

设 $\Pi_n$ 为 $G$ 的谱 $\lambda\ge \tau_n/m$ 部分。低谱 $\lambda<\tau_n/m$ 付所有行标签的和，因为对任意 $h$，
\[
 \frac1{s\tau_n}\sum_{iu}|\langle (I-\Pi_n)v_{iu},h\rangle|^2
 \le \|h\|^2 .
\]
对本叶增量 $h=\Delta_{n+1}$ 的求和至多一。交叉叶要仔细处理，$h=F'-p_n$ 的普通平方和可能含过多尺度。改回特征值的原系数 $m\lambda/\tau_n$。每个方向 $e_\lambda$ 的交叉方差为
$\sum_{j>n} E|\langle \Delta_j,e_\lambda\rangle|^2$，而
\[
 \sum_{n:\lambda<\tau_n/m} m\lambda/\tau_n\le2 .
\]
故交叉低谱的总成本也至多二。

对固定 $v=v_{iu}$，令
\[
 B_n(v)=\sum_{\lambda\ge \tau_n/m}
             \min(1,\tau_n/\lambda)|\langle v,e_\lambda\rangle|^2 .
\]
由 T4 的完整二次式，$\langle\Pi_n v,\Delta_{n+1}\rangle/\sqrt{\tau_n}$ 条件次高斯方差代理至多 $B_n(v)$。相同的条件二阶矩界适用于交叉叶。对每个固定 $v$，$B_n(v)\le1,\ \sum_n B_n(v)\lesssim\log(2m)$，逐个方向对中间区间数档和尾部几何求和可见。于是对某个绝对 $c>0$，
\[
 E[\exp(c|\langle\Pi_n v,\Delta_{n+1}\rangle|^2/\tau_n)\mid C_n]
 \le \exp(C B_n(v)).
\]
逐次迭代，并合每行的 $m$ 个候选，得
$E\max_u\sum_n|\langle\Pi_n v_{iu},\Delta_{n+1}\rangle|^2/\tau_n\lesssim\log(2m)$。交叉叶用 $\sum_n E B_n(v_{i,U_i})$，因 $B_n$ 是固定数据，总和同界。代入 T8、T7 得 T1。

下界可取 $r=\lfloor\log_2 m\rfloor$，行数 $s=r$，基向量 $e_z$ 以 $z\in\{0,1\}^r$ 编号。第 $i$ 行取所有 $z_i=1$ 的 $e_z$ 并加零候选。参数 $f=e_z$ 给出全部二元向量，公平符号的宽度至少 $r/2$。复制各行可将规模推广到 $s$ 为 $r$ 的任意倍数。故 T1 对字母表的幂最优。


## T10　列概率的低谱与交叉叶

以下 $L=\lceil\log_2(2mB)\rceil$，$w_n=(p_n+\mathrm{unif}_B)/2$。以 $\langle h,g\rangle_{w_n}=E_y\sum_a w_n(y,a)h(y,a)g(y,a)$ 作加权内积。令
\[
 t_n=\frac{\tau_n}{mB^2},\quad h_n=B\tau_n,\quad
 V_n^-=\operatorname{span}\{e_\lambda:\lambda\ge t_n\},\qquad
 V_n^+=\operatorname{span}\{e_\lambda:\lambda\ge h_n\}.
\]
对这两个固定的谱空间，以当前 $w_n$ 投影分别记为 $P_n^-,P_n^+$。对一条原始行向量 $v$ 写
\[
 v=(I-P_n^-)v + (P_n^--P_n^+)v + P_n^+v.
\]
第一项为低谱残差，第二项为中部 $R_n(v)$，最后为高部。$w_n$ 对所有行和标签完全相同。第一项与 $z$ 的普通内积等于 $\langle v,M_n z\rangle$，其中
\[
 M_n z=w_n(I-P_n^-)(z/w_n).
\]
$M_n z$ 普通正交于 $V_n^-$，$\|M_n z\|_H\le\sqrt{2B}\|z\|_H$。因此
\[
 \frac1{s\tau_n}\sum_{iu}|\langle (I-P_n^-)v_{iu},z\rangle|^2
 =\frac{m B}{\tau_n}\langle G M_n z,M_n z\rangle
 \le 2\|z\|^2.\tag{T10}
\]
对本叶 $z=\Delta_{n+1}$ 跨层总和至多二。

交叉叶 $z=F'-p_n$ 需另行求和。把 $z$ 按普通谱正交分成 $z_{<t_n}$ 和 $z_{\ge t_n}$。在 $z_{<t_n}$ 上 $M_n$ 等于恒等，因为 $z_{<t_n}/w_n$ 加权正交于 $V_n^-$。于是逐方向使用
\[
 \sum_{n:\lambda<t_n} mB\lambda/\tau_n\le2/B,\qquad
 E|\langle z,e_\lambda\rangle|^2\le E|\langle F,e_\lambda\rangle|^2.
\]
这部分总成本有绝对界。在 $z_{\ge t_n}$ 上用 T10 最后一个上界。对每个方向，$t_n\le\lambda\le\tau_n$ 的尺度只有 $O(L)$ 个，使用刚才的无条件二阶矩上界。$\lambda>\tau_n$ 时用 T4 后验方差上界 $\tau_n^2/\lambda$，跨尺度几何求和至多 $C\lambda$。所有方向求和得到 $O(L)$。这说明两叶低谱残差均已处理。

## T11　高部与中部的可预测能量

固定 $v=v_{iu}$，记
\[
 q_n=P_n^+v,\quad
 r_n=\|v-q_n\|_{w_n}^2,\quad
 \sigma_n=\|R_n(v)\|_{w_n}^2,\quad
 H_n=\tau_n\|G^{-1/2}q_n\|^2.
\]
$r_n,\sigma_n\in[0,1]$，且 $r_n$ 为关于 $C_n$ 的超鞅。因为 $w_n$ 为鞅，固定子空间最小残差关于权的函数为凹函数，子空间也在扩张。若取 $d=\lceil\log_2(mB^3)\rceil+1=O(L)$，则 $V_n^-\subseteq V_{n+d}^+$。因此
\[
 \sigma_n\le r_n-E[r_{n+d}|C_n].
\]
按 $n\bmod d$ 分组，每组的非负可预测下降有指数尾。具体地，若适应的非负量每步至多一，且每个时刻完成后其未来和的条件期望至多一，则本组和 $S$ 满足 $E S^p\le 2^p p!$。对有限截断按指标非降顺序展开幂次，最后指标等于前一指标用单步界，严格大于时对其余全部取值求和用条件界，逐次归纳即可。取每行 $m$ 个候选的最大值，组间相加，
\[
 E\max_u\sum_n\sigma_n(v_{iu})\lesssim L\log(2m).\tag{T11}
\]

为估高部，用 $q_{-1}=0$ 及 $D_n=\min(1,\|q_n-q_{n-1}\|_{w_n}^2)$。$n\ge1$ 时由投影勾股
\[
 E[D_n|C_{n-1}]\le r_{n-1}-E[r_n|C_{n-1}].
\]
$n=0$ 只付一。故上段单组指数尾给 $E\max_u\sum_n D_n(v_{iu})\lesssim\log(2m)$。由于 $w_n\ge1/(2B)$，$\|q_n\|_H^2\le2B$，即使发生截断也有 $\|q_n-q_{n-1}\|_H^2\le8B D_n$。差向量属于同一时刻的谱空间 $V_n^+$。从而
\[
 \sqrt{H_n}\le \sum_{j\le n}
 \sqrt{\frac{\tau_n}{B\tau_j}}\|q_j-q_{j-1}\|_H
 \le \sqrt{8}\sum_{j\le n}2^{-(n-j)/2}\sqrt{D_j}.
\]
于是 $E\max_u\sum_n H_n(v_{iu})\lesssim\log(2m)$，且 $H_n\le2$。由 T4，高部的 $\langle q_n,\Delta_{n+1}\rangle/\sqrt{\tau_n}$ 条件次高斯方差代理至多 $H_n$，因而对绝对常数 $c,C$ 有
\[
 E\big[e^{c|\langle q_n,\Delta_{n+1}\rangle|^2/\tau_n-C H_n}\mid C_n\big]\le1 .
\]
逐次迭代后对 $u$ 取最大，得每行的高部本叶增量平方除以 $\tau_n$ 后跨层和的最大值期望至多 $C\log(2m)$。对交叉叶的高部和中部，只需分别用 $H_n$ 与 $2\sigma_n$ 作条件二阶矩上界，后者由 $p_n\le2w_n$ 和 T5。由于给定 $C_n$ 时交叉叶与实际标签独立，累加代价由本段和 T11 界住。

## T12　有界原行和中部投影共同控制本叶

固定 $i,u,n$ 与 $C_n$。简写
\[
 R=R_n(v),\quad \sigma=\sigma_n(v),\quad
 X=\frac{\langle R,\Delta_{n+1}\rangle}{\sqrt{\tau_n}},\quad
 W=\frac{\langle v,\Delta_{n+1}\rangle}{\sqrt{\tau_n}},\quad
 Z_*=\min(|W|,|X|).
\]
由 T5，$E[X^2|C_n]\le2\sigma$，且 $\Pr(|W|>x|C_n)\le2e^{-c x^2}$。投影的单个坐标可能很大，尚有
\[
 \sqrt{\tau_n}\|R\|_\infty
 \le\sqrt{\frac{\tau_n}{B t_n}}\|R\|_H
 \le \sqrt{2mB^2\sigma}.
 \tag{T12}
\]
第一步因为 $R\in V_n^-$，而 $G$ 的每个求值坐标的对角核至多 $1/B$。明确地，$\sum_\lambda\lambda |e_\lambda(y,a)|^2=(smB)^{-1}\sum_{iu}|v_{iu}(y,a)|^2\le1/B$，由谱展开和 Cauchy 得式。只保留 $\nu$ 正支撑。

存在绝对常数使
\[
 E[e^{c_1 Z_*^2/L}-1\mid C_n]\le C_1\sigma/L .\tag{T13}
\]
证明。$\sigma=0$ 直接成立。其余取 $T^2=A\log(2/\sigma)$，$A$ 为足够大绝对常数。$Z_*>T$ 的部分，用 $W$ 的尾概率先积分 $E[Z_*^2 e^{c_1Z_*^2/L}1_{Z_*>T}]$，取 $c_1$ 充分小即得 $O(\sigma)$。若 $\sigma\ge(2mB)^{-A'}$，$T^2=O(L)$，其余部分用 $E X^2\le2\sigma$ 直接成立。这里 $A'$ 是可任取的充分大绝对常数。

当 $\sigma<(2mB)^{-A'}$ 时，T12 保证 $T\sqrt{\tau_n}\|R\|_\infty\le1$。由 T5 的二阶余项，对 $|t|\le T$ 得 $\log E e^{tX}\le C t^2\sigma$。特别地 $T^2\sigma\lesssim1$，故 $E[\cosh(TX)-1]\lesssim T^2\sigma$。在 $|X|\le T$ 处
\[
 X^2 e^{c_1 X^2}\lesssim \frac{\cosh(TX)-1}{T^2}
\]
因为 $X^2\le T|X|$ 且 $\xi^2 e^{c_1|\xi|}\lesssim\cosh \xi-1$。在 $|X|>T$ 但 $Z_*\le T$ 处，同一右侧仍界住 $Z_*^2 e^{c_1 Z_*^2}$，由单调性可见。故剩余部分的期望也是 $O(\sigma)$。再用 $e^x-1\le x e^x$ 得 T13。

由 T13 及条件指数超鞅，
\[
 E\max_u \left(\sum_n Z_{*,iu,n}^2-C\sum_n\sigma_n(v_{iu})\right)
 \lesssim L\log(2m).
\]
结合 T11 即 $E\max_u\sum_n Z_{*,iu,n}^2\lesssim L\log(2m)$。为返回原始值，使用确定性不等式
\[
 |W|\le Z_*+
   \frac{|\langle (I-P_n^-)v,\Delta_{n+1}\rangle|+
         |\langle P_n^+v,\Delta_{n+1}\rangle|}{\sqrt{\tau_n}}.
\]
低部在行上平均用 T10，高部用 T11 后的估计。故 T8 的两个误差在行上平均、除以 $\tau_n$ 再求和，共为 $O(L\log(2m))$。代回 T7 与 T6 即得 T2。

## 用回共同变量样本

在 [APPLICATIONS.md](../X73/APPLICATIONS.md) 的 A1 里取 $B=1+2dm^{k-1}$。分数标签和纯标签的共同非凸值域均有期望 Hausdorff 距离
\[
 O\!\left(
 k^{3/2}\sqrt{\frac{\log(2B)\log(2m)\log(2mB)}{q}}\right).
\]
标量常成功概率的估值样本量为 $O(k^5\log^3(2m)/\epsilon^2)$。对数幂还差一，已有一般布尔谓词下界见 [AND.md](../X73/AND.md)。元数多项式因子未作最优化。
