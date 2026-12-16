# 以基准列补足各似然带，宽度降到字母表平方对数

2026-12-16 [B] X73 追加，状态为推过。沿用 [CSP.md](../X73/CSP.md) 的 C0–C3、C4 首段的固定子空间与加权残差、[RANDOM-CODE.md](RANDOM-CODE.md) 的 R1。下面给出可单读的新增构造。原证明的 C5 重列、轻列、C8、C9 均不再需要。

## 1　目标与总体安排

令 $|W_{iu,yv}|\le1$，$i\in[s]$、$u\in[m]$、$y\sim\nu$、$v\in[B]$。$F$ 是每个 $y$ 上任取的概率向量。对任意固定实数偏置 $c_{iu}$，写
\[
 A F(i,u)=E_y\sum_v W_{iu,yv}F_{yv},\qquad
 Z_i(F)=\max_u(c_{iu}+ A F(i,u)).
\]
若 $g_i$ 是独立标准高斯或公平符号，则
\[
 \boxed{E_g\sup_F\sum_i g_i Z_i(F)\ \lesssim\ \sqrt s \log^2(2mB).}\tag{S0}
\]
$B=1$ 时参数只有一个。一般情形用有限策略集及有限列证明，最后用连续性。各处对数除注明底数外均为自然对数。

核心困难在于按后验选择稀疏列原子时，单独给出稀疏地址会付 $\log(1/\epsilon)$。这里把某个似然带的质量 $\epsilon$ 用已知基准分布补足到 $q\ge\epsilon$。样本只看到一列一标签，无法区分它来自真实分量还是补足分量。相对于共同基准的平均对数密度至多 $C k\epsilon/q$，$k$ 是该带的对数似然上界。令 $q$ 不小于 $1/k^2$。这同时允许以普通有界列作为备用的均值估计。备用估计的剪裁宽度平方为 $kq=1/k$，对全部小质量带求和有界。

## 2　随机链与交叉标签

令 $F=F(g)$ 为给定有限策略集上的一个最优策略，分布 $\pi$。每行实际最优标签为 $U_i(F)$，按固定规则破平。所有编码只依赖 $F$，附加随机性在给定 $F$ 后与 $g$ 独立。第 $n\ge0$ 尺度的码为 $Y_n$，累积码 $C_n=(Y_0,\ldots,Y_n)$。若第 $n$ 层条件分布相对于一个不读取该次 $F$ 的参考分布的密度至多 $\exp(C2^n)$，则累积码仍有此界，常数扩大。参考律可依先前发出的信息而定。故只需
\[
 \sum_{n\ge0} 2^{n/2} E\|Z(F)-Z(F')\|_2 \lesssim L^2,\qquad
 L=\lceil\log_2(2mB)\rceil ,\tag{S1}
\]
其中该层的 $F,F'$ 给定 $C_n$ 后为独立的后验叶，$\ell_2(s)$ 范数用行平均。理由取代表 $z_n=E[Z(F)|C_n]$，对相邻代表点之差按参考律用高斯或符号尾界，再乘密度上界，详见 R1。两点差逐行至多二，尾积分可求和。有限策略可在足够晚的层补发完整编号。

使用 C2 的固定嵌套分区 $\mathcal P_t$。令 $p_t=E[F|\mathcal P_t]$，$\ell=2L$，
\[
 a=\max(0,n-\ell),\qquad b=n+\ell,\qquad
 p=p_a,\quad p'=p_b,\quad w=(p+\mathrm{unif}_B)/2.
\]
各层发送 $\mathcal P_a$，其他输入都只经 $\mathcal P_b$ 读取。附加随机数独立。因此 $C_n$ 给定 $\mathcal P_b$ 后与终叶条件独立，且包含 $\mathcal P_a$。在下式中 $n$ 可随条件省略。记
\[
 K_n=E_y D_{\rm KL}(p'_y\|p_y),\qquad
 J_{in}=I(U_i;\mathcal P_b\mid\mathcal P_a).
\]
按后验熵望远镜，每个一步变化在所有窗口重复至多 $2\ell$ 次，故
\[
 \sum_n E K_n\le2\ell\log B,\qquad
 \sum_n J_{in}\le2\ell\log m.\tag{S2}
\]
假设某个坐标误差 $X_{iu}=X_{iu}(F,Y_n)$ 满足
$E[e^{c X_{iu}^2}|\mathcal P_a]\le 1+C D_{iu}$，$D_{iu}$ 在 $\mathcal P_a$ 上可测。令 $\lambda_{iu}=\Pr(U_i=u|\mathcal P_a)$。则
\[
 E X_{i,U_i(F')}^2
   \lesssim E\sum_u\lambda_{iu}D_{iu}+J_{in}. \tag{S3}
\]
事实上，给定 $\mathcal P_a$，参考律保留 $(F,C_n)$ 并独立按 $\lambda_{iu}$ 抽取交叉标签。真实律相对它的平均 KL 等于 $I(U_i;C_n|\mathcal P_a)$，因为给定 $C_n$ 后交叉标签独立于 $F$。该量至多 $J_{in}$。用熵变分不等式和 $\log(1+x)\le x$ 即得。若 $E[X_{iu}^2|F]\le C B_{iu}(F)$，另有本叶估计 $E X_{i,U_i(F)}^2\le C E B_{i,U_i(F)}(F)$。后面分别求和两种界。

## 3　固定子空间与能量

使用 $H=L^2(\nu;\ell_2^B)$，输出空间 $K=\ell_2(s;\ell_2^m)$。$A:H\to K$ 的右奇异空间前 $2^t-1$ 个非零方向张成为 $V_t$，不足就取全部。$\Pi_t^w$ 是对同一个 $V_t$ 的 $w$ 加权正交投影，$\langle f,h\rangle_w=E_y\sum_v w_{yv}f_{yv}h_{yv}$。写 $v_{iu}(y,v)=W_{iu,yv}$ 并设
\[
 H_{iu}=\Pi_a^w v_{iu},\quad
 R_{iu}=(\Pi_b^w-\Pi_a^w)v_{iu},\quad
 T_{iu}=(I-\Pi_b^w)v_{iu},\quad
 \sigma_{iu,n}=\|R_{iu}\|_w^2\le1 .
\]
后续 $H_{iu}\delta,R_{iu}\delta,T_{iu}\delta$ 均按普通内积作用于列数组 $\delta$。

有三件来自 C2–C4 的基本估计。

1. $A(F-p')$ 可忽略，式 (S1) 的累计费用 $\lesssim 2^{-\ell/2}\sqrt{mB}$。此处奇异带分区按普通 $H$ 定义，未依赖后续的编码。
2. 如果已知粗码和半径 $\|\delta\|_H\le r$，可估计 $H_{iu}\delta$，忽略 $T_{iu}\delta$。在 $K$ 范数下，两误差之和乘 $2^{n/2}$ 至多
\[
 C\sqrt{B}\, r \left(\sum_{j<a}2^{-(n-j)/2}\sqrt{D_j}+2^{-\ell/2}\sqrt{D_b}\right).\tag{S4}
\]
这里 $D_j=E_j+E_{j-1}$，$E_j$ 是普通 $A$ 的第 $2^j$ 至 $2^{j+1}-1$ 个奇异值平方和，$E_{-1}=0$。估计头部的对数基数 $O(\sum_{j<a}2^j(1+n-j))=O((1+\ell)2^{n-\ell})$，$a=0$ 时费用为零。具体地，头部算子为 $A$ 作用于 $w\Pi_a^w(\delta/w)$，秩小于 $2^a$，中间变换范数至多 $\sqrt{2B}$。尾部的 $w(I-\Pi_b^w)(\delta/w)$ 在普通 $H$ 下垂直于 $V_b$，范数也至多 $\sqrt{2B}r$。按 C3、(C5) 的头带覆盖即得 (S4)。若每层多次使用 (S4)，只需把 $r$ 换成半径之和 $r_n$。跨层费至多 $C2^{-\ell/2}\sqrt{m B^2}(\sum_n E r_n^2)^{1/2}$，因为 $\sum_jD_j\le2mB$。
3. 对 $\mathcal P_b$ 可测的 $0\le B_{iu,n}\le C$，若 $E[B_{iu,n}|\mathcal P_a]\le C\sigma_{iu,n}$，则
\[
 E\max_{u\le m}\sum_n B_{iu,n}\lesssim \ell\log(2m).\tag{S5}
\]
 $\sigma$ 自身也可取为 $B$。对每个固定 $i,u$，$r_t=\inf_{h\in V_t}\|v_{iu}-h\|_{w_t}^2$，$w_t=(p_t+\mathrm{unif}_B)/2$，是 $[0,1]$ 取值超鞅。扩充子空间后在同一权下的最小残差下降恰为 $\sigma$，凹性给 $\sigma\le r_a-E[r_b|\mathcal P_a]$。对 $n\ge\ell$ 按 $a\bmod 2\ell$ 分组。每组任意一步开始的未来 $B$ 总和条件期望至多一个绝对常数，每步有绝对界。具体地，令 $S$ 为本组有限和，展开 $S^p$ 按非降指标排列。固定前 $p-1$ 个指标时，最后一个指标等于前一指标的项用单步界，大于前一指标的全部项用前一指标完成时的未来总和条件界。迭代给 $E S^p\le p! C^p$，从而有指数尾。对 $m$ 个候选取最大，期望 $O(\log(2m))$。最初 $n<\ell$ 直接计 $\ell$ 个单位。得 (S5)。

## 4　把变化分成若干概率均值

置 $k_{\max}=2^{\lceil\log_2 L\rceil}$。$k$ 取一、二、四、八直到 $k_{\max}$。在 $p'_{yv}>2p_{yv}$ 的位置，以 $k\le\log_2(p'_{yv}/p_{yv})<2k$ 分带，最高带接收其余所有更高比值。粗、细两端同时为零的项放入小变化。第 $k$ 带为 $E_k^\circ$，记
\[
  z_k=p'1_{E_k^\circ},\quad \epsilon_k=E_y\sum_v z_k(y,v),\quad
  \delta_k=z_k-\epsilon_k w,\qquad
  \delta_0=p'-p-\sum_k\delta_k .
\]
对正概率叶有 $p'>0\Rightarrow p>0$。有
\[
 \sum k\epsilon_k\lesssim K_n,\quad
 \|\delta_k\|_H\le 2\sqrt{\epsilon_k},\quad
 t^2=\|\delta_0/w\|_w^2\lesssim K_n,\quad t\lesssim1 .\tag{S6}
\]
首项由 $x\log x-x+1\gtrsim x\log x$ 对 $x\ge2$ 成立。第二项由 $z_k\le1$ 直接得。第三项在小变化处用二次下界，在大变化处 $\delta_0$ 只含 $-p$ 及总质量乘 $w$，用 $w\ge p/2$ 与 $\sum\epsilon_k\le1$。末项同理。令 $\kappa$ 为 $\max(2^{-n},\sum k\epsilon_k)$ 向上二进制舍入，$T$ 为 $\max(2^{-n},t)$ 向上舍入。于是
\[
 \sum_n E[\kappa+T^2]\lesssim 1+\ell\log B .\tag{S7}
\]
每层蓄意省去 $2^n<L^2$ 的编码，仅发常量，其对 (S1) 的代价 $O(L)$。其后发 $\kappa,T$ 及下述 $q_k$ 的编号和分类。总位数 $O(\log(n+2)+\log^2(2L))=O(2^n)$。

令
\[
 q_k=\max\{k^{-2},\ \text{向上二进制舍入的 }\epsilon_k\}.
\]
零质量时舍入值为零。若 $\epsilon_k\le k^{-2}$ 称小质量带，此时 $q_k=k^{-2}$。其余为大质量带，有 $q_k\le2\epsilon_k$。取公共列原子基准 $\mu(y,v)=\nu(y)w_{yv}$。真正要抽样的分布为
\[
 \rho_k(y,v)=\nu(y)\frac{z_k(y,v)+(q_k-\epsilon_k)w_{yv}}{q_k} .
\]
则 $\delta_k$ 对有界测试函数的积分是 $q_k$ 乘 $\rho_k$ 与 $\mu$ 的均值之差。有
\[
 D_{\rm KL}(\rho_k\|\mu)
 \le C k\epsilon_k/q_k. \tag{S8}
\]
核对时不能直接把 $z_k/\epsilon_k$ 与 $\mu$ 比较后保留 $\log(1/\epsilon_k)$。正确做法是直接对 $\rho_k/\mu=1-\epsilon_k/q_k+z_k/(q_k w)$ 取对数。$z_k/w\le 2^{Ck}$，最高带用 $w\ge1/(2B)$，又 $q_k\ge k^{-2}$。因此该对数上界 $Ck$。由 $\int\log(\rho_k/\mu)\,d\mu\le0$，分解 $\rho_k$ 的两个分量即可得到 (S8)。零密度处按极限处理。这里的关键是补足后共同抽样，不揭示该原子来自哪一分量。

## 5　编码与理想误差

小变化 $\delta_0$ 用 (S4) 处理头尾，中部用 R4 的截断高斯码，见第 8 节。各似然带联合发
\[
  N_k=\max\{k,\lceil 2^n q_k/\kappa\rceil\}
\]
个独立 $\rho_k$ 样本，初始时各带独立。相对于同样数量的 $\mu$ 样本，联合 KL 至多
\[
 C\sum_k N_k k\epsilon_k/q_k
 \lesssim 2^n+\sum_k k^2 \lesssim 2^n .
\]
最后用了 $2^n\ge L^2$ 与二进制带。取联合对数似然不超过 $C'2^n$ 的事件为条件，$C'$ 足够大时事件概率至少 $1/2$。因为对数似然负部在真实律下期望至多 $1/e$，正部期望至多 KL 加 $1/e$。截断后密度至多 $\exp(O(2^n))$。凡需独立性的估计一律先在截断前证明，再将非负期望至多乘二。对指数矩使用 $e^x-1$，保持常数项一不变。

小质量带另用 (S4) 发送头部，尾部忽略，半径取 $2\sqrt{\kappa/k}$。各带半径之和 $O(\sqrt\kappa)$，再加小变化头尾半径 $O(T)$。各头部对数基数之和 $O((1+\log L)(1+\ell)2^{n-\ell})=O(2^n)$，累计误差由 (S4)、(S7) 控制。

固定一行一标签，省略 $i,u$。令 $d_k=(H+T_{\rm tail})\delta_k$，$\mu_k=W\delta_k$ 为真实应计值。中带 $R\delta_k=\mu_k-d_k$。从同一批样本可算出
\[
 \widehat W_k=q_k(\overline W_{\rho_k}-E_\mu W),\qquad
 \widehat R_k=q_k(\overline R_{\rho_k}-E_\mu R).
\]
解码器只知道 $d_k$ 的头部估计 $\widehat d_k$，以下理想估计暂以真实 $d_k$ 代入。所有用 $d_k$ 的操作均为平移和区间投影，对 $d_k$ 一收缩。故实际估计与理想估计之差至多 $|d_k-\widehat d_k|$，已在 (S4) 里。大质量带只用 $\widehat W_k$，不需 $d_k$。

归一尺度 $\tau_k=\sqrt{q_k/N_k}\le\tau=\sqrt{\kappa/2^n}$。设 $e_k$ 为理想估计减去真实值后除以 $\tau_k$。大质量带的 $e_k$ 中心化，次高斯尺度 $C\sqrt{q_k}$，且 $\sum_{\rm large}q_k\le 2\sum_k\epsilon_k$。小质量带需第 6 节的精确界。


## 6　小质量带的两种均值估计

本节先固定完整叶，在联合截断之前计算。省略 $k$ 下标，$q=1/k^2,\ N=N_k\ge k$。令
\[
 d=d_k,\quad \mu_*=\mu_k,\quad c_*=\sqrt{kq}=k^{-1/2},
 \qquad r=q E_\rho R^2,\quad \sigma=\|R\|_w^2 .
\]
由第 4 节的密度上界，
\[
 r\le 2^{C_0 k}\sigma,\qquad
 E\big[\sum_{k\ {\rm small}}r_k\mid\mathcal P_a\big]\le C\sigma .\tag{S9}
\]
第二式因为 $\sum z_k\le p'$，$E[p'|\mathcal P_a]=p$，以及 $\sum_{k\ {\rm small}}q_k\le\sum_k k^{-2}\le2$，这里最后的和只在二进制带上。$R$ 在 $\mathcal P_a$ 上已知。设
\[
 b_k^2=\min(r_k,c_*^2)+2^{-k}\sigma .
\]
要构造误差满足
\[
 E\!\left[\exp\!\left(\frac{e_k^2}{C c_*^2}\right)-1\ \middle|\ F\right]\lesssim b_k^2/c_*^2,
 \qquad |E[e_k|F]|\lesssim b_k^2/c_* .\tag{S10}
\]
$r_k$ 无须发送。两种估计的选择只看公共已知的 $\sigma$。

### 6.1　较大 $\sigma$

若 $\sigma\ge 2^{-C_1 k}$，$C_1>C_0+3$ 为大常数。将 $\widehat R+d$ 投影到以 $\widehat W$ 为中心、半径 $D c_*\tau_k$ 的区间，$D$ 是充分大的绝对常数。写 $X=(\widehat R+d-\mu_*)/\tau_k$、$Y=(\widehat W-\mu_*)/\tau_k$。则
\[
 EX=0,\quad E X^2\le r,\qquad
 \Pr(|Y|>t)\le2 e^{-t^2/(Cq)} .
\]
在 $|Y|\le D c_*/2$ 上，所得 $|e|\le \min(|X|,2D c_*)$。且若与 $X$ 不同，必有 $|X|>D c_*/2$。故在此事件上，指数矩减一的期望至多 $C\min(1,r/c_*^2)$，而 $E[|e-X|1_{\rm good}]\le C r/c_*$。在坏事件上有 $|e|\le|Y|+D c_*$。由 $c_*^2/q=k$ 积分次高斯尾，取 $D$ 足够大，坏事件对指数矩减一及 $E|e|/c_*$ 的贡献均 $\lesssim2^{-k}\sigma$。另外
\[
 E[|X|1_{\rm bad}]\le \sqrt{r\Pr({\rm bad})}
 \le C r/c_*+C c_*\Pr({\rm bad}) .
\]
当 $r\le c_*^2$ 时与 $EX=0$ 合用得到偏差界。当 $r>c_*^2$ 时由 $|e|\le|Y|+D c_*$ 直接得偏差 $O(c_*)$。得到 (S10)。

### 6.2　很小的 $\sigma$

若 $\sigma<2^{-C_1 k}$，(S9) 保证 $r\le c_*^2$。这时需要在 $r$ 趋零时连误差的指数矩减一也成比例趋零。以不同分块数的中位均值同时给出置信区间。

令 $X=(\widehat R-R\delta_k)/\tau_k$ 是普通样本均值的归一误差。$E X=0,\ E X^2\le r$。对 $j=1,\ldots,N$，把前 $j\lfloor N/j\rfloor$ 个样本等分成 $j$ 组，各组计算 $q(\overline R-E_\mu R)$，取中位数 $M_j$。由单组方差和二项并合，取足够大常数 $D$，
\[
 \Pr\big\{|M_j-R\delta_k|>D c_*\tau_k\sqrt j\big\}
 \le C(r/c_*^2)e^{-c j}. \tag{S11}
\]
确实，单组坏概率至多 $2r/(D^2 c_*^2)$，至少 $\lceil j/2\rceil$ 组坏的概率至多 $2^j(2r/(D^2 c_*^2))^{\lceil j/2\rceil}$。偶数时取任一中位数即可。

令 $I_j$ 以 $M_j$ 为中心、半径 $2D c_*\tau_k\sqrt j$。找最小 $j_0$ 使 $\bigcap_{j\ge j_0}I_j$ 非空，把原始均值 $\widehat R$ 投影到这一交集。加 $d$ 后再投影到 $[-4q,4q]$。真实值 $|\mu_*|\le 2q$。若 (S11) 的坏事件全部不出现，交集包含目标 $R\delta_k$ 周围半径 $D c_*\tau_k$ 的整段。末次投影的安全边至少 $2q\ge2c_*\tau_k$，因 $N\ge k$。故在此事件上
\[
 |e|\le |X|,\quad |e|\lesssim c_*,\qquad
 e\ne X\ \Rightarrow\ |X|\gtrsim c_* .
\]
若最大的坏指标为 $j<N$，则 $j_0\le j+1$，投影点属于 $I_{j+1}$，从而 $|e|\lesssim c_*\sqrt{j+1}$。若 $j=N$，末次投影给 $|e|\le 6q/\tau_k=6\sqrt{Nq}\le6 c_*\sqrt N$。由 (S11) 在这些事件上求和，坏事件对指数矩减一及 $E|e|/c_*$ 的贡献至多 $C r/c_*^2$。坏事件上 $E|X|$ 的贡献至多 $\sqrt{r\cdot C r/c_*^2}$。配合好事件上的界与 $E X=0$ 即得 (S10)。

## 7　合并各带不另付带数

以下仍给定 $F$，先在截断前计算。设小质量带的 $c_k=k^{-1/2}$，大质量带 $c_k=\sqrt{q_k}$、$b_k^2=q_k$。令 $\alpha_k=\tau_k/\tau\le1$，$B_*=\sum b_k^2$。有 $\sum c_k^2\lesssim1$，$B_*\lesssim1$。由 (S10) 的偏差界与大质量带无偏，
\[
 \left|\sum\alpha_k E e_k\right|\lesssim\sqrt{B_*}.
\]
事实上，在 $c_k^2\ge B_*$ 的小质量带，$\sum b_k^2/c_k\le\sqrt{B_*}$。其余小质量带 $b_k^2\lesssim c_k^2$，而 $c_k$ 依次按几何次序下降，故 $\sum c_k\lesssim\sqrt{B_*}$。$B_*=0$ 单独直接成立。

写 $Y_k=\alpha_k(e_k-E e_k)$。由 (S10) 可放宽常数使
\[
 E e^{Y_k^2/(C c_k^2)}-1\lesssim b_k^2/c_k^2,
 \quad E e^{tY_k}\le e^{C t^2 c_k^2},
 \quad E e^{tY_k}-1\le C t^2 b_k^2 e^{C t^2 c_k^2}.
\]
第一步也可与独立副本对称化后用 Jensen。第二步为中心化次高斯矩界。第三步由 $e^x-1-x\le C x^2e^{|x|}$、$|tY_k|\le C t^2 c_k^2+Y_k^2/(C' c_k^2)$ 与第一步使 $E[Y_k^2e^{Y_k^2/(C'c_k^2)}]\lesssim b_k^2$，取 $C'$ 足够大。各带独立，乘积望远镜得
\[
 E e^{t\sum Y_k}-1\le C t^2 B_* e^{C' t^2}.
\]
把 $t$ 换成方差足够小的独立中心高斯再积分，连同偏差平方界，得到
\[
 E\big[\exp(c|\sum_k\alpha_k e_k|^2)-1\mid F\big]\lesssim B_* . \tag{S12}
\]
这一步防止拆带产生 $\sqrt{\log L}$。联合似然截断后，(S12) 仍成立，至多把右端乘二。

将行、候选和尺度指标放回。置 $X_{iu,n}=\sum_k\alpha_k e_{iu,k}$，$B_{iu,n}^*=\sum_k b_{iu,k}^2$。由 (S9)，小质量带部分 $B^{\rm sm}$ 有绝对界，且 $E[B^{\rm sm}_{iu,n}|\mathcal P_a]\lesssim\sigma_{iu,n}$。它是 $\mathcal P_b$ 可测的，故 (S5) 给出
\[
 E\sum_n B^{\rm sm}_{i,U_i(F),n}\lesssim\ell\log(2m).
\]
大质量带部分与 $u$ 无关，至多 $2\sum_k\epsilon_k\lesssim K_n$，跨层期望总和由 (S2) 控制。用 (S12) 的二次项得到本叶误差平方和。对交叉误差，先把 (S12) 条件在 $\mathcal P_a$ 上，再用 (S3)。其中 $\sum_{n,u} E[\lambda_{iu,n}\sigma_{iu,n}]=E\sum_n\sigma_{i,U_i(F),n}$，仍用 (S5)。于是
\[
 \sum_n \frac1s\sum_i E\!\left(
     X_{i,U_i(F),n}^2+X_{i,U_i(F'),n}^2\right)
 \lesssim \ell\log(2mB). \tag{S13}
\]
中间的 $\lambda_{iu,n}$ 表示第 $n$ 层相应的粗码条件概率，$(F,F')$ 每层按本层累积码重新条件独立耦合。

## 8　小变化与闭合

对 $\delta_0$ 的中带，令 $x=(\Pi_b^w-\Pi_a^w)(\delta_0/w)$。$\|x\|_w\le T$。发 $x+T 2^{-n/2}G$，其中 $G$ 为该 Hilbert 中带的标准高斯。以 $T2^{-n/2}G$ 为参考，按 R4 截掉对数似然超过 $4\cdot 2^n$ 的事件，保留概率至少一半。$R_{iu}\delta_0$ 的归一坐标误差除以 $T2^{-n/2}$ 后记为 $X_{iu,n}^0$。固定叶的指数矩减一至多 $C\sigma_{iu,n}$，因为未截断时是方差 $\sigma_{iu,n}$ 的高斯，$\sigma\le1$。由 (S3)、(S5) 得与 (S13) 相同的估计。

每层全部代码以已知粗编号和半径编号确定解码器。各组估计同码相同，$A p$ 同码相同。逐行极大值差的上、下界只用两叶各自的真实胜者。对选中坐标分别用理想误差、头尾估计误差和 $A(F-p')$，再用行 $\ell_2$ 三角不等式。理想误差在 (S1) 的总贡献由 Cauchy、(S7)、(S13) 及小变化同式界住，至多
\[
 C(1+\ell\log B)^{1/2}(\ell\log(2mB))^{1/2}\lesssim L^2 .
\]
头尾由 (S4) 界住。联合码的各个随机步骤都以给定 $F$ 后独立辅助随机数产生，第 $n$ 层原始信息最多只读 $\mathcal P_b$。加上省略的低层即得 (S1) 与 (S0)。

在 [APPLICATIONS.md](../X73/APPLICATIONS.md) 的 A1 位置替换上界后，令 $L_*=\lceil\log_2(2m(1+2dm^{k-1}))\rceil$，共同非凸值域的期望 Hausdorff 距离上界改为 $C k^{3/2}L_*^2/\sqrt q$。标量 CSP 的常概率加性估值因而只需 $O(k^7\log^4(2m)/\epsilon^2)$ 个变量。平方对数变量下界仍与此有差距。
