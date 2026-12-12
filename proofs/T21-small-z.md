草稿，待独立审稿

# T21 · 引理 B 的两个可证范围

以下本工程推论均为 [猜想]（按章程待审，证明在本页）。写
$L=\log N,\ H=\log L,\ X=\pi(N-2)$，只考虑充分大偶数 $N$。
$Q=\{q\le z:q\text{ 素},\ q\nmid N\}$，$P=\prod_{q\in Q}q$，
$$
 M(y)=\prod_{q\in Q}(1+(y-1)/(q-1)),\quad V=M(0).
$$
本文的“配对”按重数，并给出定位误差。仅含空根集的区域另行说明。

* **B1，固定圆盘。** 任取 $R>1,\ R\notin\{q-1:q\text{ 为奇素数}\}$ 与
  $\epsilon>0$。存在 $\sigma>0,N_0(R,\epsilon)$，对所有偶数 $N\ge N_0$ 和
  $2\le z\le N$，若 $u\ge(4R+\epsilon)H/\log H$，则在 $|y-1|\le R$ 内，
  每个 $q\in Q,\ q-1<R$ 在 $2-q$ 的 $L^{-\sigma/2}$ 圆内恰对应一个根，
  没有其余根。$R=3/2$ 给固定无根圆盘；$R=5/2$ 还能跟踪 $3\nmid N,\ z\ge3$ 时的根 $-1+o(1)$。
* **B2，固定幂。** 任取 $0<\eta<1/4$，存在 $c_\eta>0,N_\eta$，对所有偶数
  $N\ge N_\eta,\ 2\le z\le N^\eta$，$F_{N,z}$ 在
  $\operatorname{dist}(y,[0,1])\le c_\eta/H$ 无根。还有以每个 $0<t\le1$
  为中心、半径 $c_\eta t/\sqrt{1+tH}$ 的无根圆。适当缩小 $c_\eta$，这些区域内模型也无根。
  这是空集配对，没有把固定幂处的负根定位。显式指数例如 $1/5$，本证明对这类邻域给出的指数上确界是 $1/4$，不取端点。
  对题设**固定**圆盘，本证明没有正的常数指数 $\eta$。

## 共同的算术输入

[已知定理+出处] Dirichlet GRH 的显式公式给 $(d,N)=1,\ d\le N$ 时
$$
 A_d:=\#\{p\le N-2:p\equiv N\bmod d\}=X/\varphi(d)+O(\sqrt N L^2).
 \tag{1}
$$
从 $\psi(x,\chi)$ 的 $O(\sqrt x\log^2(dx))$ 界经特征正交、去素幂、分部求和即得此宽松形式；
$d=1$ 误差为零。以下还用 Mertens 的素数倒数、对数加权倒数估计与乘积定理。
[Ernvall-Hytönen–Palojärvi，Math. Comp. 91 (2022)](https://arxiv.org/abs/2003.01925) · [Tenenbaum，I.1、I.4](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf)

先只数 $Q$ 中的因子，所得多项式记 $\widetilde F$。若 $q\mid N,\ q\mid N-p$，必有 $p=q$。
故两个多项式仅在至多 $\omega(N)$ 个样本上改了指数。在任一固定 $|y|\le B$ 上差为 $N^{o(1)}$：
有 $k$ 个不同素因子的整数至少为 $k!$，所以 $k=O(L/\log L)$。在 $[0,1]$ 上差至多 $\omega(N)$。
有限展开逐项给出
$$
 \widetilde F(1+w)=\sum_{d\mid P}w^{\omega(d)}A_d,\qquad
 XM(1+w)=X\sum_{d\mid P}w^{\omega(d)}/\varphi(d).
 \tag{2}
$$
这里 $A_d=0$ 对 $d>N-2$ 也适用，模型仍有这些项。

## B1 的证明

**短模数。** 取 $k=\lceil R\rceil,\ D=\sqrt N/L^{20+4k}$。对平方自由 $d$，
$R^{\omega(d)}\le\tau_k(d)$。枚举有序 $k$ 元乘积分解，最后一个变量至多
$D/(d_1\cdots d_{k-1})$，故 $\sum_{d\le D}\tau_k(d)\le D(1+\log D)^{k-1}$。
对于每个 $|w|\le R$，(1) 给
$$
 X^{-1}\sum_{d\mid P,d\le D}|w|^{\omega(d)}|A_d-X/\varphi(d)|
 \ll L^3D(1+\log D)^{k-1}/\sqrt N\ll L^{-R-2}.
 \tag{3}
$$

**长模数。** 记 $S(T)=\sum_{d\mid P,\ d>T} R^{\omega(d)}/\varphi(d)$。
在 $D<d\le N^{3/4}$ 上，Brun–Titchmarsh 给 $A_d\le 2N/(\varphi(d)\log(N/d))\ll X/\varphi(d)$。
在 $d>N^{3/4}$ 上，每个样本是正倍数 $N-p$，故 $A_d\le N/d\ll LX/\varphi(d)$，
对 $d>N$ 仍然成立。于是 (3) 以外的同一绝对值和除以 $X$ 至多
$C S(D)+C L S(N^{3/4})$。[Montgomery–Vaughan，The large sieve](https://doi.org/10.1112/S0025579300004708)

具体估计尾和。置 $v=\log T/\log z\ge2,\ \kappa=\log v$。乘上大于 1 的
$(d/T)^{\kappa/\log z}$，把和扩成乘积，用 $\log(1+b)\le b$，得
$$
 S(T)\le e^{-v\log v}
 \exp\left(R\sum_{q\le z,\,q>2}\frac1{q-1}
       +R\sum_{q\le z,\,q>2}\frac{q^{\kappa/\log z}-1}{q-1}\right).
$$
凸性给 $q^{\kappa/\log z}-1\le(v-1)\log q/\log z$。Mertens 给第一和（不含系数 $R$）
$\le\log\log(3z)+O(1)$，第二和 $\ll v$，故
$$
 S(T)\ll_R(\log(3z))^R\,\exp\{-v\log v+O_R(v)\}. \tag{4}
$$
对 $T=D,N^{3/4}$，分别有 $v=(1/2-O_R(H/L))u,\,3u/4$。
函数 $v\log v-C_Rv$ 最终递增。在所许最小 $u$ 处，这两个指数的下界分别为
$(2R+\epsilon/2-o(1))H,\ (3R+3\epsilon/4-o(1))H$。
第二项前损失了一个 $L$，而 $3R>1+2R$。结合 (2)–(4) 和例外样本可取
$\sigma=\min(1/4,\epsilon/8,(R-1)/4)$，得到
$$
 \sup_{|w|\le R}|F(1+w)/X-M(1+w)|\ll_{R,\epsilon} L^{-R-\sigma}. \tag{5}
$$
这里没有对复权使用 Bonferroni 不等式。

**数根。** 在 $q-1>2R$ 部分，$\log|1+w/(q-1)|\ge-R/(q-1)-O_R(q^{-2})$，
故这部分模至少 $c_R(\log(3z))^{-R}$。其余只有有限个一次因子。
外圆上距其可能零点有正的 $R$-相关下界。因此 (5) 允许用 Rouché 在外圆计出与
$M$ 相同的根数。各模型根相隔至少 1，每个以模型根为心、半径 $L^{-\sigma/2}$
的圆周上，至多一个因子损失常数倍的 $L^{-\sigma/2}$，仍压过 (5)。
各小圆内恰有一根，按重数为一。由于小圆圆心实且系数实，其共轭仍在同一圆内，故该配对根为实。用外圆的总数排除其内剩余根及边界根。证毕。

## B2 的证明

**实轴输入。** 固定 $0<\eta<1/4$，取 $2\eta<\theta<1/2,\ D_0=N^\theta,\ Z=N^\eta$，
$s=\theta/\eta>2$。对 $Q$ 的任一子集 $B$，记 $V_B=\prod_{q\in B}(1-1/(q-1))$。
对 $2\le v_1\le v_2$，区段内的逆乘积至多
$(\log v_2/\log v_1)(1+C/\log v_1)$：补全到全部奇素数后，将
$(1-1/(q-1))^{-1}$ 与 $(1-1/q)^{-1}$ 比，单因子比为 $1+O(q^{-2})$，再用 Mertens
乘积的 $1+O(1/\log v_1)$ 余项。尤其 $V_B\gg1/L$，常数对 $B,N$ 一致。

[已知定理+出处] 用一维 Rosser–Iwaniec 上下筛权，支撑 $d\le D_0$，绝对值
$\le1$。对 $B$ 取上端 $Z$（即使 $z<Z$，空白区段也符合上式），下、上主项各为
$XV_B$ 乘以下界 $f(s)-o(1)$、上界 $F_{\rm lin}(s)+o(1)$。
误差对所有子集一致，$f(s)>0$ 恰在 $s>2$。置入 (1) 的总误差
$\ll D_0\sqrt N L^2=o(X/L)$。从而对所有 $B$，避开其素数的样本数在
$[a_\eta X V_B,b_\eta X V_B]$ 内，$0<a_\eta<b_\eta<\infty$。
这是使用完整线性筛的地方。[Iwaniec，Rosser’s sieve](https://doi.org/10.4064/aa-36-2-171-202) · [Tenenbaum，I.4 定理 4.32 及其前的 $f$](https://www.ams.org/bookstore/pspdf/gsm-163-prev.pdf)

现取 $0\le t\le1$，每个 $q\in Q$ 以概率 $1-t$ 独立放入 $B$。任一 $m$
避开 $B$ 的概率为 $t^{\omega_Q(m)}$，包括 $t=0,\ 0^0=1$；
$\mathbb E V_B=M(t)$。取期望、加回前述 $O(\omega(N))$ 差，得到
$$
 a_* X M(t)\le F(t)\le b X M(t)\quad(0\le t\le1), \tag{6}
$$
其中重新选取正的 $a_*,b$，只依赖 $\eta$。期望全用非负实概率。

还需 (6) 的**上界**到 $1\le t\le9/8$。对 $t=1+h$，从某个 $m$ 的不同
$Q$-素因子中，以 $h/(1+h)$ 的概率独立选取，各因子相乘成 $d$。
$\mathbb E\log d\le L/9$。Markov 推出 $\Pr(d>N^{1/3})\le1/3$。
于是 $\sum_{d\mid(m,P),d\le N^{1/3}}h^{\omega(d)}\ge(2/3)(1+h)^{\omega_Q(m)}$。
对样本求和，用 (1)、$h^{\omega(d)}\le1$ 以及模型完整的非负乘积，
$\widetilde F(t)\le(3/2)(XM(t)+O(N^{5/6}L^2))$。加回 $N^{o(1)}$ 即可扩大 $b$。

**零点到实轴的距离。** 写 $b_0=1/H$。对 $0\le t\le1,\ 0\le v\le b_0$，
$$
 \log\{M(t+v)/M(t)\}\le v\sum_{q\in Q}1/(q-2+t)\ll vH.
$$
故有仅依赖 $\eta$ 的 $K\ge1$ 使 $F(t+b_0)\le K F(t)$。因 $F$ 在非负实中心 $t$
的 Taylor 系数均非负，对 $|h|\le b_0/(2K)$ 有
$$
 |F(t+h)-F(t)|\le (|h|/b_0)\{F(t+b_0)-F(t)\}\le F(t)/2.
$$
这已证明整条线段的邻域结论。

对较大的 $t$ 还可以扩大圆。按 $c_k t^k/F(t)$ 给整数随机变量 $J=k$ 赋概率，置
$b_q=t/(q-2+t)$，$\mu=\sum b_q\ll tH$，$v=1/(10\sqrt{1+tH})$。
模型的相应变换为
$M(te^a)/M(t)=\prod_q(1+b_q(e^a-1))$。对 $a=\pm v$，用
$\log(1+x)\le x,\ e^a-1-a\ll a^2$，且 $te^v\le9/8$，由 (6) 及其上界延拓得到
$$
 \mathbb E e^{a(J-\mu)}
 =e^{-a\mu}F(te^a)/F(t)\le(b/a_*)\exp(O(v^2\mu))\le C_\eta ,
$$
其中 $a_*$ 是 (6) 的下界常数。因此 $\mathbb E e^{v|J-\mu|}\le2C_\eta$。
对复数 $|h|\le v/2$，由 $|e^w-1|\le |w|e^{|w|}$ 和
$x e^{x/2}\le 2 e^x\ (x\ge0)$，
$|\mathbb E e^{h(J-\mu)}-1|\le4C_\eta |h|/v$。在 $|h|\le v/(8C_\eta)$
内 $F(te^h)\ne0$。取 $h=\log(y/t)$，在 $|y/t-1|\le1/2$ 有
$|h|\le2|y/t-1|$，便得所述较大圆。所有模型根 $\le-1$。证毕。

## 断在哪里：证书的不等式与根的命题

**单阶数据的模数预算。** 固定 $1\le u<\infty,\ z=N^{1/u}$。对每个整数 $0\le j<u/2$，
所有 $j$ 个小素数之积都 $\le N^{j/u}$。对互素模用 (1) 求和；若 $(d,N)>1$，则
$A_d\le1$ 而模型系数为零。故
$$
 \left|[w^j]\{F(1+w)/X-M(1+w)\}\right|
 \ll N^{j/u-1/2}L^3 .
$$
反过来，对每个整数 $j>u/2$，取 $u/(2j)<a<b<\min(1,u/j)$；
沿 $N=2^m$ 从 $(z^a,z^b]$ 选 $j$ 个不同奇素数，充分大的每个 $m$ 都有这样的选择，
其积落在 $(\sqrt N,N)$。这个阶的完整矩已包含超水平项；(1) 对单个模数仍成立，
缺的是总误差。严格不等式说明预算，未把 $j=u/2$ 处的对数因子视作幂次节省。
对照整数族的首个精确模型缺损发生在更高的 $\lfloor u\rfloor+1$ 阶，
[由全模数的取整公式直接计算](T21-integer-control.md)。

**固定圆盘的绝对值估计。** B1 的显式尺度甚至可核对主系数。固定如 B1 的 $R$，
$\forall\,0<e<4R,\ N=2^m,\ m\to\infty,\ u=(4R-e)H/\log H,\ z=N^{1/u}$，都有
$$
 \frac{S(D)}{|M(1-R)|}\longrightarrow\infty. \tag{7}
$$
故 B1 的正项尾界在这一侧已不能给 Rouché。证明如下。固定充分小的 $0<\lambda<1$。
从 $I=(z^{1-\lambda},z]$ 选 $j=\lfloor\log D/((1-\lambda)\log z)\rfloor+1$
个不同素数，则积 $>D$。$b_I=\sum_{q\in I}R/(q-1)\to R\log(1/(1-\lambda))>0$。
有序抽取时每步因不能重复而损失的质量至多 $jR/(z^{1-\lambda}-1)=o(1)$，
所以这层权至少 $(b_I/2)^j/j!$。还可独立附加所有由 $q\le z^{1-\lambda}$ 的奇素数组成的
平方自由积，其总权 $\asymp_R(\log z)^R$（常数可依赖 $\lambda$）。
同时 $|M(1-R)|\asymp_R(\log z)^{-R}$，有限小因子非零。取对数后比值至少
$$
 \left(2R-\frac{4R-e}{2(1-\lambda)}+o(1)\right)H,
$$
因为 $\log\log z=H-o(H)$，$\log(j!)\le j\log j$。取 $\lambda<e/(4R)$ 即证。
(7) 是**所用上界**太大，没有从上界推出实际误差大。等号尺度的次主项未定。

对固定 $u$ 还有更强的、关于**实际绝对误差和**的反例。对每一固定 $1\le u<\infty$，
每一固定 $R>1$ 如上，存在 $c(u,R)>0$ 和 $m_0$，对所有 $m\ge m_0,\ N=2^m,\ z=N^{1/u}$，
对任意支撑于整数 $[2,N-2]$ 的非负权、任意归一化 $X'>0$，写 $A'_d$ 为其倍数质量，则
$$
 \frac{\sum_{d\mid P}R^{\omega(d)}|A'_d-X'/\varphi(d)|}{X'|M(1-R)|}
 \ \ge\ c(u,R)(\log z)^{2R}. \tag{8}
$$
证明只保留 $d>N$，此时 $A'_d=0$。在上一段把 $D$ 换成 $N,\ \lambda=1/2$，
$j=\lfloor2u\rfloor+1$ 固定，其余估计原样成立。(8) 也适用于 $R=1$，即目标点 $y=0$，
证明中没有有限零因子。这说明即便把每个模数**精确给出**，取绝对值后照样失败。
(7) 的门槛来自 (a) 总误差的平方根水平加 (c) 舍弃尾项符号；(8) 的障碍单独是 (c)。
二者均没有推出 (b)。真样本及题定的偶 $\Omega$ 子样本都满足 (8) 的支撑条件，(7) 的模型尾也完全相同。

**固定幂收缩邻域的实筛。** 对每个固定 $u>4$ 存在 $2/u<\theta<1/2$，对所有充分大的
偶 $N$，用 $z=N^{1/u},D_0=N^\theta$ 得 (6) 与 B2。对每个 $1\le u\le4$ 及每个
$0<\theta<1/2$，都有 $s=\theta u<2$，故线性筛的下函数 $f(s)=0$（在
$s<1$ 超出上述定理的 $z\le D_0$ 范围，下界同样取平凡值 0）。若改取
$D=\sqrt N/L^B,\ B>0$，在 $u=4$ 仍有 $s<2$。这是这一实筛输入的首个固定 $u$ 断点。
对任意满足同一 I 型余项假设的非负权，证明在同一 $u$ 处失效。对实际按 $\Omega$ 选出的
子样本，(1) 本身含额外的符号相关，GRH 没有给出它；不能宣称已经对它证明了 (6)。
