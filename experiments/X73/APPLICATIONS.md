# CSP 的无放回样本、共同解和相对误差

> 补记。相对测试已有独立的 [TWINS](TWINS.md)，用两份条件独立的观察同时去掉 A3 的两个样本量对数。[RECTANGULAR](RECTANGULAR.md) 使自由博弈的下界适应任意两端大小。A1 保持原口径。

2026-12-16 [B]。状态为推过。绝对误差调用 [CSP.md](CSP.md) 的 C0，非负损失的相对界独立。以下 $k\ge2$，总体 $V=[N]$，取均匀的 $q$ 元无放回样本 $S$，$N\ge q\ge k$。按每个有序互异 $k$ 元组给出独立报酬表 $w(\mathbf x,\mathbf a)$，标签 $[m]$，有重复顶点时补零。第 $j$ 位置可有自己的顶点顺序，真正赋值始终共用同一份标签。

## A1　多个目标的非凸可达集

报酬取 $d$ 维实向量，各坐标绝对值至多一。令 $P_A$ 为顶点集合 $A$ 上均匀平均，$f(x)\in\Delta_m$，定义
\[
 F_A(f)=\mathbb E_{\mathbf x\sim P_A^k}\sum_{\mathbf a}
        w(\mathbf x,\mathbf a)\prod_{\ell=1}^k f(x_\ell,a_\ell).
\]
写 $K_A$ 为其值域，分别对全部分数标签或全部纯标签使用同一种口径。设 $L=\lceil\log_2(2m(1+2dm^{k-1}))\rceil$。则在 $\ell_\infty^d$ 里
\[
 \mathbb E d_H(K_S,K_V)\lesssim k^{3/2}L^3/\sqrt q. \tag{A1}
\]
分数标签时还可乘上 $\sqrt{1-q/N}$。对一个标量最优值，独立取整保持期望，因为支撑互异，分数和纯标签最优恰相同。若只要以固定常概率估计到 $\epsilon$，样本数 $O(k^3 L^6/\epsilon^2)$ 足够；$d=1$ 时为 $O(k^9\log^6(2m)/\epsilon^2)$。按无序支撑且以 $N^k$ 归一化可对每个排列放原报酬的 $1/k!$。

**证明。** 对 $F_S(f)-F_V(g)$ 的对偶读数逐槽替换。固定 $\lambda\in\mathbb R^d,\|\lambda\|_1\le1$，在第 $\ell$ 槽之外各选分数标签 $u_j$，允许标签质量小于一。置
\[
 h_\ell(x,a)=\mathbb E_{\mathbf y}
       \sum_{\mathbf c}\left\langle\lambda,
       w(\mathrm{ins}_\ell(\mathbf y,x),\mathrm{ins}_\ell(\mathbf c,a))\right\rangle
        \prod_{j\ne\ell}u_j(y_j,c_j).
\]
$j<\ell$ 按 $P_S$，$j>\ell$ 按 $P_V$。$\mathcal H$ 为各槽测试之 Minkowski 和再取凸包，允许各槽独立选参数。于是
\[
 \|F_S(f)-F_V(g)\|_\infty
 \le\sup_{h\in\mathcal H}\left(P_S\langle f,h\rangle-P_V\langle g,h\rangle\right).
\]
右边给定 $f$ 先对 $g$ 取下确界，有限维双线性极小极大允许交换，再对 $f$ 取上确界。反向同样做，因 $\mathcal H$ 关于取负对称，得到分数标签双向距离至多 $\sup_h |(P_S-P_V)\max_a h|$。输出值域没有取凸包。

引入独立同律 $S'$ 用 Jensen 把 $P_V$ 换成 $P_{S'}$。设 $r=|S\setminus S'|$。$r=0$ 时差为零，否则把两侧差集随机配对，取 $s=\lceil r/k\rceil$ 对均匀子样。全部差等于选中差之和的期望乘 $r/(qs)$。上确界移入期望，原来用 $P_S$ 的各槽改在 $S$ 加选中伙伴的集合上求和，分母仍为 $q$。因允许零标签，新域含旧域。给定未定向的选中对、其余已定向对及交集，新域不变，所选各对的方向为独立公平符号。这一步沿用 [Bender–Krauthgamer，Lemma 2.7](https://arxiv.org/pdf/2611.03205#page=12) 的增广思路。

归一化扩大后的各槽平均时，外因子不超过 $((q+s)/q)^{k-1}\le e^2$。因此 $h/(k e^2)$ 属于 (C0) 的类，列变量由均匀的槽编号和其余位的顶点元组组成。列标签取 $(v,\mathbf c,\mathrm{sign})$，$v\in[d]$，再加零项。把 $|\lambda_v|$、颜色乘积、外因子与 $e^2$ 之比用作列标签概率，余量交给零项。取凸包后仍然可如此表示。放宽为任意列标签概率只会增加上界。

定向差的两侧拆开，绝对值拆为正负，(C0) 给条件期望上界 $C r k L^3/(q\sqrt s)$。利用 $r/\sqrt s\le\sqrt{kr}$ 及 $\mathbb E r=q(1-q/N)$，得分数版本。纯标签取整时每个顶点独立抽取。改动一个顶点，任一目标改变至多 $2k/|A|$。均值是原分数值，故有一个纯解与给定分数解的所有目标同时相差 $O(k\sqrt{\log(2d)/|A|})$，由有界差分和并合界即得。两端各取整一次，(A1) 成立。

## A2　非负损失的阈值比较

现在每个位置的损失在 $[0,1]$，把 $\mathrm{opt}_A$ 定为最小归一化损失。先证一条独立估计。给定 $s$ 对固定行 $x_i,x'_i$，各对随机独立交换两端，交换后两侧经验平均记为 $P,P'$。对每行每标签给定
\[
 h_f(x,u)=\mathbb E_y\sum_{v=1}^{B}W(x,u,y,v)f_y(v),
 \quad 0\le W\le1,\qquad M_f(x)=\min_{u\le m}h_f(x,u)
\]
其中 $f_y$ 任意概率向量。则对 $0<\alpha\le1/4$，
\[
 \mathbb E\sup_f\big(P'M_f-c_\alpha PM_f\big)_+
 \lesssim\frac{\log(2sm)\log(2B)\log(es)}{s\alpha^3},
 \qquad c_\alpha=\frac{(1+\alpha)^2}{1-\alpha}\le1+5\alpha. \tag{A2}
\]

固定 $1/s\le t\le1$。从共同列律独立抽
$h=\lceil C\log(2sm)/(t\alpha^2)\rceil$ 个列，在每列中按给定 $f$ 独立抽标签。对任意固定 $f$，逐行逐标签用乘性 Chernoff 界，以至少 $1/2$ 的概率，同时在所有 $2s$ 行上满足
\[
 1_{\{M_f>(1+\alpha)t\}}\le
 1_{\{\widehat M_f>t\}}\le
 1_{\{M_f>(1-\alpha)t\}} .
\]
前一个包含需该行每个标签的样本平均超过阈值，后一个只需有一个低均值标签的样本平均不超过阈值。任意朝向下选最坏 $f$ 再抽列，固定所抽列后对其标签枚举至多 $B^h$ 个代码。此代码表只依赖列样本与未定向行。于是带两种真实阈值的正部上确界之期望，至多两倍把两边都换为同一个代码指示函数的最坏正部期望。这里允许对所有 $B^h$ 个标签串取上确界，所抽列的边缘律和朝向独立。

对固定二元指示 $J$，每个配对在指数矩中至多贡献一，取 $\lambda=\alpha/4$ 有
\[
 \mathbb E_{\rm orient}\exp\{\lambda s(P'J-(1+\alpha)PJ)\}\le1.
\]
确实，只有一端为一的配对贡献
$e^{-\lambda\alpha/2}\cosh(\lambda(1+\alpha/2))\le1$。其余直接成立。对全部代码并合，并加入一个零代码，所以上述正部上确界的期望至多 $2\log(1+B^h)/(s\lambda)$。对 $t$ 积分，下端 $[0,1/s)$ 直接付 $1/s$。左侧正项全积分为 $P'M_f/(1+\alpha)$，右侧被减项的全积分至多 $(1+\alpha)PM_f/(1-\alpha)$，即得 (A2)。

## A3　近可满足情形和单侧测试

对 $B=1+k m^{k-1}$ 有
\[
 \boxed{\mathbb E\big(\mathrm{opt}_V-e\,\mathrm{opt}_S\big)_+
   \lesssim \frac{k^5\log(2qm)\log(2B)\log(eq)}q .} \tag{A3}
\]
反方向同一技术也可用。固定 $k$ 时，测试完全可满足与归一化违背量至少 $\epsilon$ 的区别，只需
\[
 q=\min\big(N,\lceil C T\log(eT)\log(e mT)\rceil\big),
 \qquad T=k^5\log(2B)/\epsilon .
\]
算法在样本可满足时接受。完全可满足时必接受，距离至少 $\epsilon$ 时接受概率由 (A3) 除以 $\epsilon$ 控制，取大常数使之小于 $1/3$。这里得到固定阶下 $\epsilon^{-1}$ 及字母表平方对数，只差关于 $k,\epsilon$ 及 $\log\log m$ 的对数。对 $k$ 的依赖仍是多项式。

**证明。** 取 $\alpha=1/(5k)$。对给定样本标签 $f$，希望找到总体分数标签 $g$，令所有非负的逐槽测试 $h$ 都满足
\[
 P_V\langle g,h\rangle\le c_\alpha P_S\langle f,h\rangle+\delta .
\]
本次将每一槽测试放在并集后取凸包，使用标量非负损失。极小极大给所需最小非负 $\delta$ 的统一上界
$\sup_h(P_V\min_u h-c_\alpha P_S\min_u h)_+$。仍用独立副本 $S'$，交集在带系数的差中只给非正项，扔掉即可。随机取 $s$ 对和扩大域同 A1，确定朝向前的域固定。为表示各槽并集的凸包，只需公共列中为每一槽分别预抽其余坐标元组，再把槽编号、其余标签串及一个零项作为列标签。任意凸组合可当作列标签的概率，故扩大后的 $h/e^2$ 属于 (A2)，列字母数为 $1+km^{k-1}$。此步没有随凸组合改变公共列律。由 $r/(qs)\le k/q$，得到
\[
 \mathbb E\delta\lesssim
     \frac{k\log(2qm)\log(2B)\log(eq)}{q\alpha^3}.
\]

依次把各槽的 $P_S,f$ 换成 $P_V,g$，使用与 A1 一致的中间域（可从最后一槽往前换）。每次其余槽的已换与未换标签均属于测试族，故下一步损失至多 $c_\alpha$ 倍当前损失再加 $\delta$。$c_\alpha^k\le e$，总损失至多 $e\,\mathrm{opt}_S+ek\delta$。用独立取整保持期望，存在纯标签不超过该损失，得 (A3)。若改用 $1+\gamma$ 的总体相对因子，取 $\alpha\asymp\gamma/k$ 会额外支付 $\gamma^{-3}$，$0<\gamma\le1$。
