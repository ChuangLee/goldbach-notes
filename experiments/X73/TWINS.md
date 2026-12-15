# 两次独立观察，所有尺度共用一个信息预算

2026-12-16 [B] X73，推过。全篇在有限概率空间上，取自然对数。直接替代 [APPLICATIONS.md](APPLICATIONS.md) A2，不需要 C0 或谱分解。相对误差和近可满足性由本页独立给出。抽样可自同一有限总体无放回进行。

## 1　同一隐藏状态的两个副本

设 $s$ 个独立公平符号 $\xi_i$。状态由整个 $\xi$ 任意决定。观察是先按已知律 $\nu$ 选列 $y$，再按状态所选的概率向量 $f_y(\xi)$ 取 $b\in[B]$。记 $D_h$ 为条件于 $\xi$ 独立重复 $h$ 次的整份观察，$D'_h$ 为另一次条件独立的副本。下面 $h$ 遍历 $1,2,4,\ldots$。对任意按长度给出的函数 $R_{ih}$，有
\[
\left|\sum_h h^{-1}\sum_i
 \mathbb E[U_{ih}(D_h)R_{ih}(D'_h)]\right|
 \le 2\sqrt{\log B}\left(\sum_h h^{-1}\sum_i \mathbb E R_{ih}(D'_h)^2\right)^{1/2},
\quad U_{ih}(d)=\mathbb E[\xi_i\mid D_h=d].                 \tag{1}
\]
取有限截断后再令截断增加。更一般地，右边可以用 $I(\xi;D_1)$ 代替 $\log B$，只需条件独立同分布。

对任意确定向量 $v$，条件 Jensen 与符号独立给 $\log\mathbb E\exp(v\cdot U_h)\le\|v\|^2/2$。对任意分布 $Q\ll P=\mathcal L(D_h)$，
\[
 D_{\rm KL}(Q\Vert P)\ge v\cdot\mathbb E_Q U_h-\|v\|^2/2 .
\]
取 $v=\mathbb E_Q U_h$，将 $Q$ 取成给定第二次观察的条件分布，得到
$\sum_i\mathbb E(\mathbb E[U_{ih}\mid D'_h])^2\le2I(D_h;D'_h)$。而
\[
 \sum_h \frac{I(D_h;D'_h)}h
 =\sum_h\left(\frac{2I(\xi;D_h)}h-\frac{2I(\xi;D_{2h})}{2h}\right)
 \le2I(\xi;D_1)\le2\log B.                                      \tag{2}
\]
第一等号用的是两个副本条件独立，最后一步用列地址边缘律固定。对 $h,i,D'_h$ 一起用 Cauchy 即得 (1)。这里重复使用同一状态，第二次观察没有重新选择 $f$。

## 2　每个尺度只支付对应的最小损失

给定固定 $0\le W_{ia}(y,b)\le1$，$a\le m$。记
\[
 M_i(\xi)=\min_a\mathbb E[W_{ia}(D_1)\mid\xi],\qquad
 \widehat L_{ih}=\min_a\sum_{\ell\le h}W_{ia}(y_\ell,b_\ell).
\]
取 $\phi(x)=\min(1,(x-1)_+)=2\min(1,x/2)-\min(1,x)$，$\theta\ge C_0\log(2m)$。置
$r_{ih}=\phi(hM_i/\theta)$，$R_{ih}(D_h)=\phi(\widehat L_{ih}/\theta)$。有
\[
 \sum_h r_{ih}/h=M_i/\theta,\qquad
 \sum_h h^{-1}\mathbb E[|R_{ih}-r_{ih}|\mid\xi]
 \le C\sqrt{\log(2m)/\theta}\,M_i/\theta.                        \tag{3}
\]
首式直接望远镜。证次式时固定 $\xi,i$，写 $M=M_i$。$M=0$ 时最优动作几乎处处零。其余记 $x=hM/\theta$。

* $x\le1/2$ 时仅看一个真实最优动作。Chernoff 给 $\Pr(R>0)\le(xe^{1-x})^\theta$。按 $x$ 逐次减半，带 $1/h$ 权重的上界之比至多 $2(e^{1/4}/2)^\theta$，最大一项为 $O(e^{-c\theta}M/\theta)$。
* $1/2<x<4$ 至多三档。向上偏差的期望至多 $\sqrt{hM}$，直接用该动作的方差。向下偏差超过 $u\in[0,hM]$ 的概率至多 $\min(1,m e^{-u^2/(2hM)})$，因为对每个动作的真实总均值 $\mu\ge hM$，$(\mu-hM+u)^2/\mu$ 在此区间单调。积分得 $O(\sqrt{hM\log(2m)})$。$\phi$ 为一收缩。
* $x\ge4$ 时 $r=1$。下尾并合给 $\Pr(R<1)\le m e^{-hM/8}$，带权和同样指数小。

令 $S=\sum_i\mathbb E M_i$。在左边把 $M_i/\theta$ 替换为 $R_{ih}(D_h)$ 的带权和，再把 $\xi_i$ 换为 $U_{ih}(D_h)$，此步期望精确。把 $R$ 换为第二次观察的函数，代价由两次 (3) 控制。因为 $R^2\le R$，(1) 给
\[
 \left|\mathbb E\sum_i\xi_i M_i\right|
 \le C\sqrt{\theta\log B\, S}+C\sqrt{\log(2m)/\theta}\, S .
\]
任取 $0<\alpha\le 1$，令 $\theta=C'\log(2m)/\alpha^2$，取足够大的 $C'$，再用 Young 不等式，得到
\[
 \boxed{\left|\mathbb E\sum_i\xi_i M_i\right|
 \le\alpha S + C\alpha^{-3}\log(2m)\log B.}                       \tag{4}
\]
符号选取的状态可以编码整份最优解。证明只读列样本上的代价，无需知道列的真实答案地址。
## 3　随机方向和同一批变量

每对固定的行 $x_i,x'_i$ 独立随机交换，经验律记为 $P,P'$。对任一列向量族 $f$，$M_f(x)=\min_a\mathbb E_{y,b\sim f_y}W(x,a,y,b)$。给定方向先选使正部最大的状态，若无正部就用新增的一个零列标签。取 $\beta\in(0,1/4]$，将 (4) 分别应用在每对的第一、第二原始行，符号相反。同一状态可同时用于两次应用，因 (4) 允许任何选择。相加并移项，
\[
 \mathbb E\sup_f\big(P'M_f-c_\beta PM_f\big)_+
 \le\frac{C\log(2m)\log(2B)}{s\beta^3},\qquad
 c_\beta=\frac{1+\beta}{1-\beta}.                                 \tag{5}
\]

令 $V=[N]$，$S$ 为均匀的 $q$ 元子集，$N\ge q\ge k\ge2$。每个有序互异 $k$ 元组给一张 $[0,1]$ 损失表，重位补零。$\mathrm{opt}_A$ 是 $A$ 上以 $|A|^k$ 归一的最小损失。对任意 $0<\gamma\le1$，
\[
 \boxed{\mathbb E(\mathrm{opt}_V-(1+\gamma)\mathrm{opt}_S)_+
 \le \frac{C k^5 \log(2m)\log(2+2km^{k-1})}{q\,\gamma^3}.}        \tag{6}
\]

下面给出抽样转换的完整论证。允许分数标签，按各顶点的分布独立取样，因支撑互异，最小值与纯标签相同。第 $\ell$ 槽之外的标签任取非负总质量至多一的向量，各槽可不同。前面的槽从 $S$、后面的槽从 $V$ 均匀独立抽，按标签加权求平均，得到只剩 $(x,a)$ 的表。$\mathcal H$ 取所有槽的这些表的并集再取凸包。对每个样本解 $f$，存在总体分数解 $g$ 同时满足
\[
 P_V\langle g,h\rangle\le c_\beta P_S\langle f,h\rangle+\delta
 \quad(h\in\mathcal H),\qquad
 \delta=\sup_{h\in\mathcal H}
 \big(P_V\min_a h-c_\beta P_S\min_a h\big)_+ .
\]
这是交换 $\inf_g\sup_h$ 的双线性极小极大，交换后右边用 $f$ 的损失下界。由末槽到首槽逐一替换，始终用这同一个 $g$，损失至多 $c_\beta^k \mathrm{opt}_S+\delta\sum_{j<k}c_\beta^j$。

用独立同律的 $S'$ 代替 $P_V$ 的外层平均，Jensen 给期望上界。扔掉交集的非正贡献。将两侧差集均匀配成 $r=|S\setminus S'|$ 对，$r=0$ 时无需处理。随机选 $s=\lceil r/k\rceil$ 对，先对配对平均再移上确界，代价为 $r/q$ 乘选中对经验均值的差。把各内层用到的 $S$ 扩大至 $S$ 并上所选伙伴，分母暂保留 $q$，因为允许零向量，测试族只会扩大。固定未选的有向对、交集和所选的无向对，此时扩大域固定，剩余方向为独立公平符号。扩大域改用概率均值的因子至多 $(1+s/q)^{k-1}\le e^2$。这是 [Bender–Krauthgamer，Lemma 2.7](https://arxiv.org/pdf/2611.03205#page=12) 的交换做法。

把 $h/e^2$ 表示为 (5) 的列观察。公开列先为每个槽各抽一份其余位置元组。列标签选择槽号和该槽对应的其余标签串，或选零，故 $B=1+km^{k-1}$。凸组合系数、归一因子和标签乘积放进列标签的概率，剩余质量给零。这个表示保留所有凸组合，列地址边缘律与方向独立。由 $r/(qs)\le k/q$，(5) 给 $\mathbb E\delta\le Ck\log(2m)\log(2B)/(q\beta^3)$。取 $\beta=\gamma/(6k)$，则 $c_\beta^k\le 1+\gamma$，得到 (6)。

若真实最小违背量至少 $\epsilon$，样本全满足的概率至多 (6) 取 $\gamma=1$ 的上界除以 $\epsilon$。若完整实例满足，每个样本都满足。固定阶只需 $\min(N,\lceil C_k\log^2(2m)/\epsilon\rceil)$ 个变量。[AND.md](AND.md) D5 给出同阶下界，允许自适应选择和两侧错误。按无序对计，图 $m$ 染色中删边至少 $\epsilon N^2$ 对应有序损失至少 $2\epsilon$。因此 $O(\log^2(2m)/\epsilon)$ 个点的均匀诱导图足够，回答 [Gishboliner–Shapira，Problem 2.8](https://arxiv.org/pdf/2508.16878#page=10) 的多对数上界问。通用约束的下界需要可选不同谓词，未在图染色上得到相同的下界。
