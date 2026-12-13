# 从周期单值群到固定和上的进位

[回到灵感树](../README.md) · [把进位写成整数矩阵](farey.md) · [异侧检验](lines.md)

**借鉴的动作。** OpenAI 在[周期手稿的轨道界](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L188-L207)中把适用系统内的代数关系从一个比较矩阵推到整个群轨道。[共同嵌入](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L233-L256)让一批行在同一子群上测量，[取公共核、向商空间推进过滤、同步作用于张量幂](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Monodromy-and-algebraic-relations-among-periods-December-11-2026/build/main.tex#L273-L300)才保住联合信息。本项目可借此要求，所有标记都在同一个初态上核算。下述有限算术构造独立于周期定理。

## 同一初态上的换序

 固定偶数 $N$，以 $X=(\mathbb Z/N)^\times$ 的 $1,\ldots,N-1$ 代表为底空间，记 $b=N-a$。仅给 $a,b\ge2$ 的点非零权重。这样留下的是互素分拆，取到素数对就够了。若 $N=2p$ 为素数的两倍，可直接取对角。对 $P>1$ 且 $(P,N)=1$ 定义 $\sigma_P a=P^{-1}a\bmod N$，与[分圆域的伽罗瓦作用](https://math.stanford.edu/~conrad/121Page/handouts/cyclotomic.pdf#page=1)相同。轨道本身不会传递素性，$20=3+17$ 和 $20=9+11$ 就在同一轨道。

令 $d_P(a)=(P\sigma_P a-a)/N\in\{0,\dots,P-1\}$。数字 $0,P-1$ 分别表示 $P\mid a,P\mid b$。其他数字保留删因子失败时的位置。设 $B_{P,i}e_a={\bf1}_{d_P(a)=i}e_{\sigma_P a}$。对于同样与 $N$ 互素的 $Q>1$，只要 $i+Pj=j'+Qi'$ 且各数字在相应范围，就有

$$
 B_{Q,j}B_{P,i}=B_{P,i'}B_{Q,j'} .
$$

这从两次展开同一个终点得到。只删真正的左右因子时，先左 $P$ 后右 $Q$ 与反序的终点相差 $(P-1)(Q-1)N/(PQ)$，不可能同时合法。增加同乘积的顺序也不会分散负载，因为合法终点都等于 $\sigma_{PQ}a$。然而若初始 $P\mid a,Q\mid b$，两者互素，则 $i=0,j'=Q-1$，被迫取 $j_*= -P^{-1}\bmod Q$。加回这个数字，两个次序便在同一终点相遇。固定和上原本互斥的异侧双标记由此能被运输。这里是混合基进位，和 F05 的 Witt 加法缺陷仅有结构类比。

## 把异侧标记搬到进位数字

 本页 $x$ 表示权重参数，与 Farey 笔记中的整数坐标分开。令 $x=ht>0$，$w_a=x^{U+V}$，$U=\Omega(a)-1,V=\Omega(b)-1$。取异素幂 $P=p^r,Q=q^s<N$，均与 $N$ 互素，令 $\ell_p(a)=(1-\log p/\log a)_+$。按重数求和有 $\sum_{p^r\mid a}\ell_p(a)=U$。在上述单位分拆上定义

$$
 M_{P,Q}(j)=\sum_{a=Py,\ d_Q(y)=j} w_a\,\ell_p(a)\ell_q(b).
$$

因为 $y+jN=Qz$ 给出 $b=(1+Pj)N-PQz$，$Q\mid b$ 恰对应 $j=j_*$，而 $\min(v_q(b),s)=\min(v_q(1+Pj),s)=\nu_j$。令 $\widetilde M(j)=x^{-r-\nu_j}M(j)$，去掉数字已经强制的素幂成本。得到

$$
 \sum_a w_a UV=\sum_{P,Q}x^{r+s}\widetilde M_{P,Q}(j_*).
$$

两边乘 $2/t^2$ 就是单位样本 $F''(t)$ 的异侧贡献。只留选定的素幂块仍给下界。估计这一项之外，G05 仍需同侧贡献，G03 仍需第一关。

**待试。** 在小素幂块逐行取 $\mu_i$ 为 $\widetilde M_i$ 的数字均值，$i=(P,Q)$，$c_i=x^{r+s}$，略去零均值行。令 $B=\sum c_i\mu_i$，$V_0=\sum c_i\sum_j|\widetilde M_i(j)-\mu_i|^2/\mu_i$。块贡献至少 $B-\sqrt{BV_0}$，先找能给 $V_0<B$ 的范围。另一种尝试是对数字作 Fourier 展开，选择 $j_*$ 产生 [Bettin–Chandee 的 Kloosterman 分数](https://arxiv.org/abs/1502.00769)相位 $e(k\overline P/Q)$。原权重耦合 $P,Q,y$，尚不能套用其分离系数估计。若换回 $a=Py$ 并把频率改为 $Pk$，相位会退回普通整除筛。因此真正空缺是保留 $y$ 坐标时获得独立的分离误差界。

## 交换两条标记腿

 真删用标签 $\alpha=(L,p),(R,p)$，算子 $C_\alpha$ 分别把 $e_a$ 送到 $\sqrt{\kappa_p(a)}e_{a/p}$、$\sqrt{\kappa_p(b)}e_{N-b/p}$，系数零就送到零，$\kappa$ 每侧保留一个最大素因子位置。则 $\sum C_\alpha^*C_\alpha=\operatorname{diag} K$，联合核正是双素数层。令 $V_2e_a=\sum_{\alpha,\beta} C_\beta C_\alpha e_a\otimes e_\alpha\otimes e_\beta$，$S$ 交换最后两腿，则

$$
V_2^* S V_2=\operatorname{diag}((U)_2+(V)_2).
$$

同侧删除可交换并保留最大位置，重复标签给下降阶乘，异侧两个次序不可能同时合法。各乘积在定义域上单射，故非对角项也为零。与 $(K)_2$ 之差恰为 $2UV$。这里的联合核在两端均至少为 2 的子空间上计算。侧标签不能省，$40=21+19\to7+33$ 左边删掉的 3 在右边重新出现。
