# 两端公平拆分的差具有可积的频率平方尾

2026-12-16 [B]。状态 [推过]。这份引理处理 [JD (8.15)](https://github.com/openai/math/blob/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf) 后的实核。原稿把核看成两端有界测试的双线性型。这里将有限特征逼近的误差置于两端独立类型的 $L^1$ 中，便于在误差绝对值上另乘预筛。有一处 Dirichlet GRH 的用途是把辅助带直至下端的所有点与连续点同时耦合。来源与范围见 [sources.json](sources.json)。

## 1　引理

取 $L=\log N$，$P_0=L^{83}$，$B=\lfloor L^\alpha\rfloor$，$.004<\alpha<.005$。在 $\mathcal P=(P_0,e^{4B}]\cap\mathbb P$ 上取独立端点 $S_1,S_2$，每个素数均独立以概率 $1/p$ 出现。给定 $S_1,S_2$，各把每个点以概率 $1/2$ 独立选入。分别以 $X,Y$ 表示所选点的 $\sum(\log p)/B$。令 $w\in C_c^\infty((0,\infty))$，$k_\lambda$ 是实线上光滑函数，$\lambda$ 属于一个固定紧集。各 $k_\lambda$ 共用固定紧支撑，在所有固定阶光滑范数下连续依赖 $\lambda$。记
$$
  \mathcal K_B(S_1,S_2;\lambda)
       =\mathbb E_{\rm split}\big[w(Y) B k_\lambda(B(X-Y))\big],
   \qquad G_{B,v}(S)=\prod_{p\in S}\frac{1+p^{-v/B}}2.
$$
对任意固定 $\delta>0$，存在固定有限个非负整数 $v,v'$ 和连续系数 $c_{v,v'}(\lambda)$，使
$$
  \limsup_{N\to\infty}
       \sup_\lambda\mathbb E_{S_1,S_2}
          \left|\mathcal K_B-\sum_{v,v'}c_{v,v'}(\lambda)
                    G_{B,v}(S_1)G_{B,v'}(S_2)\right|<\delta .          \tag{C1}
$$
在 $N$ 变化时只须固定这些整数和系数。$\mathbb E|\mathcal K_B|\ll1$。若 $w$ 中有依赖 $B$ 的连续因子在其支撑上一致收敛，也可先以极限替换。以下证明对有限多个 $\alpha$ 选择同时有效。

## 2　连续模型

设 $a=\log P_0/B$，$u=(\log p)/B$。将两端各自换成 $(a,4]$ 上独立的 Poisson 过程，强度 $du/u$。原子 Bernoulli 换成各均值 $1/p$ 的 Poisson 计数，耦合误差 $\ll1/P_0$。由 GRH 的素数定理分部求和，对任一 $J\subset(a,4]$，
$$
 \left|\sum_{(\log p)/B\in J}\frac1p-\int_J\frac{du}u\right|
              \ll L^{-41.5}(\log L)^{O(1)}.
$$
下端点为 $L^{83}$，上端积分的误差受下端控制。把整带切成 $O(L^5)$ 个长度 $\le L^{-5}$ 的小格，逐格耦合 Poisson 计数，失配概率 $\ll L^{-30}$。每端总点数超过 $L$ 的概率远小于此。成功时配对每一个点并共用拆分硬币，坐标和偏差 $\le L^{-4}$。用 $O(B)$ 的上确界和 $O(B^2)$ 的导数界，将 $\mathcal K_B$ 及下文固定宽核换到连续模型仅损失 $o(1)$。这个耦合比较的是相配的给定端点后的拆分均值，绝对值放在拆分均值之外。

连续模型中，所选点自身为强度 $\tfrac12 du/u$ 的 Poisson 过程。选中坐标和的分布 $F$ 在 $s>0$ 上有密度
$$
        \frac1{2s}\Pr\{s-4\le V<s-a\}\le\frac1{2s}
$$
几乎处处成立，$V$ 是另一份同分布的选中和。由标记一颗点，把 $\mathbb E[V g(V)]$ 写成 $\tfrac12\int_a^4\mathbb E g(V+u)\,du$ 可见。$Y$ 在支撑附近的一致密度上界和两个端点独立即给 $\mathbb E|\mathcal K_B|\ll1$。

## 3　先留出一颗大点

写 $k_{\lambda,R}(v)=R k_\lambda(Rv)$。要证明
$$
 \lim_{M\to\infty}\limsup_{N\to\infty}
    \sup_\lambda\mathbb E
      \left|\mathbb E_{\rm split}
        w(Y)\{k_{\lambda,B}(X-Y)-k_{\lambda,M}(X-Y)\}\right|=0.      \tag{C2}
$$
固定小 $c>0$，$a<c$。若 $X$ 端未选任何 $u>c$ 的点，核有贡献时 $X$ 必须大于固定正数，因为 $w$ 的支撑远离零，$M,B$ 可足够大。低段所选点坐标和的期望至多 $c/2$，故该事件贡献至多 $O(c)$。这里先对独立 $Y$ 平均，用有界密度和两个核的一范数界。

固定两端高段 $(c,4]$ 的总计数和所选子集。点可一开始按独立随机次序编号，给定计数后坐标独立且密度为
$$
                   \frac{1_{c<u\le4}}{u\log(4/c)}.
$$
对高段子集先用三角不等式移出绝对值，只对低段保留条件拆分均值。$X$ 端选中一颗高点后，留出其中第一颗，记其坐标为 $u_*$。给定其余高点坐标和两个低段点集，$u_*$ 与所有低段拆分独立，仍有上述有界密度。于是低段的任一坏事件，对 (C2) 的代价至多 $O_c(1)$ 乘它的概率，因可先对 $u_*$ 积分用两个核的一范数界。对好事件则可先对 $u_*$ 用 Cauchy，把绝对平均化成关于平移实变量的 $L^2$ 范数。这两次用法都不把绝对值移入低段拆分。

## 4　低段平方尾

独立的低段点集记 $S,T$。对每个端点取好事件
$$
     \mathcal G(S)=
     \{\#(S\cap(\ell,c])\ge .8\log(c/\ell)-C_*
            \text{ 对全部 }\ell=c2^{-j}\ge a,\quad j\ge0\}.
$$
每段计数的分布是均值 $\log(c/\ell)$ 的 Poisson 分布。负指数 Markov，取固定小 $b>0$ 使 $.8b+e^{-b}-1<0$，逐 $j$ 求和得 $\Pr(\mathcal G^c)\ll e^{-b C_*}$，对 $a$ 一致。

令 $\Phi_S(t)=\prod_{u\in S}(1+e^{itu})/2$。有
$$
       \mathbb E 1_{\mathcal G(S)}|\Phi_S(t)|^2
              \ll_{c,C_*}\big((1+|t|)^{-\gamma}+a^\gamma\big),
                 \qquad \gamma=.8\log2>1/2 .                         \tag{C3}
$$
对 $|t|\ge2/c$，取 $\max(a,|t|^{-1})\le\ell<2\max(a,|t|^{-1})$ 的上述格点。若 $m=\log(c/\ell)$ 有界则调整常数。否则舍掉 $\ell$ 以下的模长因子，只保留好事件在这一个格点给出的计数下界。条件于该计数为 $n$，$\ell$ 以上点独立，平方模期望为
$$
  \left(\frac12+\frac1{2m}\int_\ell^c\cos(tu)\frac{du}u\right)^n .
$$
因 $|t|\ell\ge1$，该积分绝对有界。$n\ge.8m-C_*$ 时上式 $\ll_{C_*}2^{-.8m}$。这证明 (C3)，不曾在给定全部好事件后主张坐标仍独立。

按 §3 条件化，其余已选高点给 $X,Y$ 的平移分别记为 $x_0,y_0$。令 $X_s,Y_s$ 为低段拆分和，给定低段点集的条件分布由 $\Phi_S,\Phi_T$ 给出。对 $u_*$ 用 Plancherel，平移不影响绝对值，两个核之差的 Fourier 因子为
$$
                 \widehat k_\lambda(t/B)-\widehat k_\lambda(t/M).
$$
剩余两个因子模长为
$$
     |\Phi_S(t)|,\qquad
          |\mathbb E_{\rm split} w(y_0+Y_s)e^{-itY_s}|
              \le (2\pi)^{-1}\int|\widehat w(v)||\Phi_T(v-t)|\,dv ,
$$
取 Fourier 约定 $\widehat w(t)=\int w(x)e^{-itx}\,dx$，平移相位已舍。第二个因子平方用 Cauchy 和 $|\widehat w|$ 的快衰，两个低段相互独立。由 (C3)，好事件内均方被常数乘下式控制，
$$
 \int_{\mathbb R}
    |\widehat k_\lambda(t/B)-\widehat k_\lambda(t/M)|^2
           \big((1+|t|)^{-2\gamma}+a^{2\gamma}\big)\,dt.              \tag{C4}
$$
其中第一项可积，因为 $2\gamma=1.1090\ldots>1$。在有界 $t$ 上先令 $B$ 趋于无穷再令 $M$ 趋于无穷，差对 $\lambda$ 一致趋零。第二项 $\ll a^{2\gamma}(B+M)$，它在固定 $M$ 时趋零，因为
$$
           B a^{2\gamma}=B^{1-2\gamma}(\log P_0)^{2\gamma}=o(1).
$$
故先选 $c$ 足够小，再选固定 $C_*$ 足够大，最后选固定 $M$ 足够大，得到 (C2)。本节的 $C_*$ 可与 JD 权中的截断参数独立选择。

## 5　固定宽度后回到乘法权

对固定 $M$，$w(y)k_{\lambda,M}(x-y)$ 是 $x,y\ge0$ 上连续且共用有界支撑的函数族。以 $e^{-x},e^{-y}$ 作坐标，在单位方形边缘用零延拓。由一致多项式逼近，可对所有 $\lambda$ 取同一个有限次数的多项式，系数连续依赖 $\lambda$。例如用同阶二维 Bernstein 多项式。给定端点，$e^{-vx}$ 的条件平均恰为 $G_{B,v}$。由 (C2)，以及对固定宽核与原窄核的 §2 耦合，得 (C1)。

这给出了实核在原独立端点概率空间上的绝对误差。对负频率、反向位置和复值权，只需各处用模长。该结论没有将完整算术稀疏矩阵升级为逐边绝对误差。算术矩阵到此实核之前仍需另付 CUT 的抽样和圆法的双线性型误差。
