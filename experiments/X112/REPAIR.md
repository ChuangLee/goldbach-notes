# X112 · 许可余类上的 Gram 矩阵独立校验

[B] 推过，假定局部分布如下。

每个好中心 $N\asymp X$，写 $y=N-x$，$G=P(x)P(y)$，$A=H(x)D(y)$。要求支撑满足原来的反射互斥，$0\le A\le1-c_0$ 有固定余量。令 $Y\asymp\min(x,y)\ge Y_0=(\log X)^{A_0}$。两端分开，取整段长度 $\asymp Y$，中间残段可并入相邻段。设
\[
 {\cal U}_q=\{u\bmod q:(u(N-u),q)=1\}.
\]
取足够小的固定 $\eta>0$，使 $G,A$ 的非零点均落在 ${\cal U}_q$，$q\le Y^\eta$。对这两种质量 $V$，要求任意子区间 $J$ 与 $u\in{\cal U}_q$ 同时满足
\[
 \sum_{x\in J,\ x\equiv u\bmod q}V(x)
 =\frac1{|{\cal U}_q|}\int_J \rho(x)\,dx+O(\lambda_Y Y^{1-\eta}),\qquad
 \rho(x)\asymp\lambda_Y>0.                                      \tag{1}
\]
通常 $\rho(x)=\mathfrak S(N)/(\log x\log y)$。只需在一批幂次细网端点有此输入，再由非负和主项上界插值，适当缩小 $\eta$。仅知两表差小而未控制共同密度时，以下逆矩阵步骤需要另补下界。

## 2　精确匹配低模与块内矩

取 $0<\gamma<\eta/20$，$Q=\lfloor Y^\gamma\rfloor$，$K=\lceil2/\gamma\rceil$。每段切成长度 $\asymp Y^{1-\gamma}$ 的整块 $I$，变量线性缩到 $[0,1]$。

在 ${\cal U}_{p^k}$ 上取均匀概率。上一级的函数拉回仍等距，因为每个上一级许可类有相同数量的提升。对每级取前级正交补的一组实标准正交基，零级为常数。按 CRT 取各级张量积，保留对应模数 $d=\prod p^k\le Q$ 的张量。它们两两在公倍模数的许可类上正交，且张成每个 $q\le Q$ 上的全部许可类函数。每个基函数绝对值 $\le\sqrt d$。再乘块上 $0,\ldots,K$ 次归一 Legendre 多项式，记所得列向量为 $f$，维数 $O_K(Q^2)$，坐标上界及块内多项式的总变差均 $O_K(\sqrt Q)$。

令
\[
 M=\frac{\sum_I A f f^{\mathsf T}}{\lambda_Y |I|},\qquad
 b=\frac{\sum_I (G-A) f}{\lambda_Y |I|}.
\]
(1) 的主项给 $M$ 一致正的下界，因为离散部分正交，连续权 $\rho/\lambda_Y$ 有正下界。两列合测的模数至多 $Q^2$，按类求和及分部积分，每个矩阵元误差 $O_K(Q^3 E)$，其中 $E=Y^{-\eta+\gamma}$。所以算子误差 $O_K(Q^5 E)=o(1)$。同理 $\|b\|_2\ll_K Q^{5/2}E$。改用
\[
             \widetilde A=A(1+f^{\mathsf T}M^{-1}b).
\]
相对改动 $O_K(Q^4 E)=o(1)$ 保留支撑和概率余量。每个 $q\le Q$ 的每个许可类上，$\widetilde A-G$ 的 $0$ 至 $K$ 次块内矩全部为零。每块只解一个 $O_K(Q^2)$ 阶实对称正定系统，大公倍数空间不必实际建立。
