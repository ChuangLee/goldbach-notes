# T19 · 从单位圆一致比较到阶梯高度

[本工程已证，证明在 proofs/]（R6 独立审稿 2026-12-11 通过）　条件：Dirichlet GRH。[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。范围：每个先固定的 $A>0$、偶目标；对角结论 $K(N)/\log\log N\to\infty$ **无速率**（未指定 $T\log T$ 或 $T^2$）。外部冻结 Lean 源码（CGandGameEngineLearner/goldbach-proofs@9be440f0e59a 及独立 CK 库 1ebcaf90）只经静态核对，未在本机编译，传递公理未复验；按 CLAUDE.md 探索阶段引用规则当输入用，回溯时再严格验证。　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

证明已写全。[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。假设 Dirichlet GRH。

**命题。** 对每个预先指定的实数 $A>0$，存在 $Y_A$，使每个偶数 $N\ge Y_A$ 同时对所有整数 $2\le k\le A\log\log N$ 成立 $R_k(N)$。可以指定一端为素数，另一端恰有 $1+k\lceil(\log\log N)/k\rceil$ 个素因子（计重数）。此外，可从这些解析起点定义一个统一高度 $K$，使 $K(N)/\log\log N\longrightarrow\infty$。

**证明。** 记 $T=\log\log N,\ L=\log N,\ R=\max(2,A)$。先选 $D=Q(R)+2$，然后取[混合引理](T19-mixed-typical.md)返回的 $r(D)$ 和起点。将 $V_z,M_z$ 当作 $z$ 的多项式。对任意整数 $m\ge0$，积分

$$
\frac1{2\pi}\int_0^{2\pi}(V_{e^{it}}-M_{e^{it}})e^{-imt}\,dt
$$

精确抽出 $\Omega=m$ 的系数差，故其绝对值至多 $N/L^D$，对所有 $m$ 同时成立。对模 $k$ 的一类也可直接用 $k^{-1}\sum_{a=0}^{k-1}e^{-2\pi i a/k}(V_{e^{2\pi i a/k}}-M_{e^{2\pi i a/k}})$，误差同样没有 $k$ 损失。这个次序利用了原比较的绝对误差与相位无关。

> **R6 修订（2026-12-11）**：上式的相位 $e^{-2\pi i a/k}$ 只抽余类 $1$（主命题恰用余类 1）。一般余类 $c$ 的正确恒等式是 $\sum_{j\equiv c\,(k)}e_j=k^{-1}\sum_{a=0}^{k-1}e^{-2\pi iac/k}E(e^{2\pi ia/k})$；照抄上式到其他余类是错的（反例 $E\equiv1$）。

在 $m=1+k\lceil T/k\rceil$，对应的正主项 $M[m]$ 由[典型层计数](T19-typical-layer.md)至少为 $c_{A,r}N L^{-Q(R)}T^{-C_{A,r}}$。因为 $Q$ 在 $[1,R]$ 单调，且 $L^2/T^{C_{A,r}}\to\infty$，有 $N/L^D=o_{A,r}(M[m])$，一致于 $2\le k\le AT$。在 $V[m]$ 中去掉真素数幂 $p^e,\ e\ge2$，代价不超过 $O(\sqrt N L^2)$，因为每一指数最多有 $\sqrt N$ 个底数，指数至多 $L/\log 2$。故保留的一端真素数的带对数计数为 $(1+o_A(1))M[m]>0$。另一端 $u=N-p$ 恰有 $m$ 个素因子，是大于一的合数。模型中用平方自由数给下界，推回的 $u$ 只承诺 $\Omega(u)=m$。若直接投影到余类，因其模型质量至少为 $M[m]$，同样得到相对于**该掩码及局部权主项**的渐近式。

若只用外部已组装的 $D=3$，取原来的全典型掩码，它包含上面用于计数的整数。当 $Q(\max(2,A))<3$ 时，上段比较仍成立。因此任意固定 $A<4.31913656\ldots$（右端指 $Q(A)=3$ 的大根）均可由这一条现成估计得到，例如 $A=4$。此推论独立于任意 $D$ 的重新组装。[固定误差的原声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1225-L1238)

给出起点与对角函数。$Y_A$ 可取上述 $D,r$ 的解析起点、带计数起点、及两项误差之和此后小于主项下界一半的起点的最大值。这三个条件都只涉及解析估计。若 $N_0(k)$ 取使所有后续偶数通过 $R_k$ 的最小起点（约定至少 4），则每个固定 $A>0$ 均有

$$
N_0(k)\le\max\{Y_A,\lceil\exp(\exp(k/A))\rceil\}.
$$

特别地，$\log\log N_0(k)=o(k)$，隐含的起点没有数值化。对正整数 $j$ 固定一组上述充分起点 $Y_j$。令 $X_0=3,\ X_j=\max(X_{j-1}+1,Y_j,\lceil e^{e^j}\rceil)$。对 $N\ge X_1$ 取

$$
J(N)=\max\{j\ge1:X_j\le N\},\qquad K(N)=\lfloor J(N)\log\log N\rfloor. \tag{1}
$$

较小 $N$ 上置 $K(N)=2$。最大值有限且 $J(N)\to\infty$。由于 $N\ge Y_{J(N)}$，第一段同时给出所有 $2\le k\le K(N)$ 的见证。又 $J(N)\le T$，所以该构造始终 $K(N)\le T^2$（在 $N\ge X_1$ 上）。这只是所选高度的上界，不能读成已覆盖 $T^2$。对角化没有用 $R_k$ 自身的最后反例来定义高度。∎
