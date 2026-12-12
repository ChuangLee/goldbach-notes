# T19 · 二端复权的抽因子与第一处接口变化

[本工程已证，证明在 proofs/]（限代数部分：掩码划分、长变量扭转、Ramaré 共轭平方、行列式；R6 独立审稿 2026-12-11 通过）　双例外基数界保留 [依赖预印本: 逐点二元 CK]，且只对偶目标是外部声明的直接引用。**两端非平凡复相位的逐点抵消仍是 [猜想]，本稿不证。** 外部冻结 Lean 源码（CGandGameEngineLearner/goldbach-proofs@9be440f0e59a 及独立 CK 库 1ebcaf90）只经静态核对，未在本机编译，传递公理未复验；按 CLAUDE.md 探索阶段引用规则当输入用，回溯时再严格验证。　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

以下代数部分的证明已写全。[依赖预印本: 逐点二元 CK] 用于原筛界、盒子接口和参数范围。这里不假定复权的典型项抵消。

**引理。** 固定 $N$，两端的权为 $F_z,F_w$，其中 $F_z(n)=z^{\Omega(n)}$，$|z|=|w|=1$。原典型掩码及 Ramaré 共余因子平方适用于复相位。当分解 Vaughan 的一侧从 $\lambda$ 换成 $F_z$ 时，原 I 型长变量得到额外权 $F_{-z}(m)$。

**证明。** 以 $r$ 表示 CK 的标记个数。令 $T$ 指示命中至少 $3r$ 个不同素数带，$E=1-T$。逐项乘
$1=T(b)+T(a)E(b)+E(a)E(b)$ 即得三部分。交换第二项的端点时要一同交换 $z,w$。在双例外块上，权的绝对值为一，可以用原基数界 $O_{\varepsilon,r}(N(\log N)^{-1+\varepsilon})$。该界只需要本来的带及 $p\nmid N$ 时两个不同的禁余类。任意对数幂的**带符号典型项界**不在这条计数结论之内。[工程 §2①](../notes/06-corradi-katai-transfer.md)

> **R6 修订（2026-12-11）**：上面所引的外部双例外基数声明只对**偶目标**成立（冻结源码第 2275 行保留 `Even H`）。奇目标的同一界不是该声明的直接特化，依据另取 notes/06 §2⑥ 第 77–79 行的例外对注入 $(N,r)\to(2N,2r+2)$。T19 高度命题只用偶目标，不受影响。

令 $d=(a,N), h=N/d$，则两端提出的常因子为 $(zw)^{\Omega(d)}$。原掩码的带素数均不除 $N$，故除以 $d$ 不改变这些命中。对绝对值控制的大公因子尾部、过大光滑部分、粗糙部分含平方的集合，权的模亦不变。具体地，对粗素数 $p$ 而言 $F_i(p)=i,\ \mu(p)=-1$，平方自由并不能使两者相等。

准确的代换是 $F_z=\lambda F_{-z}$（逐点乘积）。将原粗糙平方自由部分的 $\mu(v)$ 乘 $F_{-z}(v)$，再用 $v=d_1d_2m$，这个因子就精确分给 $d_1,d_2,m$。光滑因子直接带回 $F_z(s)$。于是原式中 $q=s d_1d_2$ 所对应的 I 型内和，从 $\sum_m F_w(h-qm)$ 变成

$$
\sum_{m\in I}\mathbf1_{\rm coprime,rough}(m)\,
 F_{-z}(m)\,\mathbf1_{J,\rm avoid}(h-qm)\, F_w(h-qm).
\tag{1}
$$

这里各截断、互素、命中和回避条件均沿用原式。这个恒等代换也可在尚未删去平方时做，$\lambda F_{-z}=F_z$ 对全部正整数成立。旧 I 型进展估计的长变量上系数为一。$z=-1$ 恰恢复该系数。$z=i,-i$ 给非恒定的 $(-i)^{\Omega(m)},i^{\Omega(m)}$。例如在两个不同的大粗素数 $p,p'$ 上，粗数 $p$ 和 $pp'$ 上的该系数不同。旧 II 型中一个原为粗 Möbius 的系数也随之扭转，特别是只对指定粗 Möbius 系数给出的优弧估计需要重验。[粗糙 Vaughan 的长变量](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L16413-L16458) · [原 I 型输入](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L14265-L14290)

现在检查反射侧的抽因子。对一个给定图式，分开的 $r$ 个带各选一素数，积为 $A$。旧命中/避开条件在 $(A,u)=1$ 时分解成余因子条件，记其掩码为 $B_0(u)$。则 $F(Au)=B_0(u)w^rF_w(u)$，对同一组带的所有 $A$ 一致。倒数权分摊选择次数，不涉及权的符号。在一个 $A\asymp Y$ 档里，把含有标记及 $h-mn=Au$ 的余和记成 $D(u)$，则

$$
\left|\sum_u B_0(u)w^r F_w(u)D(u)\right|^2
\le \#\{u\text{ 在该档}\}\sum_u |D(u)|^2 .
$$

展开平方，在两个标记积 $A,B$ 上出现 $\eta(A)\overline{\eta(B)}\,\alpha_m\overline{\alpha_{m'}}\beta_n\overline{\beta_{n'}}$，$w^r\overline{w^r}=1$。公共标记及平方的误差仍可按原支撑计数。余下的 $h-mn=Au,\ h-m'n'=Bu$ 给
$Bmn-Am'n'=h(B-A)$。反向在 $(A,B)=1,\ mn,m'n'<h$ 时由整除恢复同一个正整数 $u$。至此 Hermitian 平方闭合。能量的几何形式本身没有给新系数的优弧小量。[原 Ramaré 接口](https://github.com/Goldbach-Proofs/binary-goldbach-chowla/blob/1ebcaf9077dd99c473017f87f9d7f3e6be8d13e3/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L15934-L15978)

这也逐一定位了三类配对。对 $(i,i),(i,-i)$，任一方向分解都有式 (1) 的新权。对 $(i,-1)$，若分解 $\lambda$ 侧，则长变量无新权，但反射侧的 $F_i$ 需要带主项的进展估计。反向分解则长变量带新权。典型侧由逐项掩码决定，不能总是指定对自己有利的方向。第一处形式不匹配在②。即使暂给无新权的方向，③原来对所有特征的幂次界也已被真实 $F_i$ 的模一和反驳。对 $(-1,-1)$ 两处都恢复原输入。[主特征反例](T19-character-sums.md) ∎
