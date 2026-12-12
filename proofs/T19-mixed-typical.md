# T19 · 混合 CK 在一个典型图式上的单位圆一致比较

[本工程已证，证明在 proofs/]（R6 独立审稿 2026-12-11 通过）　条件：Dirichlet GRH。[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。范围：每个**先固定**的 $D$，一个首带图式 $I_r$ 上对整个单位圆一致的比较；不得读成「从单条 $D=3$ 外部终式直接得任意 $D$」。外部冻结 Lean 源码（CGandGameEngineLearner/goldbach-proofs@9be440f0e59a 及独立 CK 库 1ebcaf90）只经静态核对，未在本机编译，传递公理未复验；按 CLAUDE.md 探索阶段引用规则当输入用，回溯时再严格验证。　〔原标注：[猜想]（待独立审稿）　…；审稿报告 codex-tasks/R6-report.md〕

[依赖预印本: 逐点二元 CK] [依赖预印本: K3 复权混合 CK]。假设 Dirichlet GRH。以下任意固定 $D$ 的组装是本轮推导。已公开的终端声明取 $D=3$，并合计所有典型图式。这里只静态使用冻结版本的中间不等式。

写 $L=\log N,\ W=\lfloor N^{1/40}\rfloor,\ Z=\lfloor\exp(L^{63/128})\rfloor$，参数 $\varepsilon=1/8$。第 $j$ 带的素数满足 $p\nmid N,\ 2^j L^{1/64}<\log p\le2^{j+1}L^{1/64}$。给定 $r\ge1$，以 $I_r(u)$ 指示命中最前面的 **全部** $3r$ 带。记

$$
\mathfrak S(v)=2C_2\prod_{\substack{p\mid v\\p>2}}\frac{p-1}{p-2},\qquad
C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right)>0
$$

（两积均取素数）。对偶 $N$、$|z|=1$，定义

$$
\begin{aligned}
V_z&=\sum_{\substack{W<n<N\\(n,N)=1,\ P^-(n)>Z}}
         \Lambda(n)I_r(N-n)z^{\Omega(N-n)},\\
M_z&=\sum_{\substack{1\le u<N-W\\(u,N)=1}}
          \mathfrak S(Nu) I_r(u) z^{\Omega(u)}.
\end{aligned}
$$

**引理。** $\forall D\ge1\ \exists r=r(D)\ge1,\ X_D:\ \forall$ 偶数 $N\ge X_D,\ \sup_{|z|=1}|V_z-M_z|\le N/L^D$.

**证明。** 先记录外部输入的参数，避免从终定理的 $D=3$ 外推。K3 的粗糙 Vaughan 恒等式在 $\Lambda(n)$ 侧给 $T_1-T_2+T_3$。给定 $J$ 命中、Avoid 回避，以 $F_J(u)=1_{J,\mathrm{Avoid}}(u)z^{\Omega(u)}$ 测试。对每个固定 $r$ 及任意 $t\ge10$，该版本的三个估计分别给出

- $T_1=M_z+O(N/L^t)$（取本引理的 $J$、空 Avoid，$N$ 偶故 $Nu$ 偶）。
- $T_2=O(N/L^t)$。
- II 型在底边短盒的输入可取 $O(N/L^s)$，其中 $s\ge10$ 任意固定。

起点依赖 $r,t,s$，位于 $\forall\,|z|\le1$ 之前。I 型的自由变量来自 **$\Lambda$ 的** Vaughan 展开，权为常数或对数。非主特征估计后，要保留容斥中每个模数 $q d$ 的单位类均值 $1/\varphi(qd)$。重组这些主特征及 Möbius–totient 和给出 $\mathfrak S(Nu)$。上述 $T_1$ 输入的右边就是这个加权和。[三个估计的声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L32-L45) · [第二项](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L283-L297) · [底边盒](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIBoundsZ.lean#L521-L535) · [带主项进展式](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeICharZ.lean#L756-L783)

给 II 型指定一个劣弧节省指数 $P>1$，系数参数取 $C_\alpha=C_\beta=1$。CK 劣弧声明按此次 $P$ 返回 $r,A_0$ 及起点。然后对同一个 $r,A_0$ 在 GRH 下取优弧指数 $P$。两步均在选 $N,z$ 之前。取 $J=\{0,\ldots,3r-1\}$，充分大时总带数超过 $3r$。在这些带中隔三带选一带可得尺度比至少 8 的 $r$ 个池。每池的倒素数和在 $[1/8,3]$ 内（带 Mertens 或普通 Mertens，删去 $p\mid N$ 损失 $o(1)$）。验证盒子条件时取原目标与约化模同为 $N$。池素数与 $N$ 互素，$\log p$ 在原上下限内，$p^2\le W$，选出 $r$ 个之积为 $N^{o(1)}$。二进母盒的尺度（R6 修订：不是每个几何小区间的实际长度，小区间靠在母盒上把 $\beta$ 延零处理）至少 $W\ge N^{1/50}$。第一个系数仍为互素粗数上的 $\mu$。第二个系数为互素粗数上的 $\sum_{d\mid n,\,d>W}\Lambda(d)$，绝对值至多 $L$。这保留了原优弧的粗 Möbius 输入。反射侧每次提出常相位 $z^r$，适用 K3 的复权池分解。[劣弧的自由指数与支撑](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L12868-L12892) · [优弧的自由指数与指定系数](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/ChowlaTypicalLiouvilleCancellation.lean#L7610-L7628) · [复权分解](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L47-L76)

具体核算任意节省指数。取 $\kappa=L^{-b}$，几何盒个数参数 $H=\lceil L/\log(1+\kappa)\rceil+1\ll L^{b+1}$。对任意固定 $b\ge1,\ P>1,\ s\ge10$，在 $2/W\le\kappa$ 后，复权原始盒界（尚未代入数值 $25,110,45$）给

$$
\frac{|T_3|}{N}\ll
 L\kappa^2 H+\frac{L^2}{W}
 +HL\{L\,3^rL^{-P/2}+rL e^{-L^{1/64}}+L^{-P-4}\}
 +H L^{-s}. \tag{1}
$$

其中 $L^{-P-4}$ 来自不足 $N/L^{P+5}$ 的小面积盒，其余盒满足劣弧的面积下限。取

$$
t=D+10,\qquad b=t+5,\qquad P=2(b+t+8),\qquad s=b+t+5 .
$$

第一项为 $O(L^{2-b})$，含 $3^r$ 的项为 $O(3^r L^{b+3-P/2})$，小面积项为 $O(L^{b-2-P})$，末项为 $O(L^{b+1-s})$。其余两项由 $W\asymp N^{1/40}$ 和 $\exp(L^{1/64})$ 吸收。故 $|T_3|\ll_D N/L^t$，统一于整单位圆。上段所选 $r$ 虽随 $P$ 改变，但在这里已固定，所有隐常数均可在 $X_D$ 处吸收。将三项相加并用 $t>D$ 即得结论。只估一个指定图式，无需支付图式数。[原始盒界与各参数](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L732-L785) · [同一 Vaughan 展开和池输入的连接处](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1446-L1458) ∎

**可单独使用的固定精度。** 原定理直接给 $\exists r,X_3\ \forall N\ge X_3\ \forall |z|=1$ 的 $N/L^3$ 比较，掩码为“任意 $3r$ 个带命中”。后面的正质量构造命中最前 $3r$ 带，自动属于这个较大的掩码。此版本足以独立验证一个超过题面猜测常数的高度。[已发表源码中的 $D=3$ 声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1225-L1238)
