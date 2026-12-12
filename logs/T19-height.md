**[猜想]（待独立审稿）** 写 \(T=\log\log N\)。本轮得到的显式高度是 **任意预先指定的常数倍 \(AT\)**。在 [依赖预印本: 逐点二元 CK] 和 [依赖预印本: K3 复权混合 CK] 的工程口径下，条件推导给出

\[
\mathrm{GRH}_{\rm Dirichlet}\Longrightarrow
\forall A>0\ \exists Y_A\
\forall N\in2\mathbb N\cap[Y_A,\infty)\
\forall k\in\mathbb Z\cap[2,AT],\quad R_k(N).
\]

见证可取 \(N=p+u\)，其中 \(p\) 是素数，\(\Omega(u)=1+k\lceil T/k\rceil\)。对起点 \(Y_A\) 作对角化，还得到一个满足 \(K(N)/T\to\infty\) 的阶梯函数。当前缺口是给这个发散因子指定速率，例如覆盖 \(K(N)=\lfloor T\log T\rfloor\)。[完整命题与卡点](/root/ai-workspace/article/goldbach/notes/22-ladder-height.md) · [高度与起点证明](/root/ai-workspace/article/goldbach/proofs/T19-height.md)

**\(k=4\) 的直接移植断在第②步。** Ramaré 抽因子和复数 Cauchy–Schwarz 均闭合，但 Vaughan 展开后，原来无权的长变量多出 \((-i)^{\Omega(m)}\)。第③步的旧幂次界也有真实反例：模一主特征的和模长渐近于 \(|c_i|N/\log N\)。算全公因子分层后，主特征合计仍为 \((N-1)/16+O(N/\log N)\)。\(R_4\) 的正性由混合 CK 单独给出，固定模数声明已给出 \((1+o(1))\pi(N)/4\) 个素数端见证。[主特征计算](/root/ai-workspace/article/goldbach/proofs/T19-principal.md) · [固定模数原声明](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2.lean#L693-L708)

**\(2.155\,T\) 的天花板已被越过。** 混合 CK 在整个单位圆上保留同一个典型层主项，抽取精确 \(\Omega\) 层时没有 \(k\) 倍误差。仅用公开的 \(N/\log^3N\) 估计就足以取 \(A=4\)。推广到任意固定 \(A\) 用了本轮对盒界指数的重新组装，这部分已写全，外部源码仅作静态审读。[原一致估计](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/9be440f0e59a/lean/Conjectures/Goldbach/KcOmegaTargetModmV2/TypeIIZ.lean#L1225-L1238) · [参数核算](/root/ai-workspace/article/goldbach/proofs/T19-mixed-typical.md)

数值实验的 42 组计数已独立复算。\(N=10^6,10^7\) 时，模 4 有序表示分别为 47,120、467,375，是均匀基准的 0.7539、0.7478 倍。[代码](/root/ai-workspace/article/goldbach/experiments/T19-height/count.py) · [结果](/root/ai-workspace/article/goldbach/experiments/T19-height/RESULTS.md)

「GRH 下 \(R_4\) 对充分大偶数成立」经独立审稿后站得住的把握：**99%**。  
「\(K(N)\to\infty\)」经独立审稿后站得住的把握：**99%**。