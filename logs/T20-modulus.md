**当前可交付的固定幂指数记为 \(\theta_{\max}^{\mathrm{当前}}=0\)。** 已得到对数幂模的一致结论，真实最优指数仍待定。[完整报告](</root/ai-workspace/article/goldbach/notes/23-modulus-ladder.md>)

令 \(T=\log\log N\)。在 Dirichlet GRH 下，对每个固定 \(B>0\)，存在只依赖 \(B\) 的起点 \(N_B\)。对每个偶数 \(N\ge N_B\)、每个素数幂 \(q=\ell^e\le(\log N)^B\) 且 \(\ell\nmid N\)，以及每个整数
\[
1+\lceil T\rceil\le j\le1+2\lceil T\rceil,
\]
都有素数 \(p<N\) 满足 \(q\mid N-p\) 和 \(\Omega((N-p)/q)=j\)。此推导为 **[猜想]（待独立审稿）**，依赖 T19 草稿、[依赖预印本: 逐点二元 CK]、[依赖预印本: K3 复权混合 CK]。[商层下界与抽系数](</root/ai-workspace/article/goldbach/proofs/T20-layers.md>)

**首个断点在 II 型平方和。** I 型在小正幂处仍有幂次余量，主项为 \(\mathfrak S(Nqm)\)，其中 \(\ell\) 的完整局部因子是 \(\ell/(\ell-1)\)。II 型碰撞保留模 \(N\) 的行列式，但须把余因子限制在 \(q\) 的倍数上。原盒界给 \(N/(\sqrt q\,\log^{P/2}N)\)，而所需尺度是 \(N/(q\log^D N)\)。取 \(q\asymp N^\theta\)，两者之比对任意固定 \(\theta>0,P,D\) 都发散。超过 \(1/2\) 后，仅保证该余类有素数就已要求最小素数指数至多 \(1/\theta<2\)，商层条件还须另证。[I 型证明](</root/ai-workspace/article/goldbach/proofs/T20-type-I.md>) · [盒界与缺额](</root/ai-workspace/article/goldbach/proofs/T20-box.md>) · [Linnik 指数换算](</root/ai-workspace/article/goldbach/proofs/T20-linnik.md>)

全偶数高度目前取 T19 的 \(K_{19}(N)\)，满足 \(K_{19}(N)/T\to\infty\)。若补出一个固定正指数 \(\theta\)，即可取
\[
K_\theta(N)=\lceil T\rceil+\left\lfloor\frac{\theta\log N}{\log\ell(N)}\right\rfloor .
\]
其中 \(\ell(N)\) 依次取 \(3,5,7,\ldots\) 中第一个不整除 \(N\) 的素数。

六个目标的逐层计数已用独立筛法复核。\(N=3\cdot2^{20}+2\) 的奇素端最后到 \(k=11\)，允许 \(p=2\) 后到 \(k=20\)，说明 \(\log_3N\) 上界必须注明奇素端。[逐层结果](</root/ai-workspace/article/goldbach/experiments/T20-modulus/RESULTS.md>) · [复算代码](</root/ai-workspace/article/goldbach/experiments/T20-modulus/count.cpp>)

- 本稿足以经独立审稿支持「GRH 下存在 \(c>0\) 使 \(K(N)\ge c\log N/\log\log N\)」的把握：**0%**。固定正幂的逐模平方和仍缺证明。
- 「\(\theta_{\max}\) 之上的卡点与式 (8) 不逐字等价」的把握：**100%**。当 \(e\ge2\) 时，式 (8) 排除该模数，且在本题每个候选位置都有 \(\mu(N-p)=0\)。