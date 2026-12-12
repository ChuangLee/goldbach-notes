**Huang–Li 路线的充分门槛仍是 \(\beta>1/2\)。** 记 \(E_q\) 为 \(n\equiv N\pmod q\) 这一列的最大前缀中心化误差。复核原文的除数截断后，只需对每个充分大偶数证明
\[
\sum_{\substack{q\le N^\beta\\(q,N)=1}}\mu^2(q)E_q=o(N/\log N),
\]
就能接上已知的无模数抵消，得到哥德巴赫渐近式。这里仅需平方自由模数。现有估计尚未给出 Huang–Li 意义下任何固定的正水平。[完整研究笔记](/root/ai-workspace/article/goldbach/notes/08-mixed-level.md) · [Huang–Li 原文](https://arxiv.org/pdf/2005.03811)

**[草稿] 带模数后，每一档能节省接近半次对数。** 在商 \((N-n)/q\) 上抽取标记素数，可以在 Cauchy–Schwarz 之前合并模数，保留原来的模 \(N\) 行列式能量。只重新组合已有 Lean 能量界与上界筛，每档得到 \(o_\delta(N)\)。再采用 Lin 预印本的定量平方和，每档 \(D<q\le\min(2D,N^{1-\delta})\) 得到 \(O_{\delta,\eta}(N(\log N)^{-1/2+\eta})\)。这给出 \(q\le(\log N)^B\) 的逐模相对抵消，以及 \(Q=\exp((\log N)^\kappa)\)、\(\kappa<1/2\) 的全段绝对误差和 \(o(N)\)。新命题是纸面推导，尚未形式化。若按档均摊 Huang–Li 所需精度，当前还差约 \(3/2\) 次对数幂。下一步的具体对象是少标记大商的有符号贡献，以及笔记式 (10) 中随它一起出现的中心化项。[Lin 的定量输入](https://zenodo.org/records/24635814)

K2 的例外模数确实能用 Brun–Titchmarsh 吸收。断点在好模数只有近半次对数的相对节省，而 Huang–Li 普通侧的实际系数在大素模数 \(p\) 上等于 \(\log p\)，超出了良好可分解权的支撑。Droll 的稀释权也继承这里的单类估计。将它代入后，Huang–Li 控制的是 \(w*\Lambda\)，Droll 消去的是 \(w*w\)。[K2 定理 1.5–1.6](https://zenodo.org/records/24891561) · [Droll 的权构造](https://github.com/2batsloverandomartifactromps-dotcom/goldbach-frontier/blob/b9a1090c996159da138958e0939535a836e49d63/lean/Goldbach/Barrier2Weight.lean)

实验遍历了六个偶数的 **165,676 个模数**，并计算了 Selberg 平方权和 Rosser 上下权。\(N=10^8\) 时，\(\sum E_q/N\) 从 \(Q=N^{0.5}\) 的 \(0.03064\) 升至 \(Q=N^{0.6}\) 的 \(0.08413\)。最突出的异常在 \(N=9\,699\,690,\ q=14\,629\)，整列 56 项全为 \(+1\)，可由商的素因子范围逐项解释。有限样本不足以确定渐近水平。[实验报告与复跑方法](/root/ai-workspace/article/goldbach/experiments/T5-mixed/RESULTS.md) · [独立校验记录](/root/ai-workspace/article/goldbach/experiments/T5-mixed/validation.txt)