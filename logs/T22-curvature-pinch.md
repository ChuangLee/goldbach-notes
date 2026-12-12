五项交付已写入[总报告](/root/ai-workspace/article/goldbach/notes/27-curvature.md)。新证明均标为「草稿，待独立审稿」。

1. **整数对照｜文献已证，曲率推导为草稿。** Balazard 的原定理给出充分大 \(x\) 上全部 \(k\) 的单峰性。由 Selberg 的一致式可进一步推出，对每个固定 \(A>0\)，\(1\le k\le A\log\log x\) 整窗严格对数凹。\(k\ge2\) 的曲率主项为 \(\log(k/(k-1))\)，证明给出了显式二阶修正。[Balazard 原文第 256 页](https://www.numdam.org/article/AIF_1990__40_2_255_0.pdf#page=3) · [完整推导](/root/ai-workspace/article/goldbach/proofs/T22-integer-curvature.md)

2. **结构来源｜草稿。** \(N=146\) 的整除支撑违反阈值条件，\(N=26\) 的有限秩差出现两种符号。能传给真实系数的是独立局部乘积的 **Newton 不等式**，条件是三项的筛误差小于其严格余量。在 GRH 下取 \(z=N^{1/8}\)，对每个充分大的偶数 \(N\)，同时有 \(\kappa_1,\ldots,\kappa_{11}>0\)。[三个可证范围及证明](/root/ai-workspace/article/goldbach/proofs/T22-logconcave.md)

3. **端点｜草稿，选 (b)。** 若所有素数同次，且乘入素因子的次数增量位于同一正向锥，则该层出现时就是暴露顶点。对任意齐次次数，都可以固定其余全部系数、保持所有相邻二次型的严格符号，仍使首个纯项趋零。因此反向 Cauchy–Schwarz 单独给不出 \(\kappa_2\) 的统一上界，也给不出端点 \(c_1\) 的正下界。[带量词的命题、反例与公理出口](/root/ai-workspace/article/goldbach/proofs/T22-endpoint.md)

4. **试运行｜草稿。无压缩力。** 用同一 Newton 不等式重证了整数窗口的单峰性。新证明仍需 Selberg 一致式，还多用了一次 Weierstrass 乘积截断。[逐步比较](/root/ai-workspace/article/goldbach/proofs/T22-integer-curvature.md)

5. **数值｜已复算。** 11 个 \(N\)、六个 \(u\) 共 66 张直方图，已列全部曲率及局部校正对照。按题面，\(c_0(N,N)=0\)，故 **\(\kappa_1(N,N)\) 恒未定义**。L7 平移后的指标对应本题 \(\kappa_2\)，本轮范围为 **0.990294–2.082984**。二的幂子列随 \(N\) 下降，混合样本不随 \(\log\log N\) 单调。L7 原表全部复现。[数据、趋势图与复算代码](/root/ai-workspace/article/goldbach/experiments/T22-curvature/RESULTS.md)