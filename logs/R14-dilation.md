[审稿报告](/root/ai-workspace/article/goldbach/codex-tasks/R14-report.md) · [整周期精确值与模型差值](/root/ai-workspace/article/goldbach/experiments/R14-check/moments.tsv) · [分层精确值](/root/ai-workspace/article/goldbach/experiments/R14-check/layers.tsv)

**通过**

- 式 (1)–(14) 在报告列明的前件下均成立。四个筛深共核对式 (1) 的 32,580 个点、式 (3) 的 16,290 个偶类、394 组整周期矩和 168 组分层矩，全部精确相等。
- 固定筛深的窗口极限、频谱公式、投影下界及 \(w=3\) 平移反例成立。独立重算得到 \(w=100\) 投影下界的整数部分为 **5,082,177**。
- 比较引理 (13) 对固定 \(K,H\) 和共同平方根筛深成立。其 Pearson 推论另需共同中心、尺度及样本标准差的一致正下界。
- 相位模型在所列分布假设下的推导成立。Salazar 的子列公式和 Beck–Robins 的端点公式均核到原文。[Salazar §4](https://arxiv.org/pdf/2609.22305#page=11) · [Beck–Robins Thm. 1.5](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/beckrobins2.pdf#page=27)

**有缺口**

- 相位的边际分布及跨素数独立性未经证明。取 \(\gamma=1,k=6\)，模型预测 \(+0.060858\)，而 \(w=11,13\) 的精确相关分别约为 \(-0.009554\)、\(-0.143431\)。
- 「乘数 \(1.5\)」未写方向。在稿列条件下，滤后 Pearson 等于原值的 \(2/3\)，回推才乘 \(1.5\)。
- 两个窗口的端点及最大值、既有实验的实现与误差、素数匹配窗口的实测比较，均缺少可核材料。两份文稿也未列出 Louboutin–Munsch 引文，报告已定位其原文中的余切公式与 Euler 因子。

**错误**

1. 「任意两个线性统计量均有有理二阶矩」。取 \(w=3\)，\(D\) 与 \(\sqrt2D\) 的交叉矩为 \(8\sqrt2/27\)。
2. \(\gamma=1/2\) 的绝对抽样权若仅乘 \(v_p,t_p\) 的局部权比，会漏掉 \(\delta^{-1}\)。\(w=3\) 时恰差三倍。
3. 「\(w\le13\) 时该滤波消掉全部频率」缺少步长条件。取 \(w=3,H=2\)，有 \(\mathcal HX(8)=\sqrt6\)。
4. 原稿已标为证伪的「非零平移必给零相关」确实错误。\(w=3,k=2\) 的两个非零平移都给出 Pearson \(+1\)。