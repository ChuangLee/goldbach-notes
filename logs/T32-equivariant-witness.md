**有**，在 \(K=\mathbb Q(\sqrt2)\) 中，对每个 \(N\ge4,\ N\equiv4\pmod8\)，令 \(e_N\) 表示 \((N^2-8)/8\) 为整数平方的指示函数，则有序数 \(r_K(N)\equiv2e_N\pmod4\)，无序数 \(u_K(N)\equiv e_N\pmod2\)。[主报告](/root/ai-workspace/article/goldbach/notes/47-equivariant-witness.md)

**完整证明草稿均按 `[猜想]` 分级，待独立审稿。**

- **二次域。** 这条数列上没有有理惯性素数对。唯一可能的非自由轨道由两个共轭的范数 \(2\) 素元组成，因此一次平方检验就够了。非零余数恰出现在无限 Pell 序列 \(4,20,116,676,3940,\ldots\)。[标记同余与 Pell 证明](/root/ai-workspace/article/goldbach/proofs/T32-marks-and-pell.md)
- **三次域。** 对每个偶数 \(N\ge4\)，小除数容斥与中国剩余定理可算出 \(r_K(N)\bmod6\)，完整展开有 \(4^{\pi(\sqrt{N-2})}\) 对子集。另写全了随机模型中模 3 余数趋于均匀的概率界。[三次域公式与模型证明](/root/ai-workspace/article/goldbach/proofs/T32-cubic.md)
- **函数域。** 对奇 \(q\)，在 \(\mathbb F_{q^2}[t]\) 中把 \(2f\) 写成两个首一二次不可约式之和，无序计数为奇数，当且仅当 \(\operatorname{disc}f\ne0\) 且 \(q\equiv3,5\pmod8\)。证明还给出有序计数的精确值。三次情形已有同判别式、相反奇偶的反例。[函数域证明](/root/ai-workspace/article/goldbach/proofs/T32-finite-fields.md)

**`[数值证据]`** 按余数从 0 起排列，二次域 \(4\le N\le3000\) 的 \(u\bmod2\) 频数为 \((944,555)\)，\(r\bmod4\) 为 \((879,56,499,65)\)，全部 1499 行与 L17 逐点一致。三次域直接枚举到 \(210\)，\(r\bmod3\) 为 \((33,34,37)\)。真素数的渐近等分布仍未证明。函数域的二次闭式通过了 453 个目标的穷举核对。[代码、分组频数与复现命令](/root/ai-workspace/article/goldbach/experiments/T32-equivariant/RESULTS.md)

**试运行**按原证与标记重写的顺序，Zagier 为 **4→4，同长**。Pellet–Stickelberger 为 **4→5，多一步**，增加的是把根集的两个取向与判别式的两个平方根作等变识别。两篇均读到原文。[逐步对照](/root/ai-workspace/article/goldbach/proofs/T32-trials.md) · [Zagier 原文](https://people.mpim-bonn.mpg.de/zagier/files/doi/10.2307/2323918/fulltext.pdf#page=2) · [Pellet 原文](https://archive.org/download/comptesrendusheb86acad/page/n1076.jpg)