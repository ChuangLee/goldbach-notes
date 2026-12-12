**[本工程已证，证明在 proofs/]** 任意整数指标 \(R,S\) 都有有限的 Smith 充要判据。两棵 \(p\)-进树各选一次前缀，再检验带整数标签的 Schur 多项式整除性。通过时，半标准杨表公式给出全部不变因子。一侧每层均匀时，判据简化为纯占数检查。[完整报告](</root/ai-workspace/article/goldbach/notes/41-lambda-module.md>) · [一般判据与因子公式](</root/ai-workspace/article/goldbach/proofs/T29-prefix.md>) · [纯占数判据](</root/ai-workspace/article/goldbach/proofs/T29-tree.md>)

三个反例划出了边界。

- **无标签树不能判定 Smith 形是否存在。** 在 \(p=2\) 固定 \(S=(0,1,2,5,8)\)，将 \(R=(0,1,3,4,8)\) 中的 3 换成 7，所有两点的二进距离保持不变，Smith 形却从存在变为不存在。
- **[已证伪] “有 Smith 形时只出现分圆因子。”** 在 \(p=3,\ R=S=(0,1,3)\)，末因子相伴于 \(T^2\Phi_3(x)(1+x+x^3)\)。其中 \(1+x+x^3\) 给出非分圆分支。三阶是最小阶数。
- **不能分解为循环模直和的最小阶数是四。** 取 \(p=3,\ R=(0,1,3,6),\ S=(0,1,3,4)\)，则 \(\operatorname{Fitt}_1(X)=T^3\Phi_3(x)(3,T)\)。结合零阶 Fitting 理想，还能排除没有整除次序的循环直和。该例在所有 \(n\ge3\) 层的 Smith 指数都是 \((0,1,5,12)\)。[三个反例的手算证明](</root/ai-workspace/article/goldbach/proofs/T29-obstruction.md>)

对任意有限层，报告给出了用整数格计算全部 Smith 指数及零对角元的方法。L14 的 I、Λ、F 三条主体推导均通过独立核对。按逐步对照的计步口径，Chebotarëv 赋值为 **5 对 5**，Delvaux–Van Barel 完整阶梯为 **7 对 7**，特征二连续指标公式为 **6 对 5**。连续指标的混合特征公式已包含在 Miller–Stanton 定理 7(a) 的特化中。[有限层算法](</root/ai-workspace/article/goldbach/proofs/T29-fibres.md>) · [L14 核对](</root/ai-workspace/article/goldbach/proofs/T29-audit.md>) · [三项试运行](</root/ai-workspace/article/goldbach/proofs/T29-trials.md>) · [Miller–Stanton 原文](https://arxiv.org/pdf/1704.03539#page=15)

**[数值证据]** 2,667 个整系数输入的判定与穷举 Fitting 理想一致，927 个有限层输入的全部指数与独立范数计算一致。证明已独立审稿，未作 Lean 形式化。[实验代码与结果](</root/ai-workspace/article/goldbach/experiments/T29-lambda-module/RESULTS.md>)