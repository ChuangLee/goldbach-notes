独立核对未发现引理 T 的漏洞，改变整数代表可以改变 \(g,d_g\)，实际子式及其赋值保持不变。[完整报告](</root/ai-workspace/article/goldbach/notes/39-hilbert-valuation.md>)

**H(a) 一般为假**：在 \(\mathbf F_2^6\) 有一个 36 阶子式满足 \(v_\pi=79<80=w(R)\)、\(w(S)=78\)，而且对每个固定素数，这个差距都可任意大。[反例的手算证明](</root/ai-workspace/article/goldbach/proofs/T28-counterexample.md>)  
[草稿，待独立审稿] 当 \(k\le p\) 时 H(a) 成立，H(b) 由显式的双侧 Hilbert 配对非零判定，一般情形则可用整数匹配数的 \(p\) 进位判定是否恰好取到原权重。[取等公式](</root/ai-workspace/article/goldbach/proofs/T28-hilbert-filtration.md>)  
(c)(d) 已得到全部赋值层的精确公式，\(k\ge2\) 时子式为零恰好等价于每个内积总和类中奇偶匹配等数；[数值证据] 9,216 对样本的赋值和单位剩余类均与独立范数计算一致。[逐层证明](</root/ai-workspace/article/goldbach/proofs/T28-matching-layers.md>) · [实验结果](</root/ai-workspace/article/goldbach/experiments/T28-hilbert-valuation/RESULTS.md>)

两组独立点的实平坦展开在 Schaback 2005 已核到原文，Lee–Micchelli 2013 核到摘要及推论 2.9 的复述，Lee–Micchelli–Yoon 2015 核到摘要。[Schaback 作者稿](https://num.math.uni-goettingen.de/schaback/research/papers/MIbPaRBF.pdf)  
陪集零子式的试运行中，原证明用 2 步，匹配公式用 3 步，**无压缩力**。