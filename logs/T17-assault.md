选了 **E**。没有证出每个充分大的偶数都有一对非对角中心素数。六份引理已写全证明，按项目章程待独立审稿。[主报告与证明链](/root/ai-workspace/article/goldbach/notes/20-direct-assault.md)

**最远到达点**是一个逐点计数下界。对每个充分大的偶数 \(N\)，有 \(\gg \mathfrak S(N)N/\log^2 N\) 个不同的素数 \(p\in[N/3,N/2)\)，使 \(N-p=mq\)，其中 \(q\) 是大于 \(N^{3/5}\) 的素数，\(m\) 的每个素因子都大于 \(N^{10^{-10}}\)。即使删去所有 \(m\le N^{10^{-9}}\) 的项，同量级的下界仍然成立。[固定幂预筛引理](/root/ai-workspace/article/goldbach/proofs/T17-rough-large-factor.md)

**唯一卡点是 \(m=1\) 是否至少出现一次。** 报告式 \((*)\) 的右侧减左侧，精确等于所有中心左端素数对的 \(\log(N-p)\) 之和。因此，严格大于零与原缺口 E 逐点等价。Liouville 零配对模型仍能通过上述计数下界。有限恒等式已用两种枚举方式逐项核对，覆盖 \(8\) 至 \(4096\) 的全部 2045 个偶数。[卡点的完整陈述](/root/ai-workspace/article/goldbach/notes/20-direct-assault.md:34) · [零配对检验](/root/ai-workspace/article/goldbach/proofs/T17-deleted-columns.md) · [实验结果](/root/ai-workspace/article/goldbach/experiments/T17-assault/RESULTS.md)

对「卡点比原缺口严格更弱」的把握为 **0%**。