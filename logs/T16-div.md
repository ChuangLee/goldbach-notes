已按 B1–B7 逐项检查 30 个候选，保留三条路线，依次为素数间隙制表、十六进制反例传播、双禁类最长覆盖段；两年内沿各路线完成证明的主观概率分别为 0.05%、0.02%、0.005%。[主报告与排序](/root/ai-workspace/article/goldbach/notes/19-divergent.md)

指挥者的覆盖断言经端点修正后与反例等价，但当前缀模数超过 \(N/2\)，每条非空纤维只剩一个真素数，畸变法无法在纤维内重新分配质量，GRH 的单列估计也无法保证漏点。[覆盖审计](/root/ai-workspace/article/goldbach/proofs/T16-cover.md)

首选路线在 GRH 下得到一条制表引理，用 \(O(\log^2 g)\) 个位移即可覆盖长度 \(g\) 的间隙中全部奇偏移，并让另一端避开小素因子。[引理草稿](/root/ai-workspace/article/goldbach/proofs/T16-gap-templates.md)  
实测的 17,959 个真实素数间隙都找到了两端为素的表，每张最多用五个位移。[可复现实验](/root/ai-workspace/article/goldbach/experiments/T16-div/RESULTS.md)

五份推导均为未经独立审稿的草稿，从避开小因子到每个真实间隙都取得真素端点，仍是未证的一步。