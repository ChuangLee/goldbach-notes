**最少需要 1 个非 I 型特征和，2 个就达到全库峰值。** 在 \([65536,262144]\) 的全部 98,305 个偶数上，按原始特征分别计单侧相对误差，最优半径如下。正性取 \(\delta<\delta^*\)。

| 可用非 I 型和数 | 达到最优的特征 | 全窗 \(\delta^*\) |
|---|---|---:|
| 0 | 仅 I 型 | 0 |
| 1 | \(u=3\) 的粗支撑 \(\lambda\) 和 | \(1423/665=2.13985\) |
| ≥2 | \(u=4\) 的粗支撑 \(\lambda\) 和与三因子层 \(C_3\) | \(521/144=3.61806\) |

两条正值证书均取 \(\theta=0.5\)。四次根证书的最小归一化裕度为 \(87/890\)。在误差瓶颈 \(N=81106\)，158 个合数权重点给出完全相同的有理上界。同一误差口径下，OL、RLd、LAY 的面板半径分别为 1.0000、2.4604、0.8272。[对偶证书](/root/ai-workspace/article/goldbach/x/rev/gen/V1/dual-witnesses.json)

[d] 固定窗口选出的系数，\(u=3,4,5\) 的 Buchstab 极限半径依次为 **1、0、0.99693**。四次根的有限窗口峰值在极限模型中失去正裕度。

746 个 LP 格子、11 个节点和五世界谓词均已复核。506 格的可达值与自由除数系数上界在 \(10^{-6}\) 内闭合，其余格保留区间。[前沿](/root/ai-workspace/article/goldbach/x/rev/gen/V1/frontier.json) · [开叶](/root/ai-workspace/article/goldbach/x/rev/gen/V1/leaves.jsonl) · [复现入口](/root/ai-workspace/article/goldbach/x/rev/gen/V1/run.py) · [回执](/root/ai-workspace/article/goldbach/x/rev/gen/V1/logs/V1-minorant-lp.md)

本地 Git reflog 显示，并行的 `[A]` 已将当时的 V1 版本随提交 `f7b5d5b` 推送到 `origin/main`。