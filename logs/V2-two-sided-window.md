[d] **选 A。对每个固定的 \(1<a<2\)，窗口 \(k=\lfloor(\log N)^a\rfloor\) 都有两端世界。** 在真实素数带的方差和 Fourier 定理常数上留任意固定正裕量，构造给出
\[
B_2^*(k)\le 2+O_{\text{裕量}}\!\left(\frac{\sqrt{k}}{\log N}\right).
\]
构造把两端按到窗口中点的距离折叠，用空格隔开相反符号，使整个窗口的配对和同时为零。[构造与推导](/root/ai-workspace/article/goldbach/x/rev/gen/V2/law.json)

[n] 三个规模均取 \(B=3\)、\(a=3/2\)。线性残差包含每个余类与任意子区间的交集，方差遍历全部整数 \(h\)，Fourier 上界覆盖连续频率。方差和 Fourier 的有限基准常数均取 1。

| \(N\) | \(k\) | 最大线性残差 | 最大方差残差 | 最坏 \(h\) | Fourier 上界 |
|---:|---:|---:|---:|---:|---:|
| 4096 | 23 | 0.992 | 0.570 | 34 | 0.071 |
| 16384 | 30 | 0.911 | 0.585 | 53 | 0.038 |
| 65536 | 36 | 0.770 | 0.555 | 65 | 0.025 |

[d] **截去 \(h<H_0\) 后**，固定 \(B>2\)，取足够大的固定定理常数。记 \(\ell=\log N\)。当 \(H_0\le N/2\) 时，
\[
k^*(H_0)\asymp \ell^2+\ell\sqrt{H_0}.
\]
所以 \(H_0=\ell^b\) 对应窗口幂 \(\max(2,1+b/2)\)。覆盖到 \(H_0=N\) 的全域式为
\[
k^*(H_0)\asymp
\min\!\left\{\sqrt N\,\ell^2,\ \ell^2+\ell\sqrt{\frac{NH_0}{N-H_0+1}}\right\}.
\]
[价格表与有限排除证书](/root/ai-workspace/article/goldbach/x/rev/gen/V2/price.json)

[n] 复核通过 **47 份带权支撑、855 行残差**，窗口内有序配对总数为 **0**。在 \(B=4,H_0=1\) 的原数据族下，三个规模的 \(k^*\) 分别夹在 **[23,59]、[60,160]、[79,247]**。[复现入口](/root/ai-workspace/article/goldbach/x/rev/gen/V2/run.py) · [完整数据](/root/ai-workspace/article/goldbach/x/rev/gen/V2/surface.jsonl) · [37 行回执](/root/ai-workspace/article/goldbach/x/rev/gen/V2/logs/V2-two-sided-window.md)

本会话未提交或推送。本地 `origin/main` 显示，并行的 [A] 提交 `9858025` 已收录五份 V2 中间文件。