# [B] V2 · 两端世界

[i] 认领：[B] V2，反射分块、全尺度 Selberg 方差与连续 Fourier 弧。

[d] A 成立。记 `ell=ln(N)`。对每个固定 `1<a<2`，`k=floor(ell^a)` 的窗口有世界。在真实带定理常数上留任意固定正裕量，`B2*(k) <= 2+O_裕量(sqrt(k)/ell)`。
[d] 把两端按到窗口中点的距离折叠。两种符号之间隔一整格空带，按块变换相位，每个完整词的两侧质量相等。词长参数 r 给出上限 `2+2/r`。固定 B 时，方差平方根相对真实带的增量为 `O_B(sqrt(k+ell)/ell)`。

[n] 同一份 `B=3` 权重的残差。V 取全部整数 h 的最大二次比值。F 为连续弧上界，向上取三位。

| N | k | 余类 | 区间 | 余类×任意区间 | V | 最坏 h | F ≤ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4096 | 23 | .945 | .968 | .992 | .570 | 34 | .071 |
| 16384 | 30 | .779 | .627 | .911 | .585 | 53 | .038 |
| 65536 | 36 | .598 | .558 | .770 | .555 | 65 | .025 |

[n] `B=4` 时 k* 所在的整数闭区间。左端有支撑，右端加一有排除证书。D 取整带余类、全部区间、V 和 F。

| 数据族 | 4096 | 16384 | 65536 |
|---|---:|---:|---:|
| 线性与 F | [23,59] | [94,160] | [209,422] |
| V，H₀=1 | [40,149] | [60,192] | [79,247] |
| D，H₀=1 | [23,59] | [60,160] | [79,247] |
| D，H₀=512 | [23,59] | [94,160] | [160,422] |
| D，H₀=2048 | [23,59] | [94,160] | [209,422] |

[d] 固定 B>2，方差和 Fourier 取足够大的固定定理形状常数。对 `1<=H₀<=N/2`，`k*(H₀) ≍ ell²+ell·sqrt(H₀)`。取 `H₀=ell^b` 得窗口幂 `max(2,1+b/2)`。
[d] 全域闭式为 `min(sqrt(N)·ell², ell²+ell·sqrt(N·H₀/(N−H₀+1)))` 的同阶量。末端分母数出带内可用的起点，第一项来自区间计数。
[n] 线性单位为 `sqrt(N)·ell/(8π)`，模数取到 `floor(sqrt(N)·ell)`。V、F 的有限基准常数均取 1。F 同查对数加权离散与积分主项，全体既约分数和实偏移。未加权版本另有质量上界。
[n] 47 份带权支撑，855 行。归档中的 `J_units[h-1]` 给出任意截断的方差。表中 `tau_star=[lo,hi]` 为全局包围，`dead` 行附单位容差排除式。[数据](/root/ai-workspace/article/goldbach/x/rev/gen/V2/surface.jsonl) · [价格与乘子](/root/ai-workspace/article/goldbach/x/rev/gen/V2/price.json) · [构造与推导](/root/ai-workspace/article/goldbach/x/rev/gen/V2/law.json)
[n] 全部支撑的窗口内有序配对总数为 0。复核峰值 RSS 为 151932 KiB。4096 档主世界逐 h 直接求和与 FFT 的最大单位差为 4.4×10⁻¹⁴。

```bash
/root/ai-workspace/article/goldbach/tools/run-limited.sh -m 2 python3 /root/ai-workspace/article/goldbach/x/rev/gen/V2/run.py build
/root/ai-workspace/article/goldbach/tools/run-limited.sh -m 2 python3 /root/ai-workspace/article/goldbach/x/rev/gen/V2/run.py verify
```

[i] 下一步固定 `B=2, k=floor(ell^(3/2))`，求联合约束的容量下界。
