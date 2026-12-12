# L20 · 伸缩相关的两类机制 — 全部为 [数值证据]

**内存**：全部经 `tools/run-limited.sh`。X=1.6·10⁷，FFT 2²⁵ 点，峰值约 1.4G，上限 3G。不要调大 X。
复现：
```
tools/run-limited.sh -m 2 python3 experiments/L20-law/primes_profile.py > experiments/L20-law/primes_profile.out
tools/run-limited.sh -m 3 python3 experiments/L20-law/gen3.py experiments/L20-law/data     # 约 40 秒
tools/run-limited.sh -m 2 python3 experiments/L20-law/analyze3.py > experiments/L20-law/analyze3.out
tools/run-limited.sh -m 3 python3 experiments/L20-law/gen4.py experiments/L20-law/data > experiments/L20-law/gen4.out
tools/run-limited.sh -m 2 python3 experiments/L20-law/control.py > experiments/L20-law/control.out
tools/run-limited.sh -m 2 python3 experiments/L20-law/rough_resid.py > experiments/L20-law/rough_resid.out   # 事后分析
```
读法与表格见 notes/51-dilation-law.md §2、§4。要点：
- 素数：f(k)≈−c·Λ(k)/√k，c·logN≈1.9–2.1；合数 |f|≤0.021；素数幂被高估 25–50%；1/c 对 logN 的斜率 0.21（预言 0.5）。
- μ、λ·χ₅：对角律的样本外预言对上（差 ≤0.02）。
- λ·1_{30-粗糙}、μ·1_{30-粗糙}：预言 0，实测 +0.13…+0.22，失败；z 有未扣除的正均值（0.28–0.32）。扣除拟合主项后仍有 +0.05…+0.17 的残余。
- 括号里的误差是刀切 1σ，单位 0.001。按 mod 30030 去类均值时每类只有 7–13 个样本，k=1 滞后 30030 的自相关 −0.06…−0.07 是这一步的偏差。
