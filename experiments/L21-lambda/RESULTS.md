# L21 · Λ 权重的哥德巴赫偏差：方差与伸缩协方差 — 全部为 [数值证据]
**内存**：全部经 `tools/run-limited.sh`。X=1.6·10⁷，FFT 2²⁵ 点 float64，峰值约 1.1G，上限 3G。不要调大 X（2²⁷ 点会超 3G）。
```
tools/run-limited.sh -m 3 python3 experiments/L21-lambda/gen.py                                   # 13 秒，写 data/y.npy、S.npy
tools/run-limited.sh -m 2 python3 experiments/L21-lambda/an1.py > experiments/L21-lambda/an1.out   # 方差、协方差、分层（用于读出公式）
tools/run-limited.sh -m 2 python3 experiments/L21-lambda/an2.py > experiments/L21-lambda/an2.out   # 样本外检验（公式写在文件头）
```
y(N)=(G(N)−𝔖(N)N)/√(𝔖(N)N)，G=Σ Λ(a)Λ(N−a)，N 偶。括号内为 20 块刀切 1σ。
- Var y≈(log N−5.1)²+1：6 个新窗口差 ≤1.4%。分层不平：3|N 低 6%，210|N 低 17%。
- Cov(y(N),y(kN))≈−2Λ(k)/√k·√(𝔖(N)/𝔖(kN))·(log N−5.1)：k≤13 的素数差 ≤5%；k=17–31 低 6–12%；k=53–127 低 10–30%；素数幂低 10–75%；合数 +0.7…+1.5（不随 N 增长）。
读法见 notes/53-dilation-explicit.md。
