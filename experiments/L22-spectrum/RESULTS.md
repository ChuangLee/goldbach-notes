# L22 · 伸缩谱在五个加法/格点问题上的预言与实测 — 全部为 [数值证据]
**内存**：全部经 `tools/run-limited.sh`。lattice/r2：M=6.4·10⁷，C 程序，峰值约 0.8G。psi.py 峰值约 1.2G。twin.py：FFT 2²⁴ 点，峰值 <0.7G。不要调大 M。
预言写在 PREDICTIONS.txt（先于运行）。**PREDICTIONS.txt 里除数问题 k=8、9、16 的手算数字有算错（0.5124/0.4668/0.3652），公式本身给 0.5114/0.4531/0.3638，以公式为准。**
```
gcc -O2 -o lattice lattice.c -lm; gcc -O2 -o r2 r2.c -lm          # 在 experiments/L22-spectrum/ 下
tools/run-limited.sh -m 3 sh -c 'cd experiments/L22-spectrum && ./lattice'      # 写 data/D.f32、P.f32（各 256MB）
tools/run-limited.sh -m 2 python3 experiments/L22-spectrum/lat.py  > lat.out     # 除数、圆内格点
tools/run-limited.sh -m 2 python3 experiments/L22-spectrum/lat2.py > lat2.out    # 除数问题的窗口趋势
tools/run-limited.sh -m 2 sh -c 'cd experiments/L22-spectrum && ./r2' > r2.out   # r_2 逐点
tools/run-limited.sh -m 3 python3 experiments/L22-spectrum/psi.py  > psi.out     # psi（RH 下闭式）
tools/run-limited.sh -m 3 python3 experiments/L22-spectrum/twin.py > twin.out    # 孪生型，h->kh
```
| 问题 | 预言 | 实测 | 结论 |
|---|---|---|---|
| 圆内格点 P(x)/x^{1/4}，x∈[1,4]·10⁶，k≤16 | k^{-3/4}·局部因子；p≡3 (4) 奇次幂为 0 | 14 个 k 全部差 ≤0.003（如 5：.5468 对 .5490；3、7、11、15：|f|<.001） | **对上** |
| 除数问题 Δ(x)/x^{1/4}，同窗 | k^{-3/4}Π(1+j(1−x_p)/(1+x_p)) | 系统性偏低 2–10%（2：.8645 对 .8786；13：.2588 对 .2860）；方差 .906 对极限 .981；窗口上移单调逼近（[1,2]·10⁷：f(2)=.8709，f(3)=.7233，var=.941） | **形状对上，有限 x 修正未预言**（与已知的 X log³X 低阶项同向，未算） |
| r(N)=r₂/4 逐点，原始矩之比 | 2p/(p+1)（p≡1）；0（p≡3）；1（2、9） | 5：1.695 对 1.667；13：1.879 对 1.857；25：2.390 对 2.333；65：3.184 对 3.095；3、7、11、15：精确 0；2、9：精确 1；Hecke 恒等式逐位相等 | **对上**（1/log X 收敛） |
| ψ：E(u)=e^{-u/2}(ψ(e^u)−e^u)，Hann 窗 | F(k)/F(1) 闭式 | 16 个 k 差 ≤0.008（2：−.368 对 −.375；6：+.290 对 +.291；9：+.024 对 +.029）；方差 .04600 对 .04619 | **对上** |
| 孪生型 T_x(h)，h→kh，x=3.5–8·10⁶ | Cov=−2Λ(k)/k·loc·(L−5.1)；方差与哥德巴赫同阶 | 素数为负、合数 6、15 与素数幂 4、9 近 0：对；Cov·k/Λ(k) 大致平（−9…−3），Cov·√k/Λ(k) 从 −6.5 降到 −0.6：**指数 1 而非 1/2**；**幅度只有预言的 0.15–0.45**；方差 51（哥德巴赫同高度约 113） | **符号、只在素数、指数对上；幅度与方差没对上**（事后解释：缺 a↔b 对称，线性与二次部分各减半——未验证；减半后比值 0.3–0.9） |
