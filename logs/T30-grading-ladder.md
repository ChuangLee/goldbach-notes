**[猜想] \(E_3\) 有限仍未证明。断点在第 (ii) 步。** 伸缩约化可以改写后保留。只要得到精确乘法律，后面的特征刚性和小素数矛盾都能完成。[完整报告](</root/ai-workspace/article/goldbach/notes/43-grading-ladder.md>)

**[本工程已证，证明在 proofs/]** 设素数 \(p>18\) 缺同色对 \(r\in\{0,1,2\}\)，将 \(f(n)=\omega^{\Omega(n)}\) 从下半区间偶延拓为 \(F_p\)。取 \(x=(p-3^r)/2\)，便有
\[
F_p(2x)=f(3^r)\ne f(p-3^r)=\omega F_p(x).
\]
这给出了倍乘律失效的具体位置。二色原稿能从两次反射排除推出精确倍乘，三色时第一次排除后还剩两种取值。报告写出了两个带完整量词的缺口：只检查素数的充分条件 H，以及在有限核对下与 \(E_3\) 有限等价的 H′。[约化、反例与量词](</root/ai-workspace/article/goldbach/proofs/T30-prime-reduction.md>)

**[数值证据]** \(N\le10^9\) 的三色例外为偶数 \(2\) 和奇数 \(3,11,17\)。和数直接枚举到 \(10^8\)，再逐个检查到 \(10^9\) 的素数。每个 \(101<p\le10^9\) 都出现三种同色对，所以这一区间内 H 的前件发生了 **零次**。\(2\le m\le20\) 的分奇偶统计已完成，原窗口内用两种独立整数算法交叉核对。[实验与复算代码](</root/ai-workspace/article/goldbach/experiments/T30-grading-ladder/RESULTS.md>)

**[本工程已证，证明在 proofs/]** 对所有充分大的 \(m\)，存在奇数例外 \(N\gg 2^m m/\log^2(2m)\)。真实 \(N_0(m)\) 的增长率仍未定。P3 已推广到整系数多项式；四平方、二平方和二色偶数约化三项试运行分别为 **3 比 3、3 比 3、4 比 4**，均与原证明同长。[阶梯下界](</root/ai-workspace/article/goldbach/proofs/T30-threshold.md>) · [P1–P4 与试运行](</root/ai-workspace/article/goldbach/proofs/T30-audit-and-trials.md>)