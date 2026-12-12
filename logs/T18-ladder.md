**交付乙。第一断点是第 2 步，引理 3.1 的第一次反射。** 单个缺色不足以使四次值的闭链成立。本轮没有证出 \(R_4\) 或其充分大版本。七份证明草稿均已标为待独立审稿。[完整报告](</root/ai-workspace/article/goldbach/notes/21-omega-ladder.md>)

取真实的 \(h=\Omega\bmod4\) 和 \(p=29\)。总和 \(58\) 确实缺 \((0,0)\)。但 \(28,12,8\) 同为颜色 \(3\)，它们在 \(29\) 的补数 \(1,17,21\) 却分别取色 \(0,1,2\)。闭链本身也有反例：取 \(n=10\)，精确的乘 \(3\) 对称性要求 \(h(3n-p)=h(n)+1=3\)，实际 \(3n-p=1\)，颜色为 \(0\)。这个反例保留了每个素数的真实取值。[反模型与生成公式](</root/ai-workspace/article/goldbach/proofs/T18-reflection.md>)

**恢复确定性有两个不同的门槛。** 对一个已缺对角格的输入行，还须排除两个伙伴色。若要恢复整条奇延拓闭链，并限定只在 \(2p\) 的非中心边加禁配、保留全部色差 \(2\) 的配对，则最少还须禁七种无序配对。放回其中任何一种，四条边就允许违反闭链等式的赋值。[最小性证明](</root/ai-workspace/article/goldbach/proofs/T18-patterns.md>)

缩放仍然成立，\(R_4\) 等价于只对 \(2\le\Omega(m)\le4\) 证明 \(1\in S_4(2m)\)。半区间延拓也原样成立。末步需要修正，因为 \(\chi^2(-1)=1\) 恒成立。对 \(p>5\) 可从 \((p-1)/4\) 取小素因子得到矛盾。对 \(p=5\)，半区间条件本身有解，须再用 \(\chi(3)=i\)。[缩放证明](</root/ai-workspace/article/goldbach/proofs/T18-scaling.md>) · [末步证明](</root/ai-workspace/article/goldbach/proofs/T18-quartic.md>)

在 \(p\le10^5\) 的 9592 个素数中，\(S_4(2p)\) 有 **9573** 个四色齐全，\(S_4(p)\) 有 **9545** 个四色齐全。三个素数基础命题已在此范围逐条检验，缩放留下的 **261** 个有限情形全部通过。[完整缺色表](</root/ai-workspace/article/goldbach/experiments/T18-ladder/RESULTS.md>) · [复算代码](</root/ai-workspace/article/goldbach/experiments/T18-ladder/check.py>)

一年内以此机制证出 \(R_4\) 的主观把握（允许补入针对真实 \(\Omega\) 的新反射引理）：**2%**。  
第一断点与缺口 E **不逐点等价**的把握：**100%**。例如 \(122=43+79\) 已满足 E，但 \(p=61\) 的单缺色闭链仍然失败。