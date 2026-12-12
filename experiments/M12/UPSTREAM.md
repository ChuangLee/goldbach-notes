# M12 · goldbach-proofs · 2026-12-12T11:13:06Z

[18 次提交](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/b407742ccdd5f0f4ea0764259069d756c6a34f66...109c910b65f547c4857c590b465e10323573bd64)新增 231 个文件。Goldbach 目录 134 个，按命题分为三次 Frobenius 迹 111 个和二次整数环三元表示 23 个。其余分属 Erdős、LonelyRunner、Tfc。主干 ROADMAP、gaps、checkpoint 和已收录输入均未改。

[引用] [Conjectures.Goldbach.CubicFrobeniusTraceUniformAdditiveSaving](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/109c910b65f547c4857c590b465e10323573bd64/lean/Conjectures/Goldbach/CubicFrobeniusTraceUniformAdditiveSaving.lean)。对素数 p>3 且 p≡1 mod 3，若存在自然数 u<p 满足 u³≡2 mod p，置 D(p)=−2 log p/3，否则置 D(p)=log p/3。其余自然数上的 D 为 0。存在实数 C>0、0<η<1 与自然数 X₀≥4，使所有自然数 X≥X₀ 和所有实数 a 满足 |Σ_{p≤X} D(p) exp(2πiap)|≤C X^(1−η)。

[引用] [Conjectures.Goldbach.Zsqrt2TotallyPositiveTernaryV2](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/109c910b65f547c4857c590b465e10323573bd64/lean/Conjectures/Goldbach/Zsqrt2TotallyPositiveTernaryV2.lean)。存在自然数 N，对所有 z∈ℤ[√2]，若实部和范数均为正、范数至少 N、√2 不整除 z，则 z=p+q+r，其中 p、q、r 均为该环中实部和范数为正的素元。

[方法] [典型反射消去拆分](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/813858e94c6aaee3f1dd5866bd0e6b7bf6fad07b/research/notes/goldbach-chowla-typical-split.md) 在全部受测小素数落进光滑部时，把例外掩码固定在光滑部，其余变量另行分组。[M12](RESULTS.md) 把最小因子是否落入指定集合当成可变的一位，保留五个旧端口的输出位置。对照组在各 Ω 层内置换这一位，保持每层的样本数和系数分布。若收益只来自切分比例，置换后应保持同样的排除力。3 整除 N 时这位在合数端几乎恒定，单独记录。
