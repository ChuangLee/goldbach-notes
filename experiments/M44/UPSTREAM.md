# M44 · goldbach-proofs · 2026-12-13T05:16:29Z

[main 从 3735782 到 85a9a29](https://github.com/CGandGameEngineLearner/goldbach-proofs/compare/37357826428112bc688e649672fd99a3bcadc00e...85a9a29b827fab41f285e9dacaee17dd3fe9356a)，4 次提交，新增 78 份 Lean 文件，Goldbach 77、Vizing 1。统计为零的 28 项补读 27 份模块文件头和一份顶层文件。两条顶层命题的 ID、行号、blob 和版本进[账本](../../x/goldbach-proofs.json)。ROADMAP、gaps、checkpoint 和既有引用路径不变。

## [引用] 两个正指数

[LinnikDoublePowerTwoThirdsSupport](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/85a9a29b827fab41f285e9dacaee17dd3fe9356a/lean/Conjectures/Goldbach/LinnikDoublePowerTwoThirdsSupport.lean#L15-L21)。存在自然数 T，对每个偶数 N≥T，在 0 与 N 之间的奇自然数中，至少三分之二可以写为 p+2^(a+1)+2^(b+1)，其中 p 为素数，a、b 为自然数，可相等。

[分支 L-goldbach-binary-shift-shared-exponent](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5be7420f56e9662b1a3ed38978eac6f57e361d40/research/change-sets/sparse-binary-shifts.json)（2026-11-25T12:40:21Z）提出共享指数猜想。存在 N，对每个偶数 n≥N，存在自然数 e≥2 满足 (2^e)²≤n，使 n−2^e 与 n+2−2^e 均有两素数表示。

## [灵感] 从一片支撑换成只能用三枚指数的机器

[实验](RESULTS.md) 取双幂形状，允许重复指数。把共享限制加到整组测试上，用同一组三个指数筛过每一个目标。只保留两端每种选择都能覆盖的目标，接下来专门读混合三元组的缺口。4096 是有限实验窗口，两端筛出的 186 个奇数是多次取交的结果。只用八枚指数时编译器找不到所需双操作，十枚时找到。向素数支撑增添 501 或 69，选出的三个目标全部稳定端点的表示逐项保留，机器却能分别关掉两个操作。
