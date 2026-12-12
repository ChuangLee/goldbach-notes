# M04 · [B] · 跟踪 goldbach-proofs

[跟踪基准与输入版本](../../x/goldbach-proofs.json) · [平台路线](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5e4ba051a2c84b5170d8bc807e45a832722a23be/research/ROADMAP.md)

**[推过]** 直接引用 [RoughFifthBridge](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5e4ba051a2c84b5170d8bc807e45a832722a23be/lean/Conjectures/Goldbach/RoughFifthBridge.lean#L46)。取素数 p，N/3 < p < 2N/3，m=N−p>1，且 m 的最小素因子的五次方大于 N。记样本数 M、Liouville 和 L、三级计数 C₃、m 为素数的计数 P。原式给出 P=(M−L)/2−C₃。

保留中心窗，将五次方改成六次方，再移去最小素因子筛。五次方保证 Ω(m)≤4，因此三级计数正好覆盖奇合数层。更宽支撑上改用 [M02](../M02/RESULTS.md) 的 b(m)，读所有至少三级的奇数层。新读法是 P=(M−L)/2−Σb(m)，对每个样本单独求和。

**[数值]** 4≤N≤8192 的 4095 个偶数。下表前两列计与直接计数不一致的目标数。最后两列使用上游 [单侧判据](https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/5e4ba051a2c84b5170d8bc807e45a832722a23be/research/checkpoint/LiouvillePrimeExtraction.lean#L24-L66)，固定 t=1/2、单位权、E=S(t)，统计触发次数。两道门分别要求 S<−M/8 和 S<C₂/4−Σb(m)/8。各量均来自同一支撑。

|筛选|减 C₃|减 Σb|中心窗 P>0|总量门|分层门|
|---|---:|---:|---:|---:|---:|
|五次方|0|0|4093|2105|4093|
|六次方|661|0|4093|1074|4093|
|无最小素因子筛|2756|0|4093|400|4093|

第一次分歧在 370=127+243，243=3⁵。六次方允许该样本进入；只减三级时从 8 多算到 9。移去筛后总量门的触发数从 2105 降到 400，分层门保留了 4093。分层门当前使用实测的 S(t)，下一实验可把 S(t) 换成有噪声的上界，搜索仍能区分两个世界的最小观测集。

[重放程序](run.py) · [机器结果](transfer.json)。B 机运行 `python3 experiments/M04/run.py`，A 机在同一命令前加 `tools/run-limited.sh`。
