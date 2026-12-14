# X32 · 让旧任务决定下一次观测

[推过] [结构、边界与公式](../../x/kg/research-X32.md)。三态的必问点给出固定缓存中的最少读取键。真实和合成标签分开。

[数值] [旧题训练](model.json) → [首次迁移](trial.json) → [修正计划](repair-plan.json) → [静态顺序](static.json) → [新样本](holdout.json)。[两种接口的证书大小](binary.json)和[进程计时](cpu.json)分列。旧题的 M65 标签来自已验的反链，记录模拟查询次数。动态与静态策略只看已取得的回答。完整表由另一个整数分配算法审核。每批 16 个实测和 16 个错位，各 512 个点。

仓库根目录运行以下命令。NumPy 实验可用 PYTHON 指定解释器，Mac 同时尝试本机 py312。Linux 数值入口用 `tools/run-limited.sh sh experiments/X32/replay.sh`。

~~~sh
sh experiments/X32/replay.sh
python3 x/kg frontier experiments/X32/example.json --next
python3 x/kg state query-order
python3 x/il/il.py judge X32
~~~

脚本按原件核对，另加 `--timing` 重新测量时间并打印。历史计时保留。各算例的 tape 由外层 axes 和 policy 解码。trial 记录 product，holdout 记录静态次序，具体成本在各行的 selected 或 costs。换新参数前另存计划和结果文件。提问策略以 [frontier.py](../../x/kg/frontier.py) 为准。

[灵感] [下一步](../../x/il/X32.il)把几个模数合并到更大的一份底表，计入这份底表的建造和汇总费用。
