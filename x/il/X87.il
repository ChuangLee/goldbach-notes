> X87 : 两端短除数在同一行至多取三项，整系数恢复两端所有短素因子集合的联合分布。窄窗可恢复全部短标签的联合分布 | fact:X87-joint.inverse | src:experiments/X87/RESULTS.md
~ X87 : 174030 的四对四，同一二阶表和左右完整边际，双素为零对一。8394750 的九对九，两端平方自由，双素为零对二 | fact:X87-joint.cube | src:experiments/X87/checks.json
~ X87 : 指定 72000 行窗口的二阶盲区投到双素数与三标签总量后只剩 (-2,3) 的整数倍，汇总量覆盖 10877 行 | fact:X87-joint.pooled | src:experiments/X87/check.py
> X87 : 合数在尺度 8 到 64 的增幅至少三倍，素数保持一。硬半长门单列模二可识素，因此逐行控制已给出目标 | fact:X87-joint.scale | src:experiments/X87/SCALES.md
~ X87 : 两个窗口 T8 与 T64 左界各为 181.890874 与 6984.621305。删净双素后各降至负值 | fact:X87-joint.cost | src:experiments/X87/scales.json
