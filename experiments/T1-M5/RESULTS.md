# T1–M5 数值结果

**[启发]** 八个预先选定的 $N=2p$，实测 $Z_{\rm off}$ 从 $0.008144723$ 到 $0.012159447$。保留有限导子修正后，实测减 Hardy–Littlewood 预测介于 $-0.002412416$ 与 $+0.001601992$。模 $2p$ 的非主振幅逐个补回平凡零点和缺失 Euler 因子后才作奇偶差。[逐模表与算法说明](../../proofs/M5-offdiagonal.md) · [全精度数据](results.csv)

**[启发]** 从 E3 的三个特征、双侧高度 $360$ 的零点复算，对角公式减截断和为 $4.91$–$4.96$ 个 $10^{-11}$。直接列举包括 $p+p$ 在内的真素数对也通过了有限门槛校验。[零点核对](zero_check.csv)

在项目根目录运行下列命令可重建两张 CSV。[计算脚本](offdiagonal.py)

~~~bash
OPENBLAS_NUM_THREADS=1 python -B experiments/T1-M5/offdiagonal.py
~~~
