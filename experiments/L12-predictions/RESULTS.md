# L12-predictions · 第 12 轮预言的数值检验（全部 [数值证据]）

运行：`python3 valued_up.py`；`python3 tropical_bound.py`；`gp -q poly_phase.gp < /dev/null`；`gp -q norm_units.gp < /dev/null`；`gp -q leja_svd.gp < /dev/null`。输出存 *.out（valued_up 的输出抄在下面）。命题陈述见 notes/36-translation-predictions.md。

## P1 赋值不确定性原理（valued_up.py）
p=5: 250 对穷举，失败 0；p=7: 3430 对穷举，失败 0；p=11: 1500 对抽样，失败 0；p=13: 720 对抽样，失败 0。
随机本原 f（p=5,7,11,13 各 3000 个）：违反 [n0<=k-1 且 #{v>n0}<=n0] 的 0 个。赋值精度截断在 p-1。

## P2 奇异值与判别式阶梯（leja_svd.out）
rho_j = sigma_j*H_{j-1}/H_j 的 min/max：k=3: 0.289/3.00；k=4: 0.128/4.00；k=5: 0.084/4.99；k=6: 0.042/5.98。最大 log10 条件数 10.4。

## P3 多项式相位（tropical_bound.py, poly_phase.out）
v<T_k 的次数：0（全部 6 组）。详见 poly_phase.out。零子式未逐个解释。

## P4 范数（norm_units.out）
赋值恒为 C(k,2)。猜测「n=1 当且仅当一侧等差」被证伪：p=11，k=4 有 288 个非等差的 n=1（例 R={0,1,2,4}，S={0,1,3,4}）。「等差 ⇒ n=1」无反例。
注：norm_units.gp 的规模在重跑时缩为 run(7,5); run(11,4); run(13,3)。
