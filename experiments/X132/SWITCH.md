# 在同一时刻切换一次外势

[B] X132 · 推过。接[平直环面](WAVE.md)和 [X131 的两次相位实验](../X131/outside/WAVE.md)。这一题把两套制备条件改为一份外势方案。用左右两段的密度期望值，需要能在切换前后取样。

## 一条可直接读入的公式

每个坐标长 \(2\pi\)，\(\hbar=m=1\)。在时刻 \(0\) 给光滑的背景势加上
\[
                        \alpha\sum_j\cos x_j,\quad \alpha\ne0,
\]
并保持这个增量。波函数连续，外势有有限跳跃。令 \(S_j(t)=\int\sin x_j\,\rho(t,x)\,dx\)，\(S_{2j}(t)=\int\sin(2x_j)\rho(t,x)\,dx\)，记 \([D]=D(0+)-D(0-)\)。则切换时每一维的总动量为
\[
             \boxed{\quad P_j=S_{2j}'(0)-[S_j''']/\alpha .\quad}     \tag{1}
\]
读一个粒子的 \(\rho(0),\dot\rho(0)\) 和这 \(d\) 个跳跃。只要这一帧处处为正，就唯一确定原来的纯态至全局相位。式 (1) 本身容许零、混态和多个粒子。多粒子时把扰动给每个粒子，期望对全部粒子求和，输出是该方向的总动量。恢复整个态的说法限于单粒子正密度纯态。

## 为什么第三阶露出了方向

先对一个坐标写 \(J_j=\operatorname{Im}\bar\psi\partial_j\psi\)，\(\Phi=\sum_j\cos x_j\)。两侧 \(\dot\rho=-\operatorname{div}J\) 相同。用
\[
 \ddot\rho=\partial_i\partial_l
  \big(\operatorname{Re}(\partial_i\bar\psi\,\partial_l\psi)
       -\tfrac14\partial_i\partial_l\rho\big)
        +\operatorname{div}(\rho\nabla V)
\]
避免在零点除以密度。因 \([\partial_t\psi]=-i\alpha\Phi\psi\)，应力第一项的时间导数跳跃为
\(-\alpha(J_i\partial_l\Phi+J_l\partial_i\Phi)\)。于是
\[
 \begin{split}
 [\ddot\rho]/\alpha&=\operatorname{div}(\rho\nabla\Phi),\\
 [\dddot\rho]/\alpha
   &=-2\partial_i\partial_l(J_i\partial_l\Phi)
                       +\operatorname{div}(\dot\rho\nabla\Phi).
 \end{split}
\]
两侧背景势和它的时间导数都相同。第二行对 \(\sin x_j\) 积分得
\[
        [S_j''']/\alpha=-2\int J_j\sin^2 x_j
                    +\tfrac12 S_{2j}'=-P_j+S_{2j}' .
\]
最后一步用 \(S_{2j}'=2\int J_j\cos(2x_j)\)。在全配置空间对每个坐标做同一运算，再积分其他变量，便得多体公式。线性叠加密度算子即可得混态公式，均假定相应期望及两侧导数存在。

## 方向足够时为何能恢复波

同一帧与同一 \(\dot\rho\) 的候选速度差为 \(Z=z+\nabla\chi\)，且 \(\operatorname{div}(\rho Z)=0\)。只差 \(z\) 这一组整数。若总动量也相同，
\[
                \int\rho|Z|^2=z\cdot\int\rho Z=0 .
\]
因而速度相同，波只差常相位。实际可先用 [WAVE (4)](WAVE.md) 计算 \(b,W\)，再解
\[
            \left(\int\rho W\right) k=P-\int\rho b .
\]
左侧矩阵对称正定，双线性型正是 \(\int\rho(Wz_1)\cdot(Wz_2)\)。对照取均匀平面波。背景势为零时，任意整数动量给出相同的切换前影片。切换后一阶与二阶的初瞬读数仍完全相同，第三阶给回全部整数动量。

## 连跳跃都可省掉的一种量词

[推过] **先固定 \(\rho,\dot\rho\)**，势在一整段时间内取已知背景加 \(\alpha\Phi\)。任取两个与这一帧、一阶数据相合的初态。它们是固定的，与 \(\alpha\) 无关。各自的三阶正弦投影关于 \(\alpha\) 为仿射函数，斜率即上面的跳跃除 \(\alpha\)。两初态若不同，必有一维斜率不同，因此至多在一个 \(\alpha\) 上所有三阶投影相同。整数绕数可数。对这份初始数据，除可数个强度，**同一个**强度同时分开所有绕数。这里的例外集合依赖给定的前两项。式 (1) 的左右取差省去了挑选强度的步骤。

## 比较

[X131 式 (3)](../X131/outside/WAVE.md) 先在两套输入上施加相反相位，读二阶导数。这里在同一套演化的两侧取差，跳跃的外力要多积一次才作用到相位上。两者都可由短时对易关系得到。只知道固定时间步长的一列照片时，上述导数并未给出。实际反演的稳定性另取决于取样误差、\(\alpha\) 和加权矩阵的最小特征值。
