# 三维定向环面，关掉外势，仍恰好是一条佩尔曲线

[B] X132 · 推过。接[无外势的曲面](rival/FREE.md)。前面的商空间用一次反射杀掉最后的旋转。这里固定标准的三维环面，不取商。度量可以任意接近平直，连续等距变换全部消失。整个自由演化中，给定同一正密度，所有绕数恰为
\[
                       (m,n,0),\qquad m^2-Dn^2=N .
\]
取 \(D=2,N=1\) 即有无穷多个不同能级，每条直线上至多两支。取 \(D=1\)、\(N\) 为奇正数，恰有 \(2\tau(N)\) 支。下面 \(D>0,N\in\mathbb Z\) 各自固定，小量可依赖它们。

## 令同一个未知量兼管密度与体积

坐标 \(x,y,z\) 周期 \(2\pi\)。记
\[
 s=D+1,\quad A=\cos y+\cos z,\quad B=\cos x,\quad
 a=1+\epsilon A,\quad b=1+\epsilon B,\quad S=Da+b.
\]
取正函数 \(v\)，定义
\[
  g=\operatorname{diag}(S/a,S/b,abv^4),\qquad
  \rho=v^{-2}.
\]
\(\rho\) 最后统一除以总质量。未归一化的 \(\rho\sqrt{\det g}=S\)。因而 \(dx,dy\) 两个闭形式都是加权无散度的，且 \(Dg^{xx}+g^{yy}=1\)。

让 \(v\) 满足
\[
  {\Delta_g (v^{-1})\over v^{-1}}=C+N a/S .
\]
写开只需
\[
 a v_{xx}+b v_{yy}+\partial_z\left({S\over abv^4}v_z\right)
                    +(CS+Na)v=0,\qquad \operatorname{avg}v=1 .       \tag{1}
\]
在 \(\epsilon=0,v=1,C=-N/s\)，对未知量 \((v,C)\) 的线性化是
\[
 (w,c)\longmapsto
 (w_{xx}+w_{yy}+s w_{zz}+sc,\operatorname{avg}w).
\]
这是从 \(C^{2,\alpha}\times\mathbb R\) 到 \(C^{0,\alpha}\times\mathbb R\) 的同构，\(0<\alpha<1\)。常数由平均项处理，零均值部分用环面上常系数椭圆逆。隐函数定理给出唯一邻近解，椭圆正则性给出光滑性。对任意预先指定的有限阶可取相应高阶空间用同一定理，局部唯一性使之吻合。故 \(\epsilon\to0\) 时度量在 \(C^\infty\) 中趋向平直度量 \(\operatorname{diag}(s,s,1)\)。三次独立坐标反射都保持 \(v\)。一阶展开为
\[
  v=1+\epsilon w+O(\epsilon^2),\qquad
  w={N\over s}\left(\cos y-\cos x+{1\over s}\cos z\right).
\]
这是因为 (1) 的一阶外加项为 \(N(A-B)/s\)，平均为零。

## 第三圈一支也不能多给

由[初态计数](WAVE.md)，同密度影片的相位速度必为
\[
                    m\,dx+n\,dy+l\zeta,\qquad \zeta=dz+d\chi ,
\]
其中 \(\chi\) 周期零平均，\(\zeta\) 为第三个加权调和代表，三绕数均为整数。反射 \(z\mapsto-z\) 时 \(\zeta\) 变号，\(dx,dy\) 不变。归一化密度不变。能量式的偶部要求
\[
        (m^2-Dn^2-N)\,g^{xx}+l^2|\zeta|^2_g\quad\text{为空间常数}.  \tag{2}
\]
写 \(\chi=\epsilon\chi_1+O(\epsilon^2)\)，其存在性仍用零平均椭圆逆。由
\[
 g^{xx}=\tfrac1s+\epsilon(A-B)/s^2+O(\epsilon^2),
\qquad
 |\zeta|^2_g=1+\epsilon(-A-B-4w+2\partial_z\chi_1)+O(\epsilon^2)
\]
取纯 \(\cos x,\cos y\) 两个系数。最后的 \(z\) 导数对它们都无贡献。两列的一阶系数是
\[
       (-1,1)^{\mathsf T}/s^2,\qquad
       (-1+4N/s,-1-4N/s)^{\mathsf T}.
\]
行列式 \(2/s^2\ne0\)。充分小的非零 \(\epsilon\) 下，(2) 两个系数都得为零。反向代入便得到全部波
\[
      \psi=\|\!v^{-1}\!\|_{L^2(g)}^{-1}
             v^{-1}\exp\left(i(mx+ny)-i(n^2-C)t/2\right).
\]

## 排除一切连续等距变换

若有 \(\epsilon_j\to0\) 的非零扰动仍有 Killing 场，将这些场用标准坐标的 \(L^2\) 归一。Killing 方程取一次散度得到椭圆方程 \(\nabla^*\nabla X=\operatorname{Ric}(X)\)。一致椭圆估计给出子列在 \(C^1\) 收敛，极限为平直环面上的非零常向量 \(u\)。

看 \((\mathcal L_X g)_{yy}=X(g_{yy})+2g_{yy}\partial_yX^y=0\) 在纯 \(\sin x\) 上的投影。把常数 \(s\) 从第二项的 \(g_{yy}\) 中扣掉不改投影。除以 \(\epsilon_j\) 取极限，第二项因 \(\partial_yX^y\to0\) 消失。第一项因 \(g_{yy}=s+\epsilon D(A-B)+O(\epsilon^2)\) 给 \(D u^x=0\)。同看 \(xx\) 分量的 \(\sin y,\sin z\)，由 \(g_{xx}=s+\epsilon(B-A)+O(\epsilon^2)\) 得 \(u^y=u^z=0\)，矛盾。

**回看。** 维数三已足以把无穷多个整数绕数放进同一部严格正的自由影片，并让载体没有连续等距变换。[更大的环面](UNIVERSAL.md)换用显式度量，让任意有限个齐次二次约束分别占用一个频率。前者保留很低的维数，后者能固定一张曲面处理整批输入。
