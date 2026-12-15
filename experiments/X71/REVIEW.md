# X71　关键步骤复核

2026-12-16 [B]。两个版本分别使用依条件边际选取的本征基加三次相位、预先固定的有限复射影设计。两种方法各自构造一个全可分态。比较它们的结论时应保留所用的态。

## 1　Hilbert–Schmidt 常数与测量数

[QUANTUM (Q2)](QUANTUM.md) 的 $3/2$ 对该种单端保证不可降低。取测量端和辅助体的边际都为 $I/2$，测量写成 $M_z=p_z(I+v_z\cdot\sigma)$，$\sigma$ 为 Pauli 三元组，$\|v_z\|\le1$。三个坐标中有单位向量 $u$ 使 $\sum_z p_z\langle v_z,u\rangle^2\le1/3$。取 $C=t(u\cdot\sigma)\otimes Z$，$0<t\le1/4$，联合态为 $I/4+C$。则
$$
  \frac{\mathbb E_z\|B_z-B\|_2^2}{\|C\|_2^2}
       =2\sum_z p_z\langle v_z,u\rangle^2\le2/3.
$$
量词是给定测量后选关联，局部边际始终相同。这没有给最终边际不等式的最佳常数。

相位分支可用少于 $9D^2$ 个结果。$D\ge2$，取 $q$ 为不小于 $D$ 的最小的 $3$ 的幂（即 $q=3^a$），选 $D$ 个不同的 $x\in\mathbb F_q$。用 $\alpha,\beta$ 均匀遍历全域的有序对，取
$$
   w_x=\exp(2\pi i\,\operatorname{Tr}_{\mathbb F_q/\mathbb F_3}(\alpha x+\beta x^2)/3).
$$
因为 $x\ne y$ 时 $(y-x,y^2-x^2)$ 唯一确定 $(x,y)$，字符互异且非平凡。测量元是 $q^{-2}|w\rangle\langle w|$。同一正交证明保留 (Q2)。$D=1$ 直接跳过。

## 2　公共前缀与同一个可分态

[独立证明](INDEPENDENT.md) 的式 (8) 处理被测集合与所有局部边际共用一个历史的要求。[Brandão–Harrow 引理 16 的证明](https://arxiv.org/pdf/1310.0017#page=18) 从四阶设计开始。取同一四阶设计就有文中所需的二阶和 [DIMENSION (D10)](DIMENSION.md) 需要的三阶矩，避免把任意二阶设计当作满足对多体算子的原失真界。三阶矩加单端熵曲率有[直接前例](https://github.com/gokhanmergen/agentic-information-theory/blob/a371129883e322271c724a97304bbce1ddf54378/attempts/quantum-squashed-entanglement-faithfulness/2026-12-03-codex-attack-squashed.md)，本轮使用带 $G$ 的三阶矩并在两方向上分配见证。

## 3　二元迹距离的常数

原 [DIMENSION](DIMENSION.md) 写 $352$，[第一次收紧](DIMENSION-CHECKS.md) 写 $224$。进一步可取 **116**，与英文稿 §7–8 同步。取 $G=\sqrt B$，$V_0=\operatorname{Tr}_i V/m$，$h=\|V\|_\infty$，$u^2=\operatorname{Tr} B V_0 G V_0$。$X=V-I\otimes V_0$，记 $R(V)=\operatorname{Tr}[(I\otimes B)V(I\otimes G)V]$。正交投影得 $R(X)=R(V)-m u^2$。在 (D3) 对 $\eta$ 和 $A\otimes B$ 的两次求迹中，$I\otimes T$ 与 $L$ 合付 $4R(X)$。中间的正项在乘积态上用 $A\preceq I$ 得 $R(X)$，在真态上用
$$
 \|(I\otimes G^{1/2})X\sqrt\eta\|_2
 \le\|(I\otimes G^{1/2})V\sqrt\eta\|_2+
        \|(I\otimes G^{1/2}V_0)\sqrt\eta\|_2\le h+u .
$$
故总分子至多 $5R(V)-5mu^2+(h+u)^2\le5R(V)+5mh^2/(5m-1)$。保留 (D2) 后的 $(m+1)/(m+2)$ 足以抵消 $5m/(5m-1)$。按原收紧过的三角 Schur 估计，$h^2\le(9/4)\sqrt d$，故单向系数 $4(5+9/4)=29$，合两方向得 $58$，按均匀次序对两端收费得 $116$。此项为代数证明。程序 `dimension_tight.py` 检验前一级常数 $224$。

## 4　高阶证明的几个审查点

[HIGHER](HIGHER.md) 保留 [推过]。固定阶数与维数一起长大时可用 [THERMAL](THERMAL.md) 依赖 $k$ 的显式多项式版本。对手复核与逐行再算集中在如下各步。

* H3。势 $G_t=1_{J\subset D}g(Y)$。一步的条件降量为 $1_{J\subset D}(|J|g+\sum_{a\in D\setminus J}\delta_a)/|D|$，不要求各层投影相容。真实测量固定且与测试无关，故条件于此前结果，余排列仍均匀。
* H5。对 $A^\dagger A$，将 $G=aI+G'$ 拆开，取 $i$ 偏迹前分别付 $q,1/\alpha$，之后付 $pq,p/\alpha$，总体系数另乘 $\alpha$。对 $A A^\dagger$，有历史的分支先把最右 $P_i$ 移出 $j$ 偏迹，再用 $MM^\dagger\preceq H F P_i F^\dagger H$。两枚投影在 $K$ 上可不对易。
* 第二次拆分，$P^{(0)}$ 只作用于新 $iK$，所以 $\operatorname{Tr}_j V_1^2\preceq P^{(0)}(\operatorname{Tr}_j U^2)P^{(0)}\preceq r P^{(0)}$。此处的标量项单列，不能提前假设出现两枚历史投影。
* H7。后续势能和只到最后一层 $M$。若把 $s_l=\max(1,1/\alpha_l)$ 沿用至无穷则会发散，稿中已补有限上限。还可取 $\eta_*=c/(1+c)$，使 $c-\eta_*=\eta_* c$，得到 $c_k=c^2/(1+c)$。原来较弱的幂已够。

[高阶复演](higher_replay.json) 用非对易及近奇异状态检验各个局部步骤。末层仍有非零投影的例子与省去 $\Delta Z$ 的反例见 [INDEX-Q](INDEX-Q.md)。开放的部分是改进固定阶归纳常数、迹界在能量抽样里能否压去最后的矩阵对数，以及推广到更稀疏的采样。
