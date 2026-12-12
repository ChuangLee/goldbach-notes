# T17 · 用补数的素因子精确读出 E

等级为 **[猜想]（按章程待独立审稿）**。本文件给出有限恒等式的完整证明。逐点严格不等式另列在[主笔记](../notes/20-direct-assault.md)。

设 $N\ge8$ 为偶数，$L=\log N$，$J=[N/3,N/2)\cap\mathbb Z$，$H=N/6$ 是实区间长度。取奇数 $b\ge1$，$(b,N)=1$，定义

$$
 {\cal R}_b=\{r\in\mathbb P:br\in J,\ r\nmid N\},\qquad v_r=N-br.
$$

实际目标取 $b=1$。$b>1$ 留作奇偶障碍检查。对 $y\ge1$ 定义大于 $y$ 的素因子所贡献的对数总和

$$
 B_b(y)=b\sum_{r\in{\cal R}_b}\sum_{\substack{\ell\in\mathbb P\\ \ell>y}}
                   v_\ell(v_r)\log\ell ,
$$

其中 $v_\ell$ 是素因子重数。为使两端都是奇数，下文取 $N/(3b)>2$。在 $b\le L^3$ 的应用中，这对所有充分大的 $N$ 一致成立。记 $K_b(d)=\#\{r\in{\cal R}_b:br\equiv N\bmod d\}$，并固定 $x=N^{3/5}$。

**引理。** 对任意实数 $y\ge1$，有

$$
 B_b(y)=b\sum_{r\in{\cal R}_b}\log v_r
 -b\sum_{\substack{\ell\in\mathbb P\\\ell\le y}}\log\ell
             \sum_{\substack{j\in\mathbb Z_{\ge1}\\\ell^j\le 2N/3}}K_b(\ell^j).
 \tag{1}
$$

把有非平凡余因子的部分记作

$$
 C_b=b\!\!\sum_{\substack{3\le m<2N/(3x)\\m\ {\rm odd},\ (m,Nb)=1}}
      \ \sum_{\substack{q\in\mathbb P,\ q>x\\ N/2<mq\le2N/3\\
                          (N-mq)/b\in{\cal R}_b}}\log q .
 \tag{2}
$$

这里集合的成员测试包含整性。则

$$
 B_b(x)-C_b=B_b(2N/9)
             =b\sum_{\substack{r\in{\cal R}_b\\v_r\in\mathbb P}}\log v_r .
 \tag{3}
$$

在 $b=1$ 时，(3) 严格为正恰好等价于总图中的 E 在这个 $N$ 上成立。

**证明。** $v_r\in(N/2,2N/3]$。唯一分解给出 $\log v_r=\sum_{\ell^j\mid v_r,\ j\ge1}\log\ell$。其中 $\ell^j\mid v_r$ 的充要条件正是 $br\equiv N\bmod\ell^j$。按底数 $\ell\le y$ 扣除，得到 (1)。特别地，尽管截的是素数，内和仍须计入所有合格的高次幂。

因为 $x^2>2N/3$，每个 $v_r$ 至多有一个素因子 $q>x$，且该素因子只出现一次。写 $v_r=mq$，则 $1\le m<2N/(3x)$，且 $m$ 为奇数。由 $(b,N)=1,\ r\nmid N$ 得 $(v_r,N)=1$。又 $(v_r,b)=(N,b)=1$，故 $(m,Nb)=1$。$m\ge3$ 的每一项恰在 (2) 出现一次，反过来 (2) 的每一项都来自这样一个 $r$。$m=1$ 的情形正是 $v_r$ 为素数，此时 $v_r>N/2>x$。另一方面，奇合数 $v_r$ 的每个素因子都至多为 $v_r/3\le2N/9$。所有素数 $v_r$ 都大于 $2N/9$。这证明 (3)。

最后令 $I=[N/3,2N/3]\cap\mathbb Z$，$a(n)=1_{n\in I\cap\mathbb P}1_{(n,N)=1}$，$A_\chi=\sum_n a(n)\chi(n)$。由单位群上的特征正交性，

$$
 \sum_{\chi\bmod N}\chi(-1)|A_\chi|^2
 =\varphi(N)\sum_{\substack{n,m\in I\\n+m\equiv0\bmod N}}a(n)a(m)
 =2\varphi(N)\#\{p\in{\cal R}_1:N-p\in\mathbb P\}.
 \tag{4}
$$

第一步是将 $\chi(-1)\chi(n)\overline{\chi(m)}$ 对全部特征求和。第二步用 $2N/3\le n+m\le4N/3$，其中只有一个 $N$ 的倍数。对角 $n=m=N/2$ 不是模 $N$ 的单位。其余每对有唯一的较小端 $p\in J$，两端互素于 $N$，因为两个不同的素数互素。于是 (3) 在 $b=1$ 时的每个正项都给出 (4) 中的两个有序项，反之亦然。∎

**障碍检查。** B2 对 (1) 至 (3) 有逐项答案。把较小端换成 $br$，$b$ 为奇素数时 $\lambda(br)=+1$，算出的正差只认证假端的补数是真素数。若在第二端也拿 $\lambda=+1$ 的支撑冒充素数，则 (3) 末项中的素性识别直接排斥这个替换。B4 下可令 $p\in[X,2X)$，取 $v=p+2$。同样分解 $v=mq$，奇合数的 $q\le(2X+2)/3$，素数 $v\ge X+2$。严格正差这次认证窗内的孪生对。(4) 使用反射，只用于把本题的计数接回 E。B1、B3 的解析估计均未进入此恒等式，它没有产生正余量。B5、B6 没有复杂度或概率假设，B7 没有用线性递推读出余因子符号。
