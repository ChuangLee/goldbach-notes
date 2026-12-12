\\ T36 样本外预言登记，2026-12-11 20:35 PST，测量程序写入及运行之前。
\\ tau 部分和  k=2 -0.2329691299, 3 +0.2202685476, 5 +0.1897493089, 7 -0.0830152625.
\\ x²+5y²     k=2  0, 3  0, 5 +0.2990697562, 6 +0.4478772538, 9 +0.4684267890.
\\ tau 取 E(x)=x^(-23/4) sum_{n<=x}tau(n)，Q 取 E(x)=x^(-1/4)(#Q<=x-pi*x/sqrt(5))，含原点。
\\ 两组均测 int E(x)E(kx) dx/sqrt(x) / int E(x)^2 dx/sqrt(x)，不扣实测均值。
\\ tau 窗 [25000,100000], [100000,400000]。Q 窗 [100000,400000], [400000,1600000]。
\\ 第二窗为主结果，第一窗对照。事先采用逐项绝对差 <=0.020，另验 Q 的 f(6)-f(2)f(3)>0.25。
\\ 理论输入只用四个初始素数处的 tau 和 Dirichlet L(3/2,chi)；本文件不读任何实测输入。
\\ 复算：tools/run-limited.sh -m 1 gp -f -q experiments/T36-spectrum/predictions.gp

default(realprecision, 38);
primesTau = [2,3,5,7];
tauAtPrime = [-24,252,4830,-16744];
for(j=1,4, p=primesTau[j]; printf("tau %d %+.10f\n",p,tauAtPrime[j]*p^(-25/4)/(1+p^(-3/2))));

s = 3/2;
chi4 = [1,0,-1,0];
chi5 = [1,-1,-1,1,0];
chi20 = vector(20,i,chi4[1+(i-1)%4]*chi5[1+(i-1)%5]);
charL(v) = sum(a=1,#v,if(v[a],v[a]*zetahurwitz(s,a/#v),0))/(#v)^s;
two = 2^(-s);
weight = (charL(chi4)*charL(chi5)/(zeta(s)*charL(chi20)))^2 * (1+two)/(1-two);
localFactor(j,x) = ((j+1)-(j-1)*x)/(1+x);
three = 3^(-s);
mixed(k,j) = k^(-3/4)*(localFactor(j,three)+weight*localFactor(j,-three))/(1+weight);
printf("class-character cross term / diagonal %.12f\n",weight);
print("Q 2 0\nQ 3 0");
printf("Q 5 %+.10f\nQ 6 %+.10f\nQ 9 %+.10f\n",5^(-3/4),mixed(6,1),mixed(9,2));
