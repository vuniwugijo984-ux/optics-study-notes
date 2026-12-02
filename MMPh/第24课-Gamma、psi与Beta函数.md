# 第24课：Gamma、psi与Beta函数

关联：[[课程脉络]]；前置：第14、19、23课。核心：[[Gamma与Beta积分]]。

<a id="route-24"></a>
## 1. 题目先认形状：指数尾部、区间两端、分式尾部

Gamma（伽马）函数把阶乘延伸到复参数，Beta（贝塔）函数把两端带幂的积分压成Gamma之比；psi（普赛）函数是Gamma的对数导数，常用于调和和。它们不是另背三种互不相关的计算。

$$
\Gamma(s)=\int_0^\infty t^{s-1}e^{-t}dt,\quad\operatorname{Re}s>0.
$$
这里 $t>0$，用实对数定义 $t^{s-1}=e^{(s-1)\ln t}$。0端要求 $\operatorname{Re}s>0$，无穷远由指数控制；在该半平面解析。若 $t$ 本来有时间等单位，先换成无量纲变量后才套此定义。

## 2. 递推与延拓：先搬到有定义的区域

分部积分并核边界项消失，得到
$$
\Gamma(s+1)=s\Gamma(s),\quad \Gamma(1)=1,
\quad\Gamma(n+1)=n!,\quad\Gamma(1/2)=\sqrt\pi.
$$
半整数值可由高斯积分换元得到。用 $\Gamma(s)=\Gamma(s+1)/s$ 向左延拓到除 $0,-1,-2,\ldots$ 外全平面；这些点都是简单极点：
$$
\operatorname{Res}_{s=-n}\Gamma(s)=\frac{(-1)^n}{n!},\quad n=0,1,\ldots.
$$
推导：连续递推写成 $\Gamma(s+n+1)/[s(s+1)\cdots(s+n)]$，在 $s=-n$ 抽出唯一的零因子，其余乘积为 $(-1)^n n!$。递推式不能直接在极点代成“$0\times\Gamma(0)$”，更不能推出 $\Gamma(0)=0$。

**带练。** $\Gamma(5/2)=\tfrac32\tfrac12\Gamma(1/2)=3\sqrt\pi/4$；$\Gamma(-1/2)=\Gamma(1/2)/(-1/2)=-2\sqrt\pi$。负半整数函数值可为负，不能把正实参数积分的正性直接推广到积分定义域外。

<details class="background"><summary>教师原页</summary>

![[媒体库/第24课-教师2026-11-04原页06.png]]

上部列递推与极点，下部列正整数阶乘。红叉提醒极点处不能当有限函数值计算。Gamma译伽马；$n!$ 是正整数阶乘，$\Gamma(n+1)$ 而非 $\Gamma(n)$ 等于 $n!$。

</details>

## 3. Beta把两端幂次与Gamma连接

当 $\operatorname{Re}p,\operatorname{Re}q>0$，
$$
B(p,q)=\int_0^1t^{p-1}(1-t)^{q-1}dt
=\frac{\Gamma(p)\Gamma(q)}{\Gamma(p+q)}.
$$
在 $\Gamma(p)\Gamma(q)$ 的二重积分中令 $x=ru,y=r(1-u)$，面积微元变成 $dx\,dy=r\,dr\,du$，即换元的Jacobian（面积缩放系数）为 $r$，积分分为 $\Gamma(p+q)$ 与上述 $B$，这解释了两个参数为何相加。绝对收敛保证换序与换元合法。

再用 $t=x/(1+x)$ 或 $t=\sin^2\theta$，得两个直接调用式：
$$
\int_0^\infty\frac{x^{p-1}}{(1+x)^{p+q}}dx=B(p,q),
\qquad
\int_0^{\pi/2}\sin^{p-1}\theta\cos^{q-1}\theta\,d\theta
=\frac12B(p/2,q/2).
$$
参数实部为正仍须保留。取 $q=1-p$ 并用第23课钥匙孔积分，得到反射公式
$$
\Gamma(s)\Gamma(1-s)=\frac\pi{\sin\pi s},\quad s\notin\mathbb Z,
$$
先在 $0<\operatorname{Re}s<1$ 建立，再作亚纯延拓（允许孤立极点，其他点解析）。常用倍乘式为 $\Gamma(s)\Gamma(s+1/2)=2^{1-2s}\sqrt\pi\Gamma(2s)$，先取 $\operatorname{Re}s>0$，其余按延拓理解，不能在极点当有限等式硬代。

## 4. psi与有限和：递推相减可以望远镜

定义 $\psi(s)=\Gamma'(s)/\Gamma(s)$。对递推取对数导数，得
$$
\psi(s+1)=\psi(s)+\frac1s,
\quad \psi(n+1)=-\gamma+\sum_{k=1}^n\frac1k.
$$
$\gamma=\lim_{n\to\infty}(\sum_{k=1}^n1/k-\ln n)$ 是欧拉常数，$\psi(1)=-\gamma$ 为常用初值。给分式和时先把每项改成psi相邻差，不必逐项积分。多Gamma乘积的导数也可先取对数再用psi，适用点须避开极点。

## 5. 做题带练与变式

**带练（自编）。** 求 $\int_0^\infty t^{1/2}e^{-2t}dt$。令 $x=2t$，微元再给 $1/2$：
$$
I=2^{-3/2}\Gamma(3/2)=\frac{\sqrt\pi}{4\sqrt2}.
$$
尺度因子的幂为“幂指数加1”，不能只提出 $2^{-1/2}$。

1. 求 $\int_0^1\sqrt{x(1-x)}\,dx$。
2. 求 $\int_0^\infty dx/(1+x)^3$，先用Beta再用初等法核对。
3. 求 $\psi(5)-\psi(2)$。

<details><summary>完整答案</summary>

1. $B(3/2,3/2)=\Gamma(3/2)^2/\Gamma(3)=\pi/8$。
2. $B(1,2)=1/2$；原函数 $-1/[2(1+x)^2]$ 也得 $1/2$。
3. 递推消去公共常数，得 $1/2+1/3+1/4=13/12$。

</details>

## 最小记忆包与反馈

指数型先缩放成Gamma；有限区间两端幂变Beta；分式无穷积分先认总分母指数；负参数先递推延拓；psi用相邻差。我的识别结果：______；不确定处：______。

## 来源依据

教师11月4日5—7页、11月6日1—2页；教材§7.1—7.4。无穷乘积与大参数渐近后置；本课未宣称覆盖第七章全部原题。
