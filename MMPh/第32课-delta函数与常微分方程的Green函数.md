# 第32课：δ函数与常微分方程的Green函数

关联：[[课程脉络]]；前置：第26—28课。教材*§10.3—10.4；这部分由教材补齐，现有教师材料未见完整专题。

<a id="route-32"></a>
<!-- EXAM-FOCUS-32:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** 源点两侧解齐次，匹配函数值与导数跳跃，构造Green核。

**教材题目对应：** 第10章题2—8。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

## 1. 单位点力到来前为0，到来后怎样动

先解 $g_{tt}+k^2g=\delta(t-\tau)$，取 $k>0$；$\tau$ 是点力到来时刻。因果条件要求 $t<\tau$ 时 $g=0$。$t>\tau$ 后右端为0，所以解形如 $A\cos k(t-\tau)+B\sin k(t-\tau)$。

要求位移连续，则 $g(\tau+)=g(\tau-)=0$，得到 $A=0$。再把方程从 $\tau-\varepsilon$ 积到 $\tau+\varepsilon$：
$$
g_t(\tau+)-g_t(\tau-)+\lim_{\varepsilon\to0}\int k^2gdt=1.
$$
有限的 $g$ 在越来越短区间上的积分趋0；力前导数为0，力后导数 $Bk$，所以 $Bk=1$、$B=1/k$。得到
$$
g(t;\tau)=\eta(t-\tau)\frac{\sin k(t-\tau)}k.
$$
这就是因果Green函数：给出“在 $\tau$ 时刻加一个单位脉冲”的响应。

## 2. 把一般外力拆成各时刻的点力

抽样性质让 $f(t)=\int\delta(t-\tau)f(\tau)d\tau$。线性方程可把对应响应相加，因此零初值解为 $\int_0^tg(t;\tau)f(\tau)d\tau$。非零初值 $y(0)=A,y'(0)=B$ 再加齐次解：
$$
\begin{aligned}
&y(t)\\
&=A\cos kt+\frac Bk\sin kt\\
&\quad+\int_0^t\frac{\sin k(t-\tau)}k f(\tau)d\tau.
\end{aligned}
$$
检查积分项：一次求导得到 $\int_0^t\cos k(t-\tau)f(\tau)d\tau$，因上限的 $\sin0=0$；再求导得到 $f(t)$ 减原积分的 $k^2$ 倍。两项初值都为0，故整式满足原方程及初值。$k=0$ 取 $\sin k(t-\tau)/k\to t-\tau$。

<!-- BANK-10:START -->
### 以下原题共用的两支函数

对 $y''-x^2y=0$，按第九章题2(1)定义
$$
C(x)=\sum_{j=0}^\infty\frac{x^{4j}}{\prod_{r=1}^j(4r)(4r-1)},\qquad
S(x)=\sum_{j=0}^\infty\frac{x^{4j+1}}{\prod_{r=1}^j(4r)(4r+1)}.
$$
它们满足 $C(0)=1,C'(0)=0,S(0)=0,S'(0)=1$。因方程无一阶项，$W=CS'-C'S$ 为常数，代0得 $W=1$。记 $q(x)=1+x+x^2$。本册 $\eta$ 为单位阶跃，$x_<:=\min(x,\xi),x_>:=\max(x,\xi)$。



### 教材第十章·题2：零初值点源问题

**原题。** 求下列常微分方程初值问题的解（均有 $g(0;\tau)=g_t(0;\tau)=0,t,\tau>0$）：

(1) $(d^2/dt^2-k^2)g=\delta(t-\tau),k>0$；(2) $(d^2/dt^2-t^2)g=\delta(t-\tau)$；(3) $[q(t)d^2/dt^2+2(1+2t)d/dt+2]g=\delta(t-\tau)$。

<details><summary>逐分问解析</summary>

**关键方法：** 源点前为0，源点后解齐次方程；函数连续，导数跳跃为首项系数的倒数。

(1) 源后齐次解中满足 $g(\tau)=0,g_t(\tau+)=1$ 的是 $\sinh k(t-\tau)/k$，故
$$
g=\eta(t-\tau)\frac{\sinh k(t-\tau)}k.
$$
(2) 用共用基底 $C,S$，组合 $C(\tau)S(t)-S(\tau)C(t)$ 在 $t=\tau$ 为0、导数为 $W(\tau)=1$，所以
$$
g=\eta(t-\tau)[C(\tau)S(t)-S(\tau)C(t)].
$$
(3) 左端恰为 $(qg)''$。零初值的二次积分给 $q(t)g=(t-\tau)\eta(t-\tau)$，即
$$
g=\frac{(t-\tau)\eta(t-\tau)}{q(t)}.
$$
这里 $g_t$ 的跳跃为 $1/q(\tau)$，代回最高阶项恰给单位δ。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-2)。

### 教材第十章·题3：三种方法解同一初值问题

**原题。** 用常数变易法、Laplace变换和Green函数方法求解 $y''+k^2y=f(t),t>0,k>0,y(0)=A,y'(0)=B$。

<details><summary>三种方法的完整计算</summary>

**关键方法：** 三种方法都把初值响应与外力响应分开，最后得到同一卷积。

常数变易：设 $y=\alpha(t)\cos kt+\beta(t)\sin kt$，另取 $\alpha'\cos kt+\beta'\sin kt=0$。代回方程得 $-k\alpha'\sin kt+k\beta'\cos kt=f$，解出 $\alpha'=-f\sin kt/k,\beta'=f\cos kt/k$。从0积分，用 $\alpha(0)=A,\beta(0)=B/k$，再用正弦差角公式合并，得
$$
\boxed{y=A\cos kt+\frac Bk\sin kt+\int_0^t\frac{\sin k(t-\tau)}k f(\tau)d\tau.}
$$
Laplace法：$(p^2+k^2)Y=pA+B+F(p)$，所以 $Y=Ap/(p^2+k^2)+B/(p^2+k^2)+F/(p^2+k^2)$。逐项反变换并用卷积定理，得到同一式。

Green法：因果核 $g(t;\tau)=\eta(t-\tau)\sin k(t-\tau)/k$。先加满足初值的齐次项，再加 $\int_0^tg f$，得到同一式。检查：卷积在0的值与一阶导均为0，二阶导给 $f-k^2$乘卷积，故方程及两初值成立。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-3)。

### 教材第十章·题4：非零初值与Green核

**原题。** 用Green函数方法求解，均有 $y(0)=A,y'(0)=B,t>0$：(1) $y''-k^2y=f(t),k>0$；(2) $y''-t^2y=f(t)$。

<details><summary>完整解析</summary>

**关键方法：** 齐次部分单独满足初值，点源核的积分部分满足零初值。

(1) 初值齐次解为 $A\cosh kt+(B/k)\sinh kt$，加题2(1)核的卷积：
$$
y=A\cosh kt+\frac Bk\sinh kt+\int_0^t\frac{\sinh k(t-\tau)}k f(\tau)d\tau.
$$
(2) 由共用基底的初值，齐次解为 $AC(t)+BS(t)$；加题2(2)的核：
$$
y=AC(t)+BS(t)+\int_0^t[C(\tau)S(t)-S(\tau)C(t)]f(\tau)d\tau.
$$
对积分按Leibniz法则求导：第一次端项为0，第二次端项为 $[CS'-SC']f=f$，因此正好产生右端。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-4)。
<!-- BANK-10:END -->

## 3. 两端边值核：源点左右各解一支，再接起来

先算最简单的 $g_{xx}=\delta(x-\xi)$、$g(0;\xi)=g(1;\xi)=0$。固定源点 $0<\xi<1$。源点外二阶导数为0，所以左边是直线 $Ax$，右边是 $B(x-1)$。

连续给 $A\xi=B(\xi-1)$；导数跳跃1给 $B-A=1$。代入 $B=A+1$，得到 $A=\xi-1,B=\xi$。所以
$$
g(x;\xi)=\begin{cases}x(\xi-1),&x\le\xi,\\\xi(x-1),&x\ge\xi.\end{cases}
$$
![[媒体库/逐步32-Green核连续与跳跃.png]]

图取 $\xi=0.4$：左斜率 $-0.6$，右斜率 $0.4$，右减左为1；值在源点接上，端点为0。每个条件都对应刚算的一行。

## 4. 一般二阶算子的统一式，来自这两个接头条件

写 $L=a(x)d^2/dx^2+b(x)d/dx+c(x)$，系数适当连续、源点 $a(\xi)\ne0$。核应连续，导数跳跃为 $1/a(\xi)$；连续性排除二阶导数中的 $\delta'$，跳跃产生单位 $\delta$。

取满足左端条件的齐次支 $u_L$、满足右端条件的支 $u_R$，$W=u_Lu_R'-u_L'u_R$。连续拼接、导数相减可得
$$
\begin{aligned}
&g(x;\xi)\\
&=\frac{u_L(x_<)u_R(x_>)}{a(\xi)W(\xi)},\\
&x_<\\
&=\min(x,\xi),\ x_>\\
&=\max(x,\xi).
\end{aligned}
$$
核在源点两侧值相同；右导数减左导数的分子恰是 $W$，故约出 $1/a$。边值核的两边通常都非零，因条件在空间两端；因果初值核则让源前为0。

若齐次边值问题已有非零解，分母可能为0，需先讨论源与边界的相容性。非零端值先加满足端值的齐次解 $h$，再写 $y=h+\int gf$。下面原题逐项处理不同端条件和退化。

<!-- BANK-10:START -->
### 教材第十章·题5：零端值点源问题

**原题。** 求下列常微分方程边值问题的解：

(1) $(d^2/dx^2-k^2)g=\delta(x-\xi)$，$0<x,\xi<1,k>0,g(0;\xi)=g(1;\xi)=0$；

(2) $(d^2/dx^2-x^2)g=\delta(x-\xi)$，$0<x,\xi<1,g(0;\xi)=g(1;\xi)=0$；

(3) $[q(x)d^2/dx^2+2(1+2x)d/dx+2]g=\delta(x-\xi)$，$0<x,\xi<l<1,g(0;\xi)=g(l;\xi)=0$。

<details><summary>逐分问解析</summary>

**关键方法：** 左支满足左端，右支满足右端，利用Wronskian使导数跳跃为1/首项系数。

(1) 左支选 $\sinh kx$，右支选 $\sinh k(1-x)$，它们的Wronskian为 $-k\sinh k$，故
$$
g=-\frac{\sinh(kx_<)\sinh[k(1-x_>)]}{k\sinh k}.
$$
在源点连续，右导数减左导数为1；两端显然为0。

(2) 左支选 $S(x)$，右支选 $R(x)=S(1)C(x)-C(1)S(x)$。$R(1)=0$，$W[S,R]=-S(1)$，所以
$$
g=-\frac{S(x_<)[S(1)C(x_>)-C(1)S(x_>)]}{S(1)}.
$$
$S(1)>0$ 可由其正系数级数看出，分母非零。

(3) 令 $v=qg$，问题变为 $v''=\delta(x-\xi),v(0)=v(l)=0$。折线 $v=-x_<(l-x_>)/l$ 连续、斜率跳跃1，所以
$$
g=-\frac{x_<(l-x_>)}{lq(x)}.
$$
注意变系数核一般不直接关于 $x,\xi$ 对称；这里是 $q(x)g$ 对称。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-5)。

### 教材第十章·题6：半轴边值问题的Laplace解

**原题。** 利用Laplace变换求解 $y''-k^2y=\delta(x-\xi),x>0,k>0,\xi>0,y(0)=0,\lim_{x\to\infty}y(x)=0$。

<details><summary>完整解析</summary>

**关键方法：** 先把未知初斜率保留，用∞条件消除增长指数。

记 $v=y'(0)$。变换后 $(p^2-k^2)Y=v+e^{-p\xi}$，反变换得
$$
y=\frac vk\sinh kx+\eta(x-\xi)\frac{\sinh k(x-\xi)}k.
$$
当 $x>\xi$，增长项 $e^{kx}$ 的系数为 $(v+e^{-k\xi})/(2k)$，∞条件要求 $v=-e^{-k\xi}$。代回、按源点两侧合并：
$$
\boxed{y=-\frac1k\sinh(kx_<)e^{-kx_>}.}
$$
它在0为0、∞衰减，源点斜率跳跃1。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-6)。

### 教材第十章·题7：混合边界的Green函数

**原题。** 求下列边值问题相应的Green函数：

(1) $y''-k^2y=f(x),x>0,k>0,y'(0)=v_0,y(x)$ 在 $x\to\infty$ 有界；(2) $y''+k^2y=f(x),a<x<b,k>0,y(a)=y_0,y'(b)=v_0$。其中给定数据均为已知常数。

<details><summary>完整解析与退化情况</summary>

**关键方法：** 核取齐次边界，原来的非零数据由齐次方程的辅助解承担。

(1) 左支 $\cosh kx$ 的0端导数为0，右支 $e^{-kx}$ 有界，Wronskian为 $-k$，所以
$$
g(x;\xi)=-\frac1k\cosh(kx_<)e^{-kx_>}.
$$
若外力满足使积分收敛并产生有界解的条件，原解为 $-(v_0/k)e^{-kx}+\int_0^\infty g(x;\xi)f(\xi)d\xi$。

(2) 记 $L=b-a$。选左支 $\sin k(x-a)$、右支 $\cos k(b-x)$，Wronskian为 $-k\cos kL$。若 $\cos kL\ne0$，
$$
g=-\frac{\sin[k(x_<-a)]\cos[k(b-x_>)]}{k\cos kL}.
$$
原非零边界的辅助解为 $h=y_0\cos[k(b-x)]/\cos kL+v_0\sin[k(x-a)]/(k\cos kL)$，故 $y=h+\int_a^bgf$。

若 $\cos kL=0$，齐次边值问题有非零解，通常的唯一Green逆核不存在。原问题需满足 $\int_a^b\sin[k(x-a)]f(x)dx=\sin(kL)v_0+ky_0$；满足时仍可加任意倍 $\sin k(x-a)$，不唯一。该条件由将方程乘齐次解并分部积分得到。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-7)。

### 教材第十章·题8：非零端值

**原题。** 用Green函数方法求解以下问题，均为 $0<x<1,y(0)=A,y(1)=B$：

(1) $y''+k^2y=f(x)$；(2) $y''-k^2y=f(x),k>0$；(3) $y''-x^2y=f(x)$。

<details><summary>逐分问解析</summary>

**关键方法：** 写 $y=h+\int_0^1gf$，$h$ 满足原端值，$g$ 满足零端值。

(1) 当 $k\ne0,\sin k\ne0$，
$$
h=A\frac{\sin k(1-x)}{\sin k}+B\frac{\sin kx}{\sin k},\qquad
g=-\frac{\sin(kx_<)\sin[k(1-x_>)]}{k\sin k}.
$$
当 $k=0$，取极限 $h=A(1-x)+Bx,g=-x_<(1-x_>)$。若 $k\ne0,\sin k=0$，需 $\int_0^1\sin(kx)f(x)dx=k[A-B\cos k]$；满足时非唯一，加任意倍 $\sin kx$，不满足时无解。

(2) 使用题5(1)的 $g$，并取 $h=A\sinh k(1-x)/\sinh k+B\sinh kx/\sinh k$。

(3) 使用题5(2)的 $g$，并取 $h=AC(x)+[B-AC(1)]S(x)/S(1)$。

三题最后均代入 $y=h+\int_0^1g(x;\xi)f(\xi)d\xi$。辅助解与核的端值分别核对，最高阶导数跨源点的跳跃给出右端 $f$，因而已同时验证方程与边界。式中积分是对题给任意外力 $f$ 的完整解表示。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-8)。
<!-- BANK-10:END -->

## 学后短回想

固定源点 → 两边解齐次 → 各守自己的端条件 → 函数连续、导数跳 $1/a$ → 积分叠加外力。初值核查因果性，边值核查两个空间端点。分母为0先判相容，勿硬除。

## 来源依据

教材*§10.3—10.4，书页160—170；原题逐页见第十章题册。第十章题1在第28课，初值/边值核的完整计算安排于本课。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。
