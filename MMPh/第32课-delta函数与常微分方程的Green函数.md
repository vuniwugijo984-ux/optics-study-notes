# 第32课：δ函数与常微分方程的Green函数

关联：[[课程脉络]]；前置：第26—28课。教材*§10.3—10.4；这部分由教材补齐，现有教师材料未见完整专题。

<a id="route-32"></a>
<!-- EXAM-FOCUS-32:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** 源点两侧解齐次，匹配函数值与导数跳跃，构造Green核。

**教材题目对应：** 第10章题2—8。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

## 1. 一个单位点源怎样变成一般外力

研究 $y''+k^2y=f(t)$。第28课的抽样关系给 $f(t)=\int\delta(t-\tau)f(\tau)d\tau$：可以把外力看成各时刻单位点源的加权叠加。

先固定源时刻 $\tau$，解 $g_{tt}+k^2g=\delta(t-\tau)$。$t<\tau$ 时尚未受该点源影响，取 $g=0$。$t>\tau$ 时右端为0，解齐次方程。要求 $g$ 在 $\tau$ 连续；把方程从 $\tau-\varepsilon$ 积到 $\tau+\varepsilon$，得
$$
g_t(\tau+;\tau)-g_t(\tau-;\tau)=1.
$$
左边来自 $g_{tt}$ 的积分；$k^2g$ 在缩小区间的积分趋0，δ积分为1。因此源点后的解应满足 $g(\tau)=0,g_t(\tau+)=1$，得到
$$
g(t;\tau)=\eta(t-\tau)\frac{\sin k(t-\tau)}k.
$$
它称为此方程的**因果Green函数**。$g$ 连续使二阶导数不产生δ′，导数跳跃1则产生所需δ。

## 2. 加回初值并核对

初值 $y(0)=A,y'(0)=B$ 的齐次解是 $A\cos kt+B\sin kt/k$。一般外力的零初值响应由各点源叠加：
$$
y=A\cos kt+\frac Bk\sin kt+\int_0^t\frac{\sin k(t-\tau)}k f(\tau)d\tau.
$$
对积分求一次导数，上限项含 $\sin0=0$；求第二次时，上限项为 $\cos0\,f(t)=f(t)$，其余积分为原积分乘 $-k^2$。所以它满足方程，且在0值与导数均为0。

### 教材题目

第十章题2—4的全部原题及三种方法对照，见[[第十章教材习题-原题与完整解答#ch10-2|题2—4]]；题目在下方对应考点后展开。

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

![[媒体库/逐步32-Green核连续与跳跃.png]]

图取算子 d²/dx²、区间(0,1)、源点ξ=0.4。函数值在源点相接，左右斜率差为1，正好产生单位δ。

## 3. 一般二阶算子怎样定跳跃

写 $L=a(x)d^2/dx^2+b(x)d/dx+c(x)$，源点处 $a(\xi)\ne0$。Green函数满足 $L_xg=\delta(x-\xi)$。源点两侧都解齐次方程，并令
$$
g(\xi+;\xi)=g(\xi-;\xi),\qquad
g_x(\xi+;\xi)-g_x(\xi-;\xi)=1/a(\xi).
$$
若左端满足边界的一支为 $u_L$，右端满足边界的一支为 $u_R$，记 $W=u_Lu_R'-u_L'u_R$，就有
$$
g(x;\xi)=\frac{u_L(x_<)u_R(x_>)}{a(\xi)W(\xi)}.
$$
为什么是这个分母？函数在源点两侧都等于 $u_L(\xi)u_R(\xi)/(aW)$；右导数减左导数的分子是 $u_Lu_R'-u_L'u_R=W$，约去后恰为 $1/a$。

## 4. 初值核与边值核的区别体现在条件

边值问题 $y''-k^2y=f(x),0<x<1,y(0)=y(1)=0$，左支可取 $\sinh kx$，右支取 $\sinh k(1-x)$。计算 $W=-k\sinh k$，得
$$
g=-\frac{\sinh(kx_<)\sinh[k(1-x_>)]}{k\sinh k},\qquad
y(x)=\int_0^1g(x;\xi)f(\xi)d\xi.
$$
边值核不要求源点前为0，而是要求左右两端同时满足边界。非零边界时先找满足原边界的齐次解 $h$，再写 $y=h+\int gf$。若齐次边值问题存在非零解，Wronskian组合分母可能为0，此时需先讨论相容性与非唯一性。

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

## 本课回想

源点外解齐次→函数连续→导数跳跃为 $1/a(\xi)$→左右支各满足自己的条件→用核积分叠加。复习时重做第十章题5(1)，然后比较题2(1)的因果条件。

## 来源依据

教材*§10.3—10.4，书页160—170；原题逐页见第十章题册。第十章题1在第28课，初值/边值核的完整计算安排于本课。
