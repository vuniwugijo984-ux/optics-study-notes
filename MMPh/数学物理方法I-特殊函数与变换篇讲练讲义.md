# 数学物理方法 I · 特殊函数与变换篇讲练讲义

第七—十章课堂主线：Gamma/Beta、Laplace、Frobenius/Bessel与delta。

先认题目对象与已知条件，再沿公式的来源和方法完成带练；末尾训练均有折叠答案。以教师实际讲授、指定作业和做题所需推理为主，完整教材扩展后置。

| 单元 | 任务 |
| --- | --- |
| 24 | [[第24课-Gamma、psi与Beta函数]] |
| 25 | [[第25课-Laplace变换与初值问题]] |
| 26 | [[第26课-常微分方程级数解与Frobenius法]] |
| 27 | [[第27课-Bessel方程及两类解]] |
| 28 | [[第28课-delta分布与Fourier联系]] |

概念与方法见正文；题目随相关知识排列，解析突出关键方法。复习见[[做题回想册]]与[[复习安排]]。

## 第24课：Gamma、psi与Beta函数

关联：[[课程脉络]]；前置：第14、19、23课。核心：[[Gamma与Beta积分]]。

<a id="route-24"></a>
<!-- EXAM-FOCUS-24:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 先匹配Gamma/Beta参数，再递推、换元或对参数求导。

**教材题目对应：** 第7章题1—6。查题见[[第七章教材习题-原题与完整解答|第7章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 先把一个积分认成“阶乘的延伸”

求 $\int_0^\infty t^{3/2}e^{-t}dt$。教材定义
$$
\Gamma(s)=\int_0^\infty t^{s-1}e^{-t}dt,
\qquad\operatorname{Re}s>0.
$$
比较幂：$s-1=3/2$，所以题目为 $\Gamma(5/2)$。$t>0$ 时用实对数定义复幂 $t^{s-1}=e^{(s-1)\ln t}$；0端靠 $\operatorname{Re}s>0$ 收敛，∞端靠 $e^{-t}$ 收敛。这些条件也保证右半平面内解析。

#### 怎样从 $\Gamma(5/2)$ 算到一个熟悉数

对 $\Gamma(s+1)=\int t^se^{-t}dt$ 分部积分：令 $t^s$ 求导、$e^{-t}$ 积分为 $-e^{-t}$，得
$$
\begin{aligned}
&\Gamma(s+1)\\
&=[-t^se^{-t}]_0^\infty +s\int_0^\infty t^{s-1}e^{-t}dt\\
&=s\Gamma(s).
\end{aligned}
$$
边界项在 $\operatorname{Re}s>0$ 为0。又 $\Gamma(1)=1$，故 $\Gamma(n+1)=n!$。令 $t=x^2$，$\Gamma(1/2)=2\int_0^\infty e^{-x^2}dx=\sqrt\pi$。因此本题
$$
\Gamma(5/2)=\frac32\Gamma(3/2)
=\frac32\frac12\Gamma(1/2)=\frac{3\sqrt\pi}{4}.
$$

### 2. 负参数用递推延拓，避开极点

例如 $\Gamma(-1/2)=\Gamma(1/2)/(-1/2)=-2\sqrt\pi$。这里用了递推延拓；原积分在这个参数下0端不收敛。一般写
$$
\Gamma(s)=\frac{\Gamma(s+n+1)}{s(s+1)\cdots(s+n)}
$$
即可把参数移到右半平面。这给除 $0,-1,-2,\ldots$ 外的解析延拓；这些点为简单极点。在 $s=-n$ 乘掉零因子后，其余因子积为 $(-1)^nn!$，分子为 $\Gamma(1)=1$，所以留数为 $(-1)^n/n!$。

<details class="background"><summary>教师原页</summary>

![[媒体库/第24课-教师2026-11-04原页06.png]]

上部列递推与极点，下部列正整数阶乘。红叉提醒极点处不能当有限函数值计算。Gamma译伽马；$n!$ 是正整数阶乘，$\Gamma(n+1)$ 而非 $\Gamma(n)$ 等于 $n!$。

</details>

<!-- BANK-7:START -->
#### 教材第七章·题1：连乘积

**原题。** 将下列连乘积用Γ函数表示出来：

(1) $(2n)!!$；(2) $(2n-1)!!$；(3) $(1+\nu)(2+\nu)\cdots(n+\nu)$；(4) $[n(n+1)-\nu(\nu+1)][(n-1)n-\nu(\nu+1)]\cdots[0-\nu(\nu+1)]$。

<details><summary>逐分问解析</summary>

**关键方法：** 递推 $\Gamma(z+1)=z\Gamma(z)$ 将连续乘积变为首尾Gamma之比。

(1) 提出每一项的2：$(2n)!!=2^nn!=2^n\Gamma(n+1)$。

(2) 用 $(2n)!=(2n)!!(2n-1)!!$，得
$$
(2n-1)!!=\frac{\Gamma(2n+1)}{2^n\Gamma(n+1)}
=\frac{2^n\Gamma(n+1/2)}{\sqrt\pi}.
$$
(3) 从 $\Gamma(n+\nu+1)=(n+\nu)\cdots(1+\nu)\Gamma(\nu+1)$，得 $\Gamma(n+\nu+1)/\Gamma(\nu+1)$。

(4) 第 $j$ 项先分解为 $j(j+1)-\nu(\nu+1)=(j-\nu)(j+\nu+1)$，$j=0,\ldots,n$。分别连乘，得到
$$
\frac{\Gamma(n-\nu+1)\Gamma(n+\nu+2)}{\Gamma(-\nu)\Gamma(\nu+1)}
=(-1)^{n+1}\frac{\Gamma(\nu+n+2)}{\Gamma(\nu-n)}.
$$
遇到Gamma极点的参数时，以上比值按极限理解；原有限乘积是关于 $\nu$ 的多项式，可直接代入原积核对。两式均有 $n+1$ 个二次因子。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-1)。

#### 教材第七章·题2：振荡积分

**原题。** 计算下列积分：

(1) $\int_0^\infty x^{-\alpha}\sin x\,dx$，$0<\alpha<2$；$\int_0^\infty x^{-\alpha}\cos x\,dx$，$0<\alpha<1$；

(2) $\int_0^\infty x^{\alpha-1}e^{-x\cos\theta}\cos(x\sin\theta)dx$；$\int_0^\infty x^{\alpha-1}e^{-x\cos\theta}\sin(x\sin\theta)dx$，$\alpha>0,-\pi/2<\theta<\pi/2$。

<details><summary>解析</summary>

**关键方法：** 先合成复指数，用Gamma换元公式，再取实部或虚部。

(1) 先取 $0<\alpha<1$，加入衰减因子 $e^{-\varepsilon x}$，得到
$$
\int_0^\infty x^{-\alpha}e^{-(\varepsilon-i)x}dx
=\Gamma(1-\alpha)(\varepsilon-i)^{\alpha-1}.
$$
令 $\varepsilon\downarrow0$，右边趋于 $\Gamma(1-\alpha)e^{i\pi(1-\alpha)/2}$。分别取虚、实部，得
$$
\int_0^\infty x^{-\alpha}\sin x\,dx
=\Gamma(1-\alpha)\cos\frac{\pi\alpha}{2},
$$
$$
\int_0^\infty x^{-\alpha}\cos x\,dx
=\Gamma(1-\alpha)\sin\frac{\pi\alpha}{2}.
$$
对 $1<\alpha<2$ 的正弦积分，分部积分得 $I=\frac1{\alpha-1}\int_0^\infty x^{1-\alpha}\cos x\,dx$，边界因 $x^{1-\alpha}\sin x$ 在两端趋0而消失。代入已证余弦公式，再用Gamma递推，仍得上式。$\alpha=1$ 时取可去极限 $\pi/2$。题给范围同时保证0端可积、∞端由振荡收敛。

(2) 两个被积式分别是 $x^{\alpha-1}e^{-xe^{-i\theta}}$ 的实部与虚部。因 $\cos\theta>0$，Gamma尺度公式合法，复积分为
$$
\Gamma(\alpha)(e^{-i\theta})^{-\alpha}=\Gamma(\alpha)e^{i\alpha\theta}.
$$
所以两题结果分别为 $\Gamma(\alpha)\cos(\alpha\theta)$、$\Gamma(\alpha)\sin(\alpha\theta)$。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-2)。
<!-- BANK-7:END -->

### 3. 两端都带幂，换用Beta积分

教材定义 $B(p,q)=\int_0^1t^{p-1}(1-t)^{q-1}dt$，条件 $\operatorname{Re}p,\operatorname{Re}q>0$。$p$ 管0端，$q$ 管1端。

例如 $\int_0^1\sqrt{t}/\sqrt{1-t}\,dt$，比较 $p-1=1/2,q-1=-1/2$，故 $p=3/2,q=1/2$。关系式
$$
B(p,q)=\frac{\Gamma(p)\Gamma(q)}{\Gamma(p+q)}
$$
给本题 $B(3/2,1/2)=(\sqrt\pi/2)\sqrt\pi/1=\pi/2$。

关系式的来源：在 $\Gamma(p)\Gamma(q)$ 的二重积分中令 $x=ru,y=r(1-u)$。$r=x+y>0$，$u=x/(x+y)\in(0,1)$，面积元为 $r\,dr\,du$；幂和指数分成 $r^{p+q-1}e^{-r}$ 与 $u^{p-1}(1-u)^{q-1}$，积分就成为 $\Gamma(p+q)B(p,q)$。绝对收敛保证换序合法。

常用换元各写一遍：$t=x/(1+x)$ 把半轴分式积分变为
$$
\int_0^\infty\frac{x^{p-1}}{(1+x)^{p+q}}dx=B(p,q);
$$
$t=\sin^2\theta$、$dt=2\sin\theta\cos\theta d\theta$ 给
$$
\int_0^{\pi/2}\sin^{p-1}\theta\cos^{q-1}\theta d\theta
=\tfrac12B(p/2,q/2).
$$
参数条件仍保留。把 $q=1-p$ 与第23课钥匙孔结果相接，得反射公式 $\Gamma(s)\Gamma(1-s)=\pi/\sin\pi s$，先在带内成立，再延拓至非整数参数。倍乘公式为 $\Gamma(s)\Gamma(s+1/2)=2^{1-2s}\sqrt\pi\Gamma(2s)$；先在 $\operatorname{Re}s>0$ 使用，再按延拓理解，极点处不能当有限数硬代。

<!-- BANK-7:START -->
#### 教材第七章·题4：Beta换元

**原题。** 计算下列积分：

(1) $\int_{-1}^1(1-x)^p(1+x)^qdx$，$\operatorname{Re}p>-1,\operatorname{Re}q>-1$；(2) $\int_0^{\pi/2}\tan^\alpha\theta\,d\theta$、$\int_0^{\pi/2}\cot^\alpha\theta\,d\theta$，$-1<\alpha<1$。

<details><summary>完整解析</summary>

**关键方法：** 换到 $[0,1]$ 后匹配“参数减1”的两个幂次。

(1) 令 $t=(1+x)/2$，则 $1-x=2(1-t),1+x=2t,dx=2dt$，所以
$$
I=2^{p+q+1}\int_0^1t^q(1-t)^pdt
=2^{p+q+1}\frac{\Gamma(p+1)\Gamma(q+1)}{\Gamma(p+q+2)}.
$$
(2) 写 $\tan^\alpha\theta=\sin^\alpha\theta\cos^{-\alpha}\theta$，套三角Beta式，得
$$
I=\frac12B\left(\frac{1+\alpha}2,\frac{1-\alpha}2\right)
=\frac\pi{2\cos(\pi\alpha/2)}.
$$
余切积分换 $\theta\mapsto\pi/2-\theta$ 后与其相同。参数范围保证两端幂均大于 $-1$。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-4)。

#### 教材第七章·题5：三重积分

**原题。** 计算积分 $\iiint_Vx^{\alpha-1}y^{\beta-1}z^{\gamma-1}dx\,dy\,dz$（$\alpha,\beta,\gamma$ 均为正实数），其中积分区域 $V$ 为：(1) 平面 $x=0,y=0,z=0$ 及 $x+y+z=1$ 所包围的体积；(2) 平面 $x=0,y=0,z=0$ 及曲面 $x^p+y^q+z^r=1$ 所包围的体积，$p,q,r$ 均为已知正数。

<details><summary>完整解析</summary>

**关键方法：** 先在单纯形上连续使用Beta积分；幂曲面先换成平面。

(1) 固定 $x,y$ 后，对 $z$ 从0积到 $1-x-y$，得到 $(1-x-y)^\gamma/\gamma$。再令 $y=(1-x)t$，$dy=(1-x)dt$，内层成为
$$
\frac1\gamma(1-x)^{\beta+\gamma}B(\beta,\gamma+1).
$$
最后对 $x$ 积分，得 $B(\alpha,\beta+\gamma+1)B(\beta,\gamma+1)/\gamma$，用Gamma比值约去中间项：
$$
\boxed{I=\frac{\Gamma(\alpha)\Gamma(\beta)\Gamma(\gamma)}{\Gamma(\alpha+\beta+\gamma+1)}.}
$$
(2) 令 $X=x^p,Y=y^q,Z=z^r$，则 $x^{\alpha-1}dx=X^{\alpha/p-1}dX/p$，另两项同理，区域变成 $X,Y,Z\ge0,X+Y+Z\le1$。用(1)得
$$
\boxed{I=\frac{\Gamma(\alpha/p)\Gamma(\beta/q)\Gamma(\gamma/r)}{pqr\,\Gamma(1+\alpha/p+\beta/q+\gamma/r)}.}
$$
令各权重与幂均为1，第一式得到四面体体积 $1/6$，可作检查。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-5)。
<!-- BANK-7:END -->

### 4. psi函数：把分式和变成相邻差

定义 $\psi(s)=\Gamma'(s)/\Gamma(s)$，即Gamma的对数导数。对递推关系作对数求导，得到
$$
\psi(s+1)-\psi(s)=1/s.
$$
例如 $1+1/2+\cdots+1/n=\psi(n+1)-\psi(1)$。相邻差加起来，中间项消去；用 $\psi(1)=-\gamma$ 得 $\psi(n+1)=H_n-\gamma$。$H_n$ 是前 $n$ 个倒数和，$\gamma=\lim(H_n-\ln n)$ 为欧拉常数。参数求导题会用到这些式子，适用点应避开极点。

<!-- BANK-7:START -->
#### 教材第七章·题3：psi关系

**原题。** 设 $\psi(z)=\frac d{dz}\ln\Gamma(z)=\Gamma'(z)/\Gamma(z)$，证明：

(1) $\psi(z+1)=1/z+\psi(z)$；(2) $\psi(z+n)-\psi(z)=1/z+1/(z+1)+\cdots+1/(z+n-1)$；(3) $\psi(1-z)-\psi(z)=\pi\cot\pi z$；(4) $2\psi(2z)-\psi(z)-\psi(z+1/2)=2\ln2$。

<details><summary>逐项证明</summary>

**关键方法：** 乘积公式先取对数导数，有限差再逐项相加。

(1) 对 $\Gamma(z+1)=z\Gamma(z)$ 两边取对数导数，得到 $\psi(z+1)=1/z+\psi(z)$。

(2) 将(1)中的 $z$ 依次换为 $z,z+1,\ldots,z+n-1$，两边相加，中间psi项相消，即得原式。

(3) 对反射公式 $\Gamma(z)\Gamma(1-z)=\pi/\sin\pi z$ 取对数导数，左边为 $\psi(z)-\psi(1-z)$，右边为 $-\pi\cot\pi z$，移项即得。

(4) 对倍乘公式 $\Gamma(z)\Gamma(z+1/2)=2^{1-2z}\sqrt\pi\Gamma(2z)$ 取对数导数：$\psi(z)+\psi(z+1/2)=-2\ln2+2\psi(2z)$。整理即得。各式先在无极点的适用开域证明，其余参数按亚纯恒等式理解，避免在极点取有限值。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-3)。

#### 教材第七章·题6：级数和

**原题。** 求下列无穷级数之和：(1) $\sum_{n=1}^\infty1/[n(4n^2-1)]$；(2) $\sum_{n=-\infty}^\infty1/(n^2+1)^2$。

<details><summary>完整解析</summary>

**关键方法：** 第一题先拆有限和；第二题对已知参数和公式求导。

(1) 先验证 $1/[n(4n^2-1)]=-1/n+1/(2n-1)+1/(2n+1)$。前 $N$ 项和为
$$
-H_N+(H_{2N}-\tfrac12H_N)+(H_{2N+1}-\tfrac12H_N-1)
=H_{2N}+H_{2N+1}-2H_N-1.
$$
由 $H_N-\ln N\to\gamma$，极限为 $2\ln2-1$。

(2) 教材的参数和 $S(a)=\sum_{n\in\mathbb Z}(n^2+a^2)^{-1}=\pi\coth(\pi a)/a$，$a>0$。在 $a=1$ 附近导数级数可由 $C/(1+n^4)$ 控制，故可逐项求导。由 $S'(a)=-2a\sum(n^2+a^2)^{-2}$，得
$$
\sum_{n\in\mathbb Z}\frac1{(n^2+1)^2}
=-\frac12S'(1)
=\frac\pi2\coth\pi+\frac{\pi^2}{2\sinh^2\pi}.
$$
这里 $\coth x=\cosh x/\sinh x$。

</details>

[本题原页与全章题册](第七章教材习题-原题与完整解答.html#ch7-6)。
<!-- BANK-7:END -->

### 5. 做题带练与变式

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

### 学后短回想

指数尾部认Gamma，幂指数加1才是参数；两端幂认Beta，两参数分别加1。先写收敛条件，再换元与递推。负参数使用延拓，整数非正点是极点。分式和或Gamma导数试psi相邻差。

### 来源依据

教师11月4日5—7页、11月6日1—2页；教材§7.1—7.4。无穷乘积与大参数渐近后置；第七章题1—6已全部随对应知识列答；乘积/渐近专节仍待单独理论审查。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。


## 第25课：Laplace变换与初值问题

关联：[[课程脉络]]；前置：实积分、线性微分方程；需要的代数与卷积在本课解释。核心：[[Laplace变换与初值方程]]。

<a id="route-25"></a>
<!-- EXAM-FOCUS-25:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 写变换和全部初值，解像函数，再反变换并代回原问题。

**教材题目对应：** 第8章题1—8，电路原图在题5。查题见[[第八章教材习题-原题与完整解答|第8章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 为什么要变换：先看一道带初值的方程

求 $y''+y=1$，$y(0)=y'(0)=0$。直接求函数也能做；Laplace法的目的，是把求导变成关于一个新变量的代数式，解出以后再换回时间函数。

教材定义 $F(p)=\mathcal L[f](p)=\int_0^\infty e^{-pt}f(t)dt$。$t$ 为积分变量，$p$ 为保留下的复参数，$F$ 叫像函数。时间有单位时，$p$ 的单位为时间倒数。常用存在条件是分段连续或局部可积，且充分大时 $|f(t)|\le Me^{\sigma_0t}$；则 $\operatorname{Re}p>\sigma_0$ 内绝对收敛。

先积 $f=1$：$\int_0^T e^{-pt}dt=(1-e^{-pT})/p$，在 $\operatorname{Re}p>0$ 令 $T\to\infty$，得到 $\mathcal L[1]=1/p$。原积分收敛域要与右边分式的延拓域分开。

### 2. 导数公式：0端边界项就是初值

令 $Y=\mathcal L[y]$。分部积分给
$$
\begin{aligned}
&\mathcal L[y']\\
&=[e^{-pt}y(t)]_0^\infty +p\int_0^\infty e^{-pt}y(t)dt\\
&=pY-y(0+).
\end{aligned}
$$
取足够靠右的半平面使无穷远边界项消失；0端要减去。再对 $y'$ 用一次，
$$
\begin{aligned}
&\mathcal L[y'']\\
&=p(pY-y(0+))-y'(0+)\\
&=p^2Y-py(0+)-y'(0+).
\end{aligned}
$$
函数及相关导数应满足积分存在、分部积分合法的条件。

因此入口题变成 $(p^2+1)Y=1/p$，即 $Y=1/[p(p^2+1)]$。设
$$
Y=\frac A p+\frac{Bp+C}{p^2+1}.
$$
同乘分母，$1=A(p^2+1)+p(Bp+C)$，比较系数得 $A=1,B=-1,C=0$，所以 $Y=1/p-p/(p^2+1)$。按下表反变换，$y=1-\cos t$。代回 $y''+y=1$、两初值均满足。

<details class="background"><summary>教师原页</summary>

![[媒体库/第25课-教师2026-11-06原页07.png]]

上部正是 $f'\mapsto pF-f(0)$，下部把时域积分对应到像函数除以 $p$。Laplace为拉普拉斯；Heaviside为亥维赛阶跃。教师主段材料缺页，本课定义、反变换与完整解题步骤由教材补齐。

</details>

### 3. 母式与两种平移，各自改变什么

| 时间函数 | 像函数（足够靠右半平面） |
| --- | --- |
| $1,t^n$ | $1/p,n!/p^{n+1}$，$n=0,1,\ldots$ |
| $e^{bt}$ | $1/(p-b)$，$\operatorname{Re}p>\operatorname{Re}b$ |
| $\cos\omega t,\sin\omega t$ | $p/(p^2+\omega^2),\omega/(p^2+\omega^2)$，实 $\omega$ |
| $t^{\alpha-1}$ | $\Gamma(\alpha)/p^\alpha$，$\operatorname{Re}\alpha>0$，右半平面取一致幂支 |

第一种：乘 $e^{bt}$ 后，积分核成为 $e^{-(p-b)t}$，所以像函数为 $F(p-b)$。第二种：延迟 $a\ge0$，用教材阶跃 $\eta(t-a)$，在 $t<a$ 为0、$t>a$ 为1。令 $\tau=t-a$，则
$$
\mathcal L[\eta(t-a)f(t-a)]=e^{-ap}F(p).
$$
例如 $\eta(t-2)(t-2)$ 的像为 $e^{-2p}/p^2$。若原函数是 $\eta(t-2)t$，先写 $t=(t-2)+2$，像为 $e^{-2p}(1/p^2+2/p)$。整段波形连自变量一起延迟。

<!-- BANK-8:START -->
#### 教材第八章·题1：正变换

**原题。** 求下列函数的Laplace换式：

(1) $t^n,n=0,1,2,\ldots$；(2) $t^\alpha,\operatorname{Re}\alpha>-1$；(3) $e^{\lambda t}\sin\omega t,\lambda>0,\omega>0$；(4) $\sin\omega t/t,\omega>0$；(5) $(1-\cos\omega t)/t^2,\omega>0$；(6) $\int_t^\infty(\cos\tau/\tau)d\tau$。

<details><summary>逐分问解析</summary>

**关键方法：** 幂函数用Gamma换元；含除以 $t$ 的式子可对频率参数求导后积分回来。

(1)(2) 在定义积分中令 $u=pt$，或先对正实 $p$ 换元再解析延拓，得
$$
\mathcal L[t^n]=\frac{n!}{p^{n+1}},\qquad
\mathcal L[t^\alpha]=\frac{\Gamma(\alpha+1)}{p^{\alpha+1}},\quad\operatorname{Re}p>0.
$$
复幂在右半平面固定对数分支。

(3) 指数平移给 $\omega/[(p-\lambda)^2+\omega^2]$，$\operatorname{Re}p>\lambda$。

(4) 记像函数 $F(p,\omega)$。对 $\omega$ 求导，原函数变成 $\cos\omega t$，所以 $F_\omega=p/(p^2+\omega^2)$；又 $F(p,0)=0$，从0积分得 $F=\arctan(\omega/p)$。右半平面选取随 $\omega$ 连续、在0为0的分支。

(5) 对 $\omega$ 求导后为题(4)，且0频率时为0，故
$$
F=\int_0^\omega\arctan(v/p)dv
=\omega\arctan(\omega/p)-\frac p2\log(1+\omega^2/p^2).
$$
(6) 先交换截断积分，再按极限处理尾部，可写
$$
pF=\int_0^\infty\frac{1-e^{-p\tau}}\tau\cos\tau\,d\tau.
$$
对 $p$ 求导得 $\partial_p(pF)=\int_0^\infty e^{-p\tau}\cos\tau d\tau=p/(p^2+1)$。在正实 $p\downarrow0$ 时该积分表达式趋0，积分常数为0，所以 $F=\log(1+p^2)/(2p)$，再延拓到右半平面。对数选该域中的连续分支。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-1)。

#### 教材第八章·题2：周期函数的变换

**原题。** 若 $f(t)$ 为周期函数，周期为 $a$，即 $f(t+a)=f(t)$，如果 $f(t)\eta(t)$ 的Laplace变换存在，证明像函数为 $F(p)=[1-e^{-ap}]^{-1}\int_0^ae^{-pt}f(t)dt$。

<details><summary>证明</summary>

**关键方法：** 把半轴分成一段段周期，每段移回 $[0,a]$。

在绝对收敛半平面，
$$
F=\sum_{n=0}^\infty\int_{na}^{(n+1)a}e^{-pt}f(t)dt.
$$
每段令 $u=t-na$，周期性给 $f(u+na)=f(u)$，故第 $n$ 段等于 $e^{-nap}\int_0^ae^{-pu}f(u)du$。几何因子求和为 $1/(1-e^{-ap})$，得到所证公式。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-2)。

#### 教材第八章·题3：绝对正弦与锯齿函数

**原题。** 求下列函数的Laplace换式：(1) $|\sin\omega t|,\omega>0$；(2) $t-a[t/a],a>0$。

<details><summary>完整解析</summary>

**关键方法：** 先确定一周期内的表达式，再使用题2。

(1) 周期 $T=\pi/\omega$，在 $[0,T]$ 内就是 $\sin\omega t$。积分得 $\int_0^Te^{-pt}\sin\omega tdt=\omega(1+e^{-pT})/(p^2+\omega^2)$，所以
$$
F=\frac\omega{p^2+\omega^2}\coth\frac{\pi p}{2\omega}.
$$
(2) $[t/a]$ 为向下取整，一周期 $0\le t<a$ 内函数为 $t$。分部积分得 $\int_0^ate^{-pt}dt=[1-(1+ap)e^{-ap}]/p^2$。除 $1-e^{-ap}$，得到
$$
F=\frac1{p^2}-\frac a{p(e^{ap}-1)}.
$$

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-3)。
<!-- BANK-8:END -->

### 4. 积分、卷积和实际初值题

从0积起对应 $\mathcal L[\int_0^t f(\tau)d\tau]=F(p)/p$。两函数的卷积定义为
$$
(f*g)(t)=\int_0^tf(\tau)g(t-\tau)d\tau.
$$
$\tau$ 逐个记录过去时刻，$t-\tau$ 记录其余时间间隔。对 $\tau\ge0,t-\tau\ge0$ 换序，指数拆成两因子，得到 $\mathcal L[f*g]=FG$；使用时需绝对收敛保证换序。

例如像函数是两个难合并的已知像的乘积时，可直接把反变换写成卷积。方程、初值变换后先解 $Y$，再选部分分式、平移、卷积或下一节的反演。

教师RL算例 $L i'+Ri=E_0,i(0)=i_0$，变换为 $(Lp+R)I=E_0/p+Li_0$，整理成
$$
I=\frac{E_0/R}{p}+\frac{i_0-E_0/R}{p+R/L}.
$$
故 $i=E_0/R+(i_0-E_0/R)e^{-Rt/L}$。初值为 $i_0$，长时间趋 $E_0/R$，衰减时间尺度为 $L/R$。

<!-- BANK-8:START -->
#### 教材第八章·题4：反变换

**原题。** 求下列Laplace换式的原函数：

(1) $a^3/[p(p+a)^3]$；(2) $\omega/[p(p^2+\omega^2)],\omega>0$；(3) $(4p-1)/[(p^2+p)(4p^2-1)]$；(4) $(p^2+\omega^2)/(p^2-\omega^2)^2,\omega>0$；(5) $e^{-p\tau}/p^2,\tau>0$；(6) $e^{-ap}/[p(1-e^{-ap})],a>0$。

<details><summary>逐分问解析</summary>

**关键方法：** 有理式先分式；指数 $e^{-ap}$ 单独处理延迟。

(1) 拆为 $1/p-1/(p+a)-a/(p+a)^2-a^2/(p+a)^3$，所以 $f=1-e^{-at}(1+at+a^2t^2/2)$。

(2) 写成 $\omega^{-1}[1/p-p/(p^2+\omega^2)]$，得到 $(1-\cos\omega t)/\omega$。

(3) 拆为 $1/p+5/[3(p+1)]+1/[3(p-1/2)]-3/(p+1/2)$，得到 $1+\tfrac53e^{-t}+\tfrac13e^{t/2}-3e^{-t/2}$。分式系数可分别乘去对应简单因子后代根，通分可检查。

(4) 因 $\mathcal L[\cosh\omega t]=p/(p^2-\omega^2)$，对 $p$ 求导再取负号，得到题给式，所以原函数为 $t\cosh\omega t$。

(5) 原函数为 $(t-\tau)\eta(t-\tau)$。

(6) 先展开 $e^{-ap}/(1-e^{-ap})=\sum_{n=1}^\infty e^{-nap}$，每项除 $p$ 对应 $\eta(t-na)$。因此 $f=\sum_{n\ge1}\eta(t-na)$，即非跳点处为 $[t/a]$。正 $t$ 处只有有限项非零。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-4)。

#### 教材第八章·题5：电路与积分方程

**原题。** 利用Laplace变换求解下列微分方程（组）或积分方程：(1) 如图8.8所示，已知 $i(0)=0,q(0)=0$，求 $i(t)$；(2) 如图8.9所示，已知 $i(0)=0,q(0)=0$，求 $i(t)$；(3) $y(t)=a\sin t-2\int_0^ty(\tau)\cos(t-\tau)d\tau$；(4) $f(t)+2\int_0^tf(\tau)\cos(t-\tau)d\tau=9e^{2t}$。

![[媒体库/第八章习题5-原电路图.png]]

<details><summary>完整解析</summary>

**关键方法：** 先按原图写电路方程；积分中的卷积变成像函数乘积。

(1) 图8.8为串联LC。电荷满足 $q'=i$，回路方程 $Li'+q/C=E_0\sin\omega t$。零初值变换后 $LpI+I/(Cp)=E_0\omega/(p^2+\omega^2)$。设 $\Omega^2=1/(LC)$，得到
$$
I=\frac{E_0\omega p}{L(p^2+\omega^2)(p^2+\Omega^2)}.
$$
当 $\omega\ne\Omega$，拆成两个余弦母式：
$$
i=\frac{E_0\omega}{L(\Omega^2-\omega^2)}(\cos\omega t-\cos\Omega t).
$$
共振 $\omega=\Omega$ 时取极限，得 $i=E_0t\sin\Omega t/(2L)$。初电流为0，初电流导数也为0，与原回路在0的电压一致。

(2) 图8.9为电感串联并联RC。$v=q/C$ 是并联支路电压，$i=Cv'+v/R$，$Li'+v=E$。零初值变换给 $I=(Cp+1/R)V$、$LpI+V=E/p$，所以
$$
I=\frac{E(Cp+1/R)}{p[LCp^2+(L/R)p+1]}.
$$
记 $\beta=1/(2RC),\Omega^2=1/(LC),d^2=\Omega^2-\beta^2$。当 $d^2>0$，分式反演得
$$
i=\frac ER+e^{-\beta t}\left[-\frac ER\cos dt+E\left(\frac1L-\frac\beta R\right)\frac{\sin dt}{d}\right].
$$
$d=0$ 时用 $\sin(dt)/d\to t$；$d^2<0$ 时令 $h=\sqrt{\beta^2-\Omega^2}$，将 $\cos dt,\sin(dt)/d$ 换为 $\cosh ht,\sinh(ht)/h$。检查 $i(0)=0,i'(0)=E/L,i(\infty)=E/R$。

(3) 卷积变换得 $Y=a/(p^2+1)-2Yp/(p^2+1)$，所以 $Y=a/(p+1)^2$，$y=at e^{-t}$。

(4) 同理 $F[1+2p/(p^2+1)]=9/(p-2)$，故 $F=9(p^2+1)/[(p-2)(p+1)^2]=5/(p-2)+4/(p+1)-6/(p+1)^2$，原函数 $f=5e^{2t}+4e^{-t}-6te^{-t}$。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-5)。
<!-- BANK-8:END -->

### 5. 普遍反演：积分线要在所有奇性的右边

当 $F$ 满足相应反演条件，教材给
$$
f(t)=\frac1{2\pi i}\int_{c-i\infty}^{c+i\infty}F(p)e^{pt}dp,
$$
$c$ 取在收敛半平面内，竖线向上。$t>0$ 时通常向左闭合，前提是补弧贡献能消失；然后算 $F(p)e^{pt}$ 的留数。分支切线仍须分别处理两岸。在跳跃点，标准对称反演给左右极限的平均值；使用阶跃表示时单点约定要注明。

<!-- BANK-8:START -->
#### 教材第八章·题6：用变换求实积分

**原题。** 利用Laplace变换计算：(1) $\int_0^\infty(e^{-ax}-e^{-bx})\cos(cx)/x\,dx,a,b,c>0$；(2) $\int_0^\infty(1-\cos bx)/x^2dx,b>0$；(3) $\int_0^\infty\sin(xt)/[x(x^2+1)]dx$。

<details><summary>逐分问解析</summary>

**关键方法：** 对参数求导使积分变成基本变换，再用零参数值定常数。

(1) 对 $b$ 求导，得到 $\int_0^\infty e^{-bx}\cos cx\,dx=b/(b^2+c^2)$。在 $b=a$ 时原积分0，从 $a$ 积到 $b$，结果为 $\tfrac12\log[(b^2+c^2)/(a^2+c^2)]$。

(2) 对 $b$ 求导后为 $\int_0^\infty\sin bx/x\,dx=\pi/2$，而 $b=0$ 时为0，得 $\pi b/2$。可先加指数衰减再取极限，保证求导步骤的端点处理合法。

(3) 记 $I(t)$。当 $t\ge0$，$I'(t)=\int_0^\infty\cos xt/(1+x^2)dx=\pi e^{-t}/2$，且 $I(0)=0$，所以 $I(t)=\pi(1-e^{-t})/2$。负 $t$ 时用奇性延伸为 $\tfrac\pi2\operatorname{sgn}(t)(1-e^{-|t|})$。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-6)。

#### 教材第八章·题7：普遍反演公式

**原题。** 用普遍反演公式求下列Laplace换式的原函数：(1) $p/(p^2-\omega^2),\omega>0$；(2) $e^{-p\tau}/(p^4+4\omega^4),\tau>0,\omega>0$；(3) $e^{-ap}/p,a>0$；(4) $\cosh[(l-x)\sqrt p]/[p\cosh(l\sqrt p)],0<x<l$。

<details><summary>逐分问反演</summary>

**关键方法：** 对 $e^{pt}F(p)$ 求留数；延迟先判断 $t$ 与延迟时间的大小。

(1) 在 $\pm\omega$ 的留数各为 $e^{\pm\omega t}/2$，和为 $\cosh\omega t$。

(2) 先将指数合成 $e^{p(t-\tau)}$。$t<\tau$ 向右闭合，无极点，结果0；$t>\tau$ 向左闭合，四个简单极点 $p=\pm\omega\pm i\omega$ 各贡献 $e^{p(t-\tau)}/(4p^3)$。配对共轭项，得到
$$
f=\eta(t-\tau)\frac{\sin[\omega(t-\tau)]\cosh[\omega(t-\tau)]-\cos[\omega(t-\tau)]\sinh[\omega(t-\tau)]}{4\omega^3}.
$$
分子在小时间的首项为 $\tfrac23\omega^3(t-\tau)^3$，故原函数从 $(t-\tau)^3/6$ 开始，与像函数 $p^{-4}$ 对应。

(3) 同样按 $t-a$ 选闭合方向；$t>a$ 包住0，留数1，$t<a$ 为0，所以原函数为 $\eta(t-a)$。

(4) 根号在分子分母的偶函数中消去，像函数是 $p$ 的单值亚纯函数。极点为0和 $p=-k_n^2$，$k_n=(n+1/2)\pi/l$。0处留数1；其余留数由分母求导得 $-2\sin(k_nx)/(lk_n)$。因此
$$
f(x,t)=1-\frac2l\sum_{n=0}^\infty\frac{\sin(k_nx)}{k_n}e^{-k_n^2t},\quad t>0.
$$
这也满足 $f_t=f_{xx}$、$f(0,t)=1,f_x(l,t)=0$，内部初值0，提供独立检查。对每个 $t>0$ 级数绝对收敛。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-7)。

#### 教材第八章·题8：级数和

**原题。** 求下列无穷级数之和：

(1) $\sum_{n=0}^\infty(-1)^n/(3n+1)$；(2) $\sum_{n=0}^\infty(-1)^n/(4n+1)$；(3) $\sum_{n=0}^\infty(-1)^n/[(3n+1)(3n+2)(3n+3)]$；(4) $\sum_{n=0}^\infty1/[(3n+1)(3n+2)(3n+3)]$。

<details><summary>逐分问解析</summary>

**关键方法：** 把分母写成 $[0,1]$ 上的幂积分，求和后只剩有理积分。

(1) $1/(3n+1)=\int_0^1x^{3n}dx$，先在 $r<1$ 对 $(-r)^n$ 求和，再由Abel极限到1，得 $\int_0^1dx/(1+x^3)=\ln2/3+\pi/(3\sqrt3)$。

(2) 同样得到 $\int_0^1dx/(1+x^4)=\pi/(4\sqrt2)+\ln(1+\sqrt2)/(2\sqrt2)$。可分解 $1+x^4=(x^2+\sqrt2x+1)(x^2-\sqrt2x+1)$ 后积分。

(3) $1/[(3n+1)(3n+2)(3n+3)]=\tfrac12\int_0^1x^{3n}(1-x)^2dx$。故和为 $\tfrac12\int_0^1(1-x)^2/(1+x^3)dx$。分别用
$$
\int_0^1\frac{dx}{1+x^3}=\frac{\ln2}3+\frac\pi{3\sqrt3},\quad
\int_0^1\frac{x\,dx}{1+x^3}=-\frac{\ln2}3+\frac\pi{3\sqrt3},\quad
\int_0^1\frac{x^2dx}{1+x^3}=\frac{\ln2}3,
$$
合并得到 $2\ln2/3-\pi/(6\sqrt3)$。

(4) 本题原分子为1。非负项换序后，和为 $\tfrac12\int_0^1(1-x)^2/(1-x^3)dx=\tfrac12\int_0^1(1-x)/(1+x+x^2)dx$。写 $1-x=-\tfrac12(2x+1)+\tfrac32$，积分得 $\pi/(4\sqrt3)-\tfrac14\ln3$。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-8)。
<!-- BANK-8:END -->

### 6. 练习与答案

1. 反变换 $1/(p+2)^3$。
2. 反变换 $e^{-3s}/(p^2+4)$。
3. 解 $y'+2y=0,y(0)=3$。

<details><summary>完整答案</summary>

1. $t^2e^{-2t}/2$。
2. $\tfrac12\eta(t-3)\sin[2(t-3)]$；系数 $1/2$ 来自正弦母式的分子应是2。
3. $pY-3+2Y=0$，故 $Y=3/(p+2)$，$y=3e^{-2t}$。

</details>

### 学后短回想

先写 $Y$ 与全部初值项，代数解出，再反变换。$e^{bt}$ 对应像平移，时延对应 $e^{-ap}$；卷积对应像的乘积。反演留数针对 $F(p)e^{pt}$，并查竖线、闭合方向、弧极限。最后代原方程和初值。

### 来源依据

教师11月6日2—7页只含引入与部分性质；教材§8.1—8.5及章末题补主线。原电路动机按一般符号整理；本课其余练习自编。第八章原图电路、级数和及题1—8已随对应知识编入。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。


## 第26课：常微分方程级数解与Frobenius法

关联：[[课程脉络]]；前置：第17课与二阶求导。核心：[[Frobenius级数解]]。

<a id="route-26"></a>
<!-- EXAM-FOCUS-26:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 规范化判点，设级数，先算指标再逐项递推并找两支解。

**教材题目对应：** 第9章题1—3。查题见[[第九章教材习题-原题与完整解答|第9章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 先把幂级数当成待定系数：解 $y''+y=0$

设 $y=a_0+a_1x+a_2x^2+a_3x^3+\cdots$。逐项求导两次，$y''=2a_2+6a_3x+12a_4x^2+\cdots$。代入方程，同次幂的系数必须相消：
$$
\begin{aligned}
&2a_2+a_0\\
&=0,\\
&6a_3+a_1\\
&=0,\\
&12a_4+a_2\\
&=0,\ldots.
\end{aligned}
$$
依次得 $a_2=-a_0/2,a_3=-a_1/6,a_4=a_0/24$，所以
$$
\begin{aligned}
&y\\
&=a_0(1-x^2/2!+x^4/4!-\cdots)\\
&\quad+a_1(x-x^3/3!+\cdots).
\end{aligned}
$$
这是 $a_0\cos x+a_1\sin x$，其中 $a_0=y(0),a_1=y'(0)$。本课要把这种逐项配系数的方法，推广到不认识闭式解的方程。

### 2. 统一下标：让各项都写成 $x^n$

$y''=\sum_{k=2}^\infty k(k-1)a_kx^{k-2}$。令 $n=k-2$，则 $k=n+2$，起点 $k=2$ 对应 $n=0$，得到
$$
y''=\sum_{n=0}^\infty(n+2)(n+1)a_{n+2}x^n.
$$
因此入口题统一递推为 $a_{n+2}=-a_n/[(n+2)(n+1)]$。偶数由 $a_0$ 决定，奇数由 $a_1$ 决定。

先将一般方程除成 $y''+P(x)y'+Q(x)y=0$。$P,Q$ 在中心解析，叫常点，可设普通幂级数；定理保证初值给唯一局部解析解。可保证的收敛范围受系数奇点限制，具体某支解可能延伸更远。

<!-- BANK-9:START -->
#### 教材第九章·题1：由两解反求方程

**原题。** 求二阶线性常微分方程，使其解为：

(1) $w_1=z,w_2=e^z$；(2) $w_1=e^{1/z},w_2=e^{-2/z}$；(3) $w_1=\cos(a/z),w_2=\sin(a/z)$；(4) $w_1=z^2/(z^2-1),w_2=z/(z^2-1)$。

<details><summary>逐分问解析</summary>

**关键方法：** 由两解解出 $w''+Pw'+Qw=0$ 的系数；有共同因子或复合变量时先换元。

通式为 $P=-W'/W,Q=(w_1'w_2''-w_1''w_2')/W$，$W=w_1w_2'-w_1'w_2$，适用于 $W\ne0$ 的局部区域。

(1) $W=(z-1)e^z$，所以 $P=-z/(z-1),Q=1/(z-1)$，可写
$$
(z-1)w''-zw'+w=0.
$$
(2) 令 $t=1/z$，两解在 $t$ 中为 $e^t,e^{-2t}$，满足 $W_{tt}+W_t-2W=0$。链式法则给 $W_t=-z^2w',W_{tt}=z^4w''+2z^3w'$，所以
$$
z^4w''+(2z^3-z^2)w'-2w=0.
$$
(3) 同一换元后，$W_{tt}+a^2W=0$，所以 $z^4w''+2z^3w'+a^2w=0$。两支独立要求 $a\ne0$；$a=0$ 时题给第二函数为0，不能当作独立第二解。

(4) 令 $v=(z^2-1)w$，两解变为 $z^2,z$，满足 $z^2v''-2zv'+2v=0$。将 $v'=2zw+(z^2-1)w'$、$v''=2w+4zw'+(z^2-1)w''$ 代入，得到
$$
z^2(z^2-1)w''+2z(z^2+1)w'-2w=0.
$$
每题可将原两函数逐一代回核对；首项系数为0的点需作为方程奇点单独看待。

</details>

[本题原页与全章题册](第九章教材习题-原题与完整解答.html#ch9-1)。

#### 教材第九章·题2：常点的两个级数解

**原题。** 求下列方程在 $z=0$ 邻域内的两个幂级数解：

(1) $w''-z^2w=0$；(2) $w''-zw=0$；(3) $(z^2-1)w''+zw'-w=0$；(4) $(1+z+z^2)w''+2(1+2z)w'+2w=0$。

<details><summary>逐分问解析</summary>

**关键方法：** 统一成 $z^n$ 后比较系数，分别取 $a_0=1,a_1=0$ 与 $a_0=0,a_1=1$。

以下空乘积为1。

(1) 设 $w=\sum a_nz^n$，比较0、1次项先得 $a_2=a_3=0$；之后 $(n+4)(n+3)a_{n+4}=a_n$。两支为
$$
w_1=\sum_{k=0}^\infty\frac{z^{4k}}{\prod_{j=1}^k(4j)(4j-1)},\quad
w_2=\sum_{k=0}^\infty\frac{z^{4k+1}}{\prod_{j=1}^k(4j)(4j+1)}.
$$
例如 $w_1=1+z^4/12+\cdots,w_2=z+z^5/20+\cdots$，均为整函数。

(2) $a_2=0$，递推 $(n+3)(n+2)a_{n+3}=a_n$，故
$$
w_1=\sum_{k=0}^\infty\frac{z^{3k}}{\prod_{j=1}^k(3j)(3j-1)},\quad
w_2=\sum_{k=0}^\infty\frac{z^{3k+1}}{\prod_{j=1}^k(3j)(3j+1)}.
$$
首项分别 $1+z^3/6+\cdots,z+z^4/12+\cdots$，均全平面收敛。

(3) 系数比较给 $(n+2)(n+1)a_{n+2}=(n^2-1)a_n$。奇支取 $w_1=z$；偶支取 $a_0=1$，得到
$$
w_2=\sqrt{1-z^2}=\sum_{k=0}^\infty\binom{1/2}k(-z^2)^k,
\quad |z|<1.
$$
首项 $1-z^2/2-z^4/8-\cdots$。代回可直接验证。

(4) 令 $q=1+z+z^2$，注意 $(qw)''=qw''+2q'w'+q''w$，恰为左端。故 $qw=A+Bz$，两支可取 $1/q,z/q$。用 $1/q=(1-z)/(1-z^3)=\sum_{k\ge0}(z^{3k}-z^{3k+1})$，得到两个所求级数，均在 $|z|<1$ 收敛。

</details>

[本题原页与全章题册](第九章教材习题-原题与完整解答.html#ch9-2)。
<!-- BANK-9:END -->

### 3. 正则奇点：为什么多乘一个 $x^r$

例如 $x^2y''+xy'-y=0$，普通幂级数未必装得下 $1/x$ 这种解。若标准式中的 $xP(x),x^2Q(x)$ 在0解析，0叫正则奇点，改设
$$
y=x^r(a_0+a_1x+\cdots),\qquad a_0\ne0.
$$
先取 $x>0$ 说明步骤；复平面时要固定 $x^r$ 分支。对 $x^2y''+xp(x)y'+q(x)y=0$，$p,q$ 解析，最低幂 $x^r$ 的系数来自
$$
\begin{aligned}
&x^2y'':r(r-1)a_0,\\
&xp y':p_0r a_0,\\
&qy:q_0a_0.
\end{aligned}
$$
系数和为0且 $a_0\ne0$，得到指标方程 $I(r)=r(r-1)+p_0r+q_0=0$。先用它定起始幂，再比较更高次幂求递推。

若 $p=\sum p_kx^k,q=\sum q_kx^k$，配 $x^{r+n}$ 得
$$
\begin{aligned}
&I(r+n)a_n\\
&=-\sum_{k=1}^n[p_k(r+n-k)+q_k]a_{n-k}.
\end{aligned}
$$
若某步 $I(r+n)=0$，先查右边能否相容，不能除0。标准式连 $xP,x^2Q$ 都不解析时，是非正则奇点，需其他方法。

<details class="background"><summary>教师原页</summary>

![[媒体库/第26课-教师2026-11-13原页02.png]]

上方斜线表示把所有幂次统一为同一 $x^{r+n}$，中间框出最低次指标方程，下部讨论 $r+n$ 是否撞上另一指标根。Frobenius译弗罗贝尼乌斯，即正则奇点附近的“幂因子乘幂级数”方法。

</details>

### 4. 第二个解：实际递推决定是否需要对数

入口例的指标根为 $1,-1$，直接得到 $x,1/x$，虽差整数仍无对数。$x^2y''+xy'=0$ 的指标为重根0，直接积分 $(xy')'=0$ 得 $1,\ln x$ 两支。

一般根差非整数时可得两支Frobenius解；重根需要对数第二支；正整数根差时，较小根的递推可能受阻，第二支可能含 $y_1\ln x$，是否出现看递推。

已有一支 $y_1$ 时可降阶：设 $y_2=y_1v$，代入标准方程，已满足方程的 $v$ 项消失，余下 $y_1v''+(2y_1'+Py_1)v'=0$。令 $w=v'$ 解一阶方程，得 $w=Ce^{-\int Pdx}/y_1^2$，所以
$$
y_2=y_1\int\frac{e^{-\int Pdx}}{y_1^2}dx.
$$
在 $y_1\ne0$ 的局部区间使用，再核对独立性。教材原题要求两幂级数而实际需要对数时，解析中写清这一点。

<!-- BANK-9:START -->
#### 教材第九章·题3：正则奇点与对数第二支

**原题。** 求下列方程在 $z=0$ 邻域内的两个幂级数解：

(1) $z^2(1-z)w''+z(1-3z)w'-(1+z)w=0$；(2) $9z^2w''-15zw'+(36z^4+7)w=0$；(3) $zw''-zw'+w=0$；(4) $zw''+(z-1)w'+w=0$。

<details><summary>逐分问解析</summary>

**关键方法：** 最低幂给指标，递推遇到零分母先检查相容性；需要时用降阶求对数支。

(1) 设 $w=z^r\sum a_nz^n$，最低幂给 $r^2-1=0$。后续递推为 $[(n+r)^2-1]a_n=(n+r)^2a_{n-1}$。取 $r=1,a_0=1$，逐项连乘得 $a_n=2(n+1)/(n+2)$；另一支直接取 $z^{-1}$。所以
$$
w_1=\sum_{n=0}^\infty\frac{2(n+1)}{n+2}z^{n+1},\quad
w_2=z^{-1},\qquad0<|z|<1.
$$
对 $r=-1$，递推在 $n=2$ 为 $0=0$，相容，故整数根差并未迫使出现对数。

(2) 指标方程 $(3r-1)(3r-7)=0$，两根 $1/3,7/3$。递推每次跨4项：$[9(r+n)^2-24(r+n)+7]a_n=-36a_{n-4}$。选其他三个起始系数为0，依次得到
$$
w_1=z^{1/3}\sum_{k=0}^\infty\frac{(-1)^kz^{4k}}{(2k)!}=z^{1/3}\cos z^2,
$$
$$
w_2=z^{7/3}\sum_{k=0}^\infty\frac{(-1)^kz^{4k}}{(2k+1)!}=z^{1/3}\sin z^2.
$$
在去心邻域中固定 $z^{1/3}$ 分支。

(3) 一支为 $w_1=z$。规范式 $P=-1$，降阶式给 $w_2=z\int e^z/z^2dz$。将 $e^z/z^2=z^{-2}+z^{-1}+\sum_{n\ge2}z^{n-2}/n!$ 逐项积分，可取独立第二支
$$
w_2=1-z\log z-\sum_{n=2}^\infty\frac{z^n}{(n-1)n!}.
$$
对数来自被积式的 $z^{-1}$ 项。固定局部对数分支；无法给出两支独立的普通Taylor级数。

(4) 指标根0、2。常规幂级数比较给 $a_1=a_0$，下一步要求 $a_1=0$，因此 $a_0=0$，只剩从 $z^2$ 开始的一支 $w_1=z^2e^{-z}$。用 $P=1-1/z$ 降阶，
$$
w_2=w_1\int e^z/z^3dz.
$$
将被积式展开并积分、吸收 $w_1$ 的倍数后，可取
$$
w_2=1+z-z^2e^{-z}\left(\log z+\sum_{n=1}^\infty\frac{z^n}{n\,n!}\right).
$$
这也是含对数的广义级数支。两式的首项分别为 $z^2$ 与1，显然独立。

</details>

[本题原页与全章题册](第九章教材习题-原题与完整解答.html#ch9-3)。
<!-- BANK-9:END -->

### 5. 训练与答案

1. 判 $y''+(1/x)y'+y=0$ 的0点类型。
2. 判 $y''+(1/x^2)y'+y=0$ 的0点类型。
3. 对 $x^2y''+2xy'-2y=0$，列指标并求两解。

<details><summary>答案</summary>

1. $xP=1,x^2Q=x^2$ 解析，为正则奇点。
2. $xP=1/x$ 不解析，为非正则奇点，不能直接套本课Frobenius保证。
3. $I(r)=r(r-1)+2r-2=(r-1)(r+2)$，两解 $x,x^{-2}$；这是Euler方程，直接代幂即得。整数根差3仍不迫使出现对数。

</details>

### 学后短回想

先除成标准式，判常点/正则奇点；普通幂或 $x^r$乘幂级数 → 求导 → 同次幂对齐 → 最低幂定指标 → 递推定系数。保留两个独立解，整数根差别先猜结论，遇零分母查相容。

### 来源依据

教师11月13日1—3页为续讲；教材§9.1—9.3补前段。例9.6原方程题干缺失，未按续算反造题目。本课明确标自编的例题用于补齐可独立学习的递推步骤。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。


## 第27课：Bessel方程及两类解

关联：[[课程脉络]]；前置：第24、26课。核心：[[Bessel方程与独立解]]。

<a id="route-27"></a>
<!-- EXAM-FOCUS-27:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 识别Bessel标准式与阶数，选择独立两支并用条件定组合。

**教材题目对应：** 第9章题4、5与本课Bessel练习。查题见[[第九章教材习题-原题与完整解答|第9章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 先认方程，再看解的名字

教材Bessel方程为 $x^2y''+xy'+(x^2-\nu^2)y=0$。$\nu$ 是参数，叫阶数；方程的最高导数仍为二阶。遇到 $r^2y_{rr}+ry_r+(k^2r^2-\nu^2)y=0$，先令 $x=kr$，再使用标准解。$x$ 通常无量纲。

### 2. 用第26课真正算出 $J_0$ 的前三项

先取 $\nu=0$，设 $y=a_0+a_1x+a_2x^2+\cdots$。代入 $x^2y''+xy'+x^2y=0$，$x^n$ 系数给
$$
n^2a_n+a_{n-2}=0,
$$
负下标记为0。一次项给 $a_1=0$；二次项给 $4a_2+a_0=0$；四次项给 $16a_4+a_2=0$。选择标准起点 $a_0=1$，得到
$$
J_0(x)=1-\frac{x^2}4+\frac{x^4}{64}-\cdots.
$$
这个标准化后的解叫第一类0阶Bessel函数。任意倍数仍是解，名称规定了选择哪一个倍数。

一般用 $y=\sum a_nx^{r+n}$，最低项给 $r^2-\nu^2=0$。取 $r=\nu$ 时递推为 $n(n+2\nu)a_n+a_{n-2}=0$；对实 $\nu\ge0$，奇数项消失，偶数项满足
$$
a_{2k}=-\frac{a_{2k-2}}{4k(k+\nu)}.
$$
规定 $a_0=1/[2^\nu\Gamma(\nu+1)]$，连续递推就得到
$$
J_\nu(x)=\sum_{k=0}^\infty
\frac{(-1)^k(x/2)^{2k+\nu}}{k!\Gamma(k+\nu+1)}.
$$
$k$ 是项编号，$\nu$ 是方程参数。非整数幂在复平面固定分支；其他阶数按延拓/极限理解。取 $\nu=1$ 可检验首两项为 $x/2-x^3/16$。

### 3. 为什么还要第二类函数

二阶方程需两支独立解。非整数 $\nu$ 时 $J_\nu,J_{-\nu}$ 独立；整数 $n$ 时 $J_{-n}=(-1)^nJ_n$，两者只差倍数，不能给两个自由系数。

教材定义第二类（Neumann）函数
$$
N_\nu=\frac{\cos\pi\nu J_\nu-J_{-\nu}}{\sin\pi\nu},
$$
整数阶取 $\nu\to n$ 的极限。对 $x>0$，一般解可写 $A J_\nu+B N_\nu$。

独立性用Wronskian $W=y_1y_2'-y_1'y_2$。求导后 $W'=y_1y_2''-y_1''y_2$，代标准方程消去 $Q$ 项，得 $W'=-PW$；Bessel标准式 $P=1/x$，所以 $W=C/x$。标准两支的 $C=2/\pi$ 非零，故独立。

<details class="background"><summary>教师原页</summary>

![[媒体库/第27课-教师2026-11-18原页08.png]]

上半部从 $\ln W$ 积分得到 $C/x$，中部利用行列式线性性，下部显示整数阶正负阶退化。Wronskian即朗斯基行列式，Neumann即诺伊曼函数，均不是额外的边界条件。

</details>

### 4. 用边界条件选择两支，半整数阶可还原三角函数

$\nu=1/2$ 时令 $y=x^{-1/2}v$。逐次求导：
$$
y'=x^{-1/2}v'-\tfrac12x^{-3/2}v,
$$
$$
y''=x^{-1/2}v''-x^{-3/2}v'+\tfrac34x^{-5/2}v.
$$
代回后 $v'$ 项及额外 $v$ 项相消，剩 $x^{3/2}(v''+v)=0$，故 $v$ 是正弦、余弦组合。标准化给
$$
\begin{aligned}
&J_{1/2}\\
&=\sqrt{2/(\pi x)}\sin x,\\
&N_{1/2}\\
&=-\sqrt{2/(\pi x)}\cos x.
\end{aligned}
$$
$J_{-1/2}=\sqrt{2/(\pi x)}\cos x$。若要求0附近有界，余弦支乘 $x^{-1/2}$ 发散，应将其系数置0；然后用另一端条件定剩余系数。

<details class="background"><summary>与Laurent章生成函数的联系</summary>

教师10月23日的生成式为
$$
\exp\!\left[\frac x2(t-t^{-1})\right]=\sum_{n=-\infty}^{\infty}J_n(x)t^n,\quad t\ne0.
$$
将两个指数分别展开后相乘，在紧子环上绝对收敛，可按相同 $t$ 次幂收集；$t^n$ 的系数恰为上面的整数阶 $J_n$。这也解释了Bessel函数为什么提前出现在Laurent展开章节。

</details>

<!-- BANK-9:START -->
#### 教材第九章·题4：球对称型方程

**原题。** 求方程 $u''+(2/z)u'+m^2u=0$ 在 $z=0$ 附近的两个独立解。

<details><summary>完整解析</summary>

**关键方法：** 令 $v=zu$，先消去一阶项。

$u=v/z$ 给 $u'=v'/z-v/z^2,u''=v''/z-2v'/z^2+2v/z^3$。代入后中间项相消，得到 $(v''+m^2v)/z=0$。若 $m\ne0$，取
$$
u_1=\frac{\sin mz}{z},\qquad u_2=\frac{\cos mz}{z}.
$$
前者在0可补值 $m$，后者有一阶极点；它们的幂级数直接由正弦、余弦除以 $z$ 得到。若 $m=0$，取 $u_1=1,u_2=1/z$。

</details>

[本题原页与全章题册](第九章教材习题-原题与完整解答.html#ch9-4)。

#### 教材第九章·题5：修正Bessel型方程

**原题。** 求方程 $w''+(1/z)w'-m^2w=0$ 在 $z=0$ 附近的两个独立解。

<details><summary>完整解析</summary>

**关键方法：** 重指标根先求正则支，再由降阶或含对数递推求第二支。

乘 $z^2$，指标方程为 $r^2=0$。正则支设 $a_0=1$，递推 $n^2a_n=m^2a_{n-2}$，奇系数为0，得到
$$
w_1=I_0(mz)=\sum_{k=0}^\infty\frac{(m^2z^2/4)^k}{(k!)^2}.
$$
第二支设 $w_2=w_1\log z+v$，将乘积求导后代回，$v$ 满足 $v''+v'/z-m^2v=-2w_1'/z$。按偶次幂比较并逐项递推，得到
$$
w_2=I_0(mz)\log z-\sum_{k=1}^\infty H_k\frac{(m^2z^2/4)^k}{(k!)^2},\quad
H_k=1+\frac12+\cdots+\frac1k.
$$
两个无对数级数都全平面收敛，对数在去心邻域固定分支。$w_1$ 有限而 $w_2$ 有对数主部，故独立；$m=0$ 时退化为1和 $\log z$。

</details>

[本题原页与全章题册](第九章教材习题-原题与完整解答.html#ch9-5)。
<!-- BANK-9:END -->

### 6. 训练与答案

1. 求 $J_0(x)$ 至四次项、$J_1(x)$ 至三次项。
2. 为什么 $J_2,J_{-2}$ 不能构成一般解？
3. 解 $x^2y''+xy'+(x^2-1/4)y=0$，限 $x>0$。

<details><summary>答案</summary>

1. $J_0=1-x^2/4+x^4/64+O(x^6)$；$J_1=x/2-x^3/16+O(x^5)$。
2. $J_{-2}=J_2$，Wronskian为0；应另取 $N_2$。
3. $y=x^{-1/2}(C_1\sin x+C_2\cos x)$；常数已吸收 $\sqrt{2/\pi}$，代回或按 $v=\sqrt x\,y$ 检查。

</details>

### 学后短回想

化标准式，认 $\nu^2$ → $J_\nu,N_\nu$ 两支 → 用0附近与端点条件选组合。整数阶正负阶会退化，第二支用 $N_n$。需要级数时按偶数递推算，半整数阶先试 $x^{-1/2}v$。

### 来源依据

教师11月13日3—4页、11月18日1—9页、10月23日1—2页；教材§9.4。后续柱函数专章的正交、渐近和边值谱不在本课强行展开。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。


## 第28课：delta分布与Fourier联系

关联：[[课程脉络]]；前置：积分与分部积分，本课先解释分布记号。核心：[[delta分布及其运算]]。

<a id="route-28"></a>
<!-- EXAM-FOCUS-28:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** δ先找抽样点及缩放权重，δ′把导数转给测试函数。

**教材题目对应：** 第10章题1。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 一个很窄的脉冲，为什么能在积分中抽出一个值

取宽 $\varepsilon$、高 $1/\varepsilon$、中心在 $a$ 的矩形脉冲。它的面积恒为1。乘连续函数 $g(x)$ 再积分，窄区间上的 $g$ 都接近 $g(a)$，结果就趋 $g(a)$。

教材用 $\delta(x-a)$ 表示这个单位点源的积分作用：
$$
\int_{\mathbb R}\delta(x-a)g(x)dx=g(a).
$$
严谨定义先让 $g$ 取光滑、在有界区间外为0的“测试函数”，以对所有测试函数的作用来定义分布。做题时，先找抽样位置 $a$，再代入函数值。$x$ 有长度单位时，$\delta$ 有长度倒数单位，才能使积分总量为1。

### 2. 缩放和复合：根的位置与权重分开算

计算 $\int e^x\delta(2x-4)dx$。令 $y=2x-4$，$x=(y+4)/2$，$dx=dy/2$，所以
$$
\begin{aligned}
&\int_{\mathbb R}e^x\delta(2x-4)dx\\
&=\frac12\int_{\mathbb R}e^{(y+4)/2}\delta(y)dy\\
&=\frac{e^2}{2}.
\end{aligned}
$$
一般 $\delta(bx-c)=|b|^{-1}\delta(x-c/b)$，$b\ne0$；$b<0$ 时积分限也反转，故权重仍正。若实光滑函数 $h$ 的零点 $x_j$ 都简单，局部换元给
$$
\delta(h(x))=\sum_j\frac{\delta(x-x_j)}{|h'(x_j)|}.
$$
例如 $a>0$ 时 $\delta(x^2-a^2)=[\delta(x-a)+\delta(x+a)]/(2a)$，乘 $x^2$ 积全轴得 $a$。有限积分区间只取里面的根；根落端点要说明端点约定；重零点不能套简单根式。

### 3. $\delta'$ 怎么积：一次分部积分产生负号

分布导数定义为 $\langle T',g\rangle=-\langle T,g'\rangle$，因此
$$
\int\delta'(x-a)g(x)dx=-g'(a).
$$
要化简 $x\delta'(x)$，让它作用于 $g$：$-[(xg)']_{x=0}=-g(0)$，所以 $x\delta'=-\delta$。一般乘积律为
$$
\begin{aligned}
&g(x)\delta'(x-a)\\
&=g(a)\delta'(x-a)-g'(a)\delta(x-a).
\end{aligned}
$$
对任意测试函数验算两边，都给 $-(g\varphi)'(a)$。

阶跃函数 $H(x-a)$ 左边为0、右边为1；积分分部后导数的作用为抽出 $a$ 点值，故 $H'=\delta$。分段光滑函数跳跃 $[f]_a=f(a+)-f(a-)$ 时，分布导数为分段普通导数加 $[f]_a\delta(x-a)$。连续函数的斜率跳跃 $J$，二阶导数就含 $J\delta(x-a)$；这为第32课Green函数的跳跃条件做准备。

<details class="background"><summary>教师原页</summary>

![[媒体库/第28课-教师2026-11-20原页06.png]]

上部通过乘积求导得到 $g\delta'$，下部是Heaviside阶跃。Heaviside译亥维赛，generalized function即广义函数，此处按测试函数作用理解；“支集在0”不表示它是通常的点值函数。

</details>

<!-- BANK-10:START -->
#### 教材第十章·题1：δ函数性质

**原题。** 证明δ函数的下列性质：(1) $\delta(x)=\delta(-x)$；(2) $x\delta(x)=0$；(3) $g(x)\delta(x)=g(0)\delta(x)$；(4) $x\delta'(x)=-\delta(x)$；(5) $\delta(ax)=\delta(x)/a,a>0$；(6) $g(x)\delta'(x)=g(0)\delta'(x)-g'(0)\delta(x)$；(7) $\delta(x^2-a^2)=[\delta(x-a)+\delta(x+a)]/(2a),a>0$。

<details><summary>逐项证明</summary>

**关键方法：** 让等式两边作用于任意光滑测试函数 $\varphi$，比较积分结果。

(1) $x\mapsto-x$ 换元并交换上下限，两边均给 $\varphi(0)$。

(2) $\int x\delta(x)\varphi(x)dx=(x\varphi(x))|_0=0$。

(3) 左边为 $g(0)\varphi(0)$，恰为右边作用结果。

(4) $\int x\delta'(x)\varphi(x)dx=-(x\varphi(x))'|_0=-\varphi(0)$。

(5) 令 $y=ax$，$dx=dy/a$，得 $\int\delta(ax)\varphi(x)dx=\varphi(0)/a$。

(6) 左边为 $-(g\varphi)'(0)=-g'(0)\varphi(0)-g(0)\varphi'(0)$；右边也为这两项。

(7) $h=x^2-a^2$ 有简单根 $\pm a$，每根附近换元的Jacobian绝对值为 $|h'(\pm a)|=2a$，故作用结果为 $[\varphi(a)+\varphi(-a)]/(2a)$，即右边。所有等式按分布作用成立。

</details>

[本题原页与全章题册](第十章教材习题-原题与完整解答.html#ch10-1)。
<!-- BANK-10:END -->

### 4. Fourier与三维点源：先写约定再用公式

固定 $\widehat f(k)=\int f(x)e^{-ikx}dx$、$f(x)=(2\pi)^{-1}\int\widehat f(k)e^{ikx}dk$。$k$ 为与 $x$ 对应的波数。抽样给 $\widehat\delta=1$，分部积分给 $\widehat{f'}=ik\widehat f$。反变换给 $\delta(x)=(2\pi)^{-1}\int e^{ikx}dk$，按分布意义理解。

三维 $r=|\vec r|$ 时，$1/r$ 在原点外的Laplacian为0。原点附近还须检查总源强：半径 $r$ 球面上径向导数为 $-1/r^2$，乘面积 $4\pi r^2$，通量为 $-4\pi$，故
$$
\nabla^2(1/r)=-4\pi\delta^{(3)}(\vec r).
$$
教师原页漏负号处在此更正；原图不改。

1. 算 $\int_{\mathbb R}e^x\delta(2x-4)dx$。
2. 化简 $x\delta'(x)$。
3. 若连续 $u$ 的斜率在 $a$ 跳跃 $J$，$u''$ 含哪项点源？

<details><summary>答案</summary>

1. $e^2/2$，根2、权重 $1/2$。
2. $-\delta(x)$，由乘积公式 $g(0)=0,g'(0)=1$。
3. 含 $J\delta(x-a)$，此外为分段普通二阶导数；连续性排除了 $\delta'$ 项。

</details>

### 学后短回想

$\delta$ 找根、除导数模、代值；$\delta'$ 把导数移给被乘函数并加负号。乘积先对测试函数验算。函数跳跃产生 $\delta$，斜率跳跃在二阶导数中产生 $\delta$。Fourier系数跟随所写正反变换约定。

### 来源依据

教师11月20日1—11页；教材§10.1及与积分有关的必要补充。第十章题1附本课，Green专题与题2—8见第32课；本课只作Fourier与δ联系，不称完整Fourier专题。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。


## 第32课：δ函数与常微分方程的Green函数

关联：[[课程脉络]]；前置：第26—28课。教材*§10.3—10.4；这部分由教材补齐，现有教师材料未见完整专题。

<a id="route-32"></a>
<!-- EXAM-FOCUS-32:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 源点两侧解齐次，匹配函数值与导数跳跃，构造Green核。

**教材题目对应：** 第10章题2—8。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

### 1. 单位点力到来前为0，到来后怎样动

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

### 2. 把一般外力拆成各时刻的点力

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
#### 以下原题共用的两支函数

对 $y''-x^2y=0$，按第九章题2(1)定义
$$
C(x)=\sum_{j=0}^\infty\frac{x^{4j}}{\prod_{r=1}^j(4r)(4r-1)},\qquad
S(x)=\sum_{j=0}^\infty\frac{x^{4j+1}}{\prod_{r=1}^j(4r)(4r+1)}.
$$
它们满足 $C(0)=1,C'(0)=0,S(0)=0,S'(0)=1$。因方程无一阶项，$W=CS'-C'S$ 为常数，代0得 $W=1$。记 $q(x)=1+x+x^2$。本册 $\eta$ 为单位阶跃，$x_<:=\min(x,\xi),x_>:=\max(x,\xi)$。



#### 教材第十章·题2：零初值点源问题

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

#### 教材第十章·题3：三种方法解同一初值问题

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

#### 教材第十章·题4：非零初值与Green核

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

### 3. 两端边值核：源点左右各解一支，再接起来

先算最简单的 $g_{xx}=\delta(x-\xi)$、$g(0;\xi)=g(1;\xi)=0$。固定源点 $0<\xi<1$。源点外二阶导数为0，所以左边是直线 $Ax$，右边是 $B(x-1)$。

连续给 $A\xi=B(\xi-1)$；导数跳跃1给 $B-A=1$。代入 $B=A+1$，得到 $A=\xi-1,B=\xi$。所以
$$
g(x;\xi)=\begin{cases}x(\xi-1),&x\le\xi,\\\xi(x-1),&x\ge\xi.\end{cases}
$$
![[媒体库/逐步32-Green核连续与跳跃.png]]

图取 $\xi=0.4$：左斜率 $-0.6$，右斜率 $0.4$，右减左为1；值在源点接上，端点为0。每个条件都对应刚算的一行。

### 4. 一般二阶算子的统一式，来自这两个接头条件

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
#### 教材第十章·题5：零端值点源问题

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

#### 教材第十章·题6：半轴边值问题的Laplace解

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

#### 教材第十章·题7：混合边界的Green函数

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

#### 教材第十章·题8：非零端值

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

### 学后短回想

固定源点 → 两边解齐次 → 各守自己的端条件 → 函数连续、导数跳 $1/a$ → 积分叠加外力。初值核查因果性，边值核查两个空间端点。分母为0先判相容，勿硬除。

### 来源依据

教材*§10.3—10.4，书页160—170；原题逐页见第十章题册。第十章题1在第28课，初值/边值核的完整计算安排于本课。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。
