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

### 1. 题目先认形状：指数尾部、区间两端、分式尾部

Gamma（伽马）函数把阶乘延伸到复参数，Beta（贝塔）函数把两端带幂的积分压成Gamma之比；psi（普赛）函数是Gamma的对数导数，常用于调和和。它们不是另背三种互不相关的计算。

$$
\Gamma(s)=\int_0^\infty t^{s-1}e^{-t}dt,\quad\operatorname{Re}s>0.
$$
这里 $t>0$，用实对数定义 $t^{s-1}=e^{(s-1)\ln t}$。0端要求 $\operatorname{Re}s>0$，无穷远由指数控制；在该半平面解析。若 $t$ 本来有时间等单位，先换成无量纲变量后才套此定义。

### 2. 递推与延拓：先搬到有定义的区域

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

#### Gamma递推式的分部积分逐项写出

从定义 $\Gamma(s+1)=\int_0^\infty t^se^{-t}dt$ 出发，取幂函数作被微分项、指数作被积分项。由于 $(t^s)'=st^{s-1}$、$\int e^{-t}dt=-e^{-t}$，得到
$$
\Gamma(s+1)=[-t^se^{-t}]_0^\infty
+s\int_0^\infty t^{s-1}e^{-t}dt.
$$
当 $\operatorname{Re}s>0$，0端的 $t^s$ 模趋0，∞端的指数压过幂函数，因此边界项为0，余下就是 $s\Gamma(s)$。先在积分定义成立的区域证明，再用递推向左延拓，保持这两个步骤的先后。

### 3. Beta把两端幂次与Gamma连接

<!-- STEPWISE-24:START -->
#### 先匹配幂次，再代Gamma值

例如计算 $\int_0^1t^{1/2}(1-t)^{3/2}dt$。Beta定义中的指数是 $p-1,q-1$，所以需要解 $p-1=1/2,q-1=3/2$，得到 $p=3/2,q=5/2$，均为正数，积分收敛。
$$
\begin{aligned}
I&=B(3/2,5/2)=\frac{\Gamma(3/2)\Gamma(5/2)}{\Gamma(4)},\\
\Gamma(3/2)&=\tfrac12\Gamma(1/2)=\tfrac12\sqrt\pi,\\
\Gamma(5/2)&=\tfrac32\Gamma(3/2)=\tfrac34\sqrt\pi,\\
\Gamma(4)&=3!=6.
\end{aligned}
$$
因此 $I=(3\pi/8)/6=\pi/16$。这里按教材§7.4的Beta—Gamma关系计算；若只算Gamma值，直接从递推式逐步减到1或 $1/2$。每次减1，要把当前参数减1后的数乘在前面。
<!-- STEPWISE-END -->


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

### 4. psi与有限和：递推相减可以望远镜

定义 $\psi(s)=\Gamma'(s)/\Gamma(s)$。对递推取对数导数，得
$$
\psi(s+1)=\psi(s)+\frac1s,
\quad \psi(n+1)=-\gamma+\sum_{k=1}^n\frac1k.
$$
$\gamma=\lim_{n\to\infty}(\sum_{k=1}^n1/k-\ln n)$ 是欧拉常数，$\psi(1)=-\gamma$ 为常用初值。给分式和时先把每项改成psi相邻差，不必逐项积分。多Gamma乘积的导数也可先取对数再用psi，适用点须避开极点。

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

### 最小记忆包与反馈

指数型先缩放成Gamma；有限区间两端幂变Beta；分式无穷积分先认总分母指数；负参数先递推延拓；psi用相邻差。我的识别结果：______；不确定处：______。

### 来源依据

教师11月4日5—7页、11月6日1—2页；教材§7.1—7.4。无穷乘积与大参数渐近后置；第七章题1—6已全部随对应知识列答；乘积/渐近专节仍待单独理论审查。


## 第25课：Laplace变换与初值问题

关联：[[课程脉络]]；前置：实积分、线性微分方程；需要的代数与卷积在本课解释。核心：[[Laplace变换与初值方程]]。

<a id="route-25"></a>
<!-- EXAM-FOCUS-25:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 写变换和全部初值，解像函数，再反变换并代回原问题。

**教材题目对应：** 第8章题1—8，电路原图在题5。查题见[[第八章教材习题-原题与完整解答|第8章原题与答案]]。

<!-- EXAM-FOCUS:END -->

### 1. 一条主线：把求导变成代数，再反变换

Laplace（拉普拉斯）变换定义为
$$
F(p)=\mathcal L[f](p)=\int_0^\infty e^{-pt}f(t)dt.
$$
$t$ 通常为时间，$p$ 是复频率，单位为时间倒数；$F$ 的单位为 $f$ 的单位乘时间。局部可积且具有指数增长上界是常用充分条件，例如 $|f(t)|\le Me^{\sigma_0t}$ 在充分大 $t$ 成立时，对 $\operatorname{Re}p>\sigma_0$ 绝对收敛。积分存在域与积分求得的代数式延拓域须区分。

例如 $\mathcal L[e^{bt}]=1/(p-b)$ 的积分只对 $\operatorname{Re}p>\operatorname{Re}b$ 存在，不能因右式在其他点也能写就说原积分也收敛。

### 2. 最少母式，配合平移与部分分式

| 时域 $t\ge0$ | 像函数 | 常用条件 |
| --- | --- | --- |
| $1$ | $1/p$ | $\operatorname{Re}p>0$ |
| $t^n$ | $n!/p^{n+1}$ | $n=0,1,\ldots$，$\operatorname{Re}p>0$ |
| $e^{bt}$ | $1/(p-b)$ | $\operatorname{Re}p>\operatorname{Re}b$ |
| $\cos\omega t$ | $p/(p^2+\omega^2)$ | 实 $\omega$，$\operatorname{Re}p>0$ |
| $\sin\omega t$ | $\omega/(p^2+\omega^2)$ | 同上 |
| $t^{\alpha-1}$ | $\Gamma(\alpha)/p^\alpha$ | $\operatorname{Re}\alpha>0$，右半平面取一致对数分支 |

沿用教材记号，令 $\eta(t-a)$ 为阶跃：$t<a$ 时0，$t>a$ 时1，单点值不影响普通积分。两种平移必须分开：
$$
\mathcal L[e^{bt}f(t)]=F(p-b),\qquad
\mathcal L[\eta(t-a)f(t-a)]=e^{-ap}F(p),\quad a\ge0.
$$
前式改变增长率，后式延迟整段波形。若写 $\eta(t-a)f(t)$，要先将 $f(t)$ 改写成以 $t-a$ 为自变量的表达式，不能直接照抄后式。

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

### 3. 导数与积分性质为什么带初值

分部积分给
$$
\mathcal L[f']=pF-f(0+),\qquad
\mathcal L[f'']=p^2F-pf(0+)-f'(0+).
$$
前提是对应函数/导数满足使积分与无穷远边界项合法的条件。减去的项来自0端，不是可省的“常数修正”。对从0起的积分：
$$
\mathcal L\left[\int_0^tf(\tau)d\tau\right]=F(p)/p.
$$
对卷积 $(f*g)(t)=\int_0^tf(\tau)g(t-\tau)d\tau$，在绝对收敛半平面换序得 $\mathcal L[f*g]=FG$。它把两个系统连续作用时的“过去累积”化成乘积。

<details class="background"><summary>教师原页</summary>

![[媒体库/第25课-教师2026-11-06原页07.png]]

上部正是 $f'\mapsto pF-f(0)$，下部把时域积分对应到像函数除以 $p$。Laplace为拉普拉斯；Heaviside为亥维赛阶跃。教师主段材料缺页，本课定义、反变换与完整解题步骤由教材补齐。

</details>

#### 导数变换中的初值项来自哪里

按教材像变量 $p$，从定义写 $\mathcal L[f']=\int_0^\infty e^{-pt}f'(t)dt$。分部积分时，令 $f'$ 积分回 $f$，而 $(e^{-pt})'=-pe^{-pt}$，所以
$$
\mathcal L[f']=[e^{-pt}f(t)]_0^\infty
+p\int_0^\infty e^{-pt}f(t)dt.
$$
在足够靠右的收敛半平面，无穷远边界项为0；0端被减去，给 $-f(0+)$。因此结果为 $pF-f(0+)$。对 $f'$ 再用同一公式：
$$
\mathcal L[f'']=p\mathcal L[f']-f'(0+)
=p^2F-pf(0+)-f'(0+).
$$
每次增加一阶导数，都会再出现这一阶对应的0端数据。下方初值题先代入这些数据，再解像函数。

### 4. 完整带练：初值要在第一行代进去

<!-- STEPWISE-25:START -->
#### 先把带练的代数式单独解出来

在 $y''+y=1$ 中，令 $Y(p)=\mathcal L[y](p)$。教材的导数性质给 $\mathcal L[y'']=p^2Y-py(0)-y'(0)$。初值均为0，故变换后的方程为 $(p^2+1)Y=1/p$。除以 $p^2+1$ 得 $Y=1/[p(p^2+1)]$。

为了反变换，设 $Y=A/p+(Bs+C)/(p^2+1)$。同乘分母，得
$$
1=A(p^2+1)+p(Bs+C)=(A+B)p^2+Cs+A.
$$
比较常数、一次、二次系数，依次得到 $A=1,C=0,B=-1$，于是 $Y=1/p-p/(p^2+1)$。查本课母式：两项分别对应1和 $\cos t$，所以 $y=1-\cos t$。这一计算保留了“求导带初值→解像函数→部分分式→反变换”的教材解题顺序。
<!-- STEPWISE-END -->


**自编。** $y''+y=1$，$y(0)=y'(0)=0$。取变换：
$$
(p^2Y-py(0)-y'(0))+Y=\frac1s,
\quad Y=\frac1{p(p^2+1)}=\frac1s-\frac{p}{p^2+1}.
$$
逐项反变换得 $y=1-\cos t$。核验 $y''+y=\cos t+1-\cos t=1$，两个初值都满足。若右端改为 $\eta(t-a)$，用延迟得 $\eta(t-a)[1-\cos(t-a)]$。

**教师RL动机补齐。** 电感 $L>0$、电阻 $R>0$ 串联接恒压 $E_0$，$L i'+Ri=E_0$、$i(0)=i_0$。取变换再部分分式得
$$
i(t)=\frac{E_0}{R}+\left(i_0-\frac{E_0}{R}\right)e^{-Rt/L}.
$$
检查初值、稳态 $E_0/R$、时间常数 $L/R$，都比单记闭式可靠。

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

### 5. 反变换的选法

有理式优先部分分式：$(p+a)^{-n}$ 对应 $t^{n-1}e^{-at}/(n-1)!$。出现 $e^{-ap}$ 先取出延迟；乘积可能用卷积。必要时用Bromwich反演
$$
f(t)=\frac1{2\pi i}\int_{\sigma-i\infty}^{\sigma+i\infty}e^{pt}F(p)dp,
$$
$\sigma$ 在所有相关奇性右侧，积分按截断极限理解并需相应反演条件；分段光滑时跳点得到左右平均。对适合闭合且弧积分消失的式子，再由留数计算，不能把任何增长的像函数都机械当成普通函数的变换。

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

### 最小记忆包与反馈

写变换定义/存在域→每个导数带初值→解代数式→分式/平移/卷积→验方程和全部初值。我的变换等式：______；不确定处：______。

### 来源依据

教师11月6日2—7页只含引入与部分性质；教材§8.1—8.5及章末题补主线。原电路动机按一般符号整理；本课其余练习自编。第八章原图电路、级数和及题1—8已随对应知识编入。


## 第26课：常微分方程级数解与Frobenius法

关联：[[课程脉络]]；前置：第17课与二阶求导。核心：[[Frobenius级数解]]。

<a id="route-26"></a>
<!-- EXAM-FOCUS-26:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 规范化判点，设级数，先算指标再逐项递推并找两支解。

**教材题目对应：** 第9章题1—3。查题见[[第九章教材习题-原题与完整解答|第9章原题与答案]]。

<!-- EXAM-FOCUS:END -->

### 1. 先选形式，再算系数

二阶线性齐次方程写成 $y''+P(x)y'+Q(x)y=0$。线性指 $y,y',y''$ 只以一次出现且互不相乘；齐次指右端为0。一般解需两个线性无关解，乘任意常数后相加；两个系数通常由初值决定。

在展开中心 $x=0$：$P,Q$ 解析为**常点**，尝试 $y=\sum a_nx^n$；若它们不都解析，但 $xP,x^2Q$ 都解析，则为**正则奇点**，尝试 $y=x^r\sum a_nx^n$、$a_0\ne0$。其他奇点称非正则奇点，本课不强套同一模板。不是看原式是否有 $x^2y''$ 就分类，必须先除到首项系数为1。

### 2. 常点：平移下标就是把同次幂对齐

<!-- STEPWISE-26:START -->
#### 求导后的求和下标怎样改

设 $y=a_0+a_1x+a_2x^2+a_3x^3+\cdots$。逐项求导两次，得 $y''=2a_2+6a_3x+12a_4x^2+\cdots$，写成求和是 $\sum_{k=2}^\infty k(k-1)a_kx^{k-2}$。

原式 $y$ 按 $x^n$ 排列，为了相加，令 $n=k-2$，即 $k=n+2$。原来的起点 $k=2$ 变成 $n=0$，于是
$$
y''=\sum_{n=0}^\infty(n+2)(n+1)a_{n+2}x^n.
$$
代入 $y''+y=0$，$x^n$ 的系数为 $(n+2)(n+1)a_{n+2}+a_n$，每个系数都应为0。取 $n=0,1,2,3$，依次得到 $a_2=-a_0/2,a_3=-a_1/6,a_4=a_0/24,a_5=a_1/120$。从而 $y=a_0(1-x^2/2!+x^4/4!-\cdots)+a_1(x-x^3/3!+\cdots)$。教材§9.2的下标变换，是让待比较的各项使用相同幂次。
<!-- STEPWISE-END -->


**带练（自编）。** 解 $y''+y=0$。设 $y=\sum_{n\ge0}a_nx^n$，则
$$
y''=\sum_{n\ge0}(n+2)(n+1)a_{n+2}x^n.
$$
逐次比较得 $a_{n+2}=-a_n/[(n+2)(n+1)]$。偶数项由 $a_0$ 决定，奇数项由 $a_1$ 决定，故 $y=a_0\cos x+a_1\sin x$。两个自由系数与二阶方程一致。若递推只留下一个自由系数，要检查是否漏了一支或提前把指标取死。

常点系数解析可保证每组 $y(0),y'(0)$ 有唯一局部解析解；其级数至少在系数没有奇点的一定圆盘内有效。保证的半径下界与具体解实际半径可不同。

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

### 3. 正则奇点：最低次幂先决定指标

写成
$$
x^2y''+xp(x)y'+q(x)y=0,\quad
p(x)=\sum p_kx^k,\ q(x)=\sum q_kx^k,
$$
$p,q$ 在0解析。设 $y=x^r\sum_{n\ge0}a_nx^n$，固定 $x^r$ 所需分支；实轴练习可先取 $x>0$。分别求导后，最低次 $x^r$ 的系数给**指标方程**
$$
I(r)=r(r-1)+p_0r+q_0=0.
$$
剩下各阶给递推
$$
I(r+n)a_n=-\sum_{k=1}^n[p_k(r+n-k)+q_k]a_{n-k},\quad n\ge1.
$$
不要先除以可能为0的 $I(r+n)$；根差为整数时，恰会在某一步碰到这个问题。

<details class="background"><summary>教师原页</summary>

![[媒体库/第26课-教师2026-11-13原页02.png]]

上方斜线表示把所有幂次统一为同一 $x^{r+n}$，中间框出最低次指标方程，下部讨论 $r+n$ 是否撞上另一指标根。Frobenius译弗罗贝尼乌斯，即正则奇点附近的“幂因子乘幂级数”方法。

</details>

#### 指标方程从哪一项产生

把所设形式写成 $y=\sum_{n\ge0}a_nx^{r+n}$，$a_0\ne0$。逐项求导后乘回方程中的幂：
$$
xy'=\sum_{n\ge0}(r+n)a_nx^{r+n},\qquad
x^2y''=\sum_{n\ge0}(r+n)(r+n-1)a_nx^{r+n}.
$$
最低次都是 $x^r$。$p(x)$、$q(x)$ 的常数项分别为 $p_0,q_0$，其余含正次幂，因此最低项只能由 $n=0$ 与这两个常数项组成。最低项总系数为 $[r(r-1)+p_0r+q_0]a_0$。方程恒为0且 $a_0\ne0$，便得到指标方程；再把更高各次幂的系数逐个设为0，求后续 $a_n$。

### 4. 两个根怎样决定第二个解

若根差非整数，通常可分别按两根得到两支独立Frobenius解。对实根按 $r_1\ge r_2$ 排列：较大根总有一支；根差为正整数时，较小根的递推可能受阻，第二解可能含 $y_1\ln x$，也可能不含。重根时第二独立解需要对数项。

判断依据是**实际递推是否相容**，不能见整数根差就断言一定有对数。

例：$x^2y''+xy'-y=0$ 的指标 $r^2-1=0$，虽根差2，但两解直接是 $x,x^{-1}$，无对数。$x^2y''+xy'=0$ 的指标重根0，直接积分 $(xy')'=0$ 得 $y=C_1+C_2\ln x$。

已有一个解时可用降阶式寻找另一个：
$$
y_2=y_1\int\frac{e^{-\int P(x)dx}}{y_1^2}dx,
$$
限在 $y_1\ne0$ 的局部区间，所得独立性由Wronskian检查。该式来自设 $y_2=y_1v$ 后消去已满足方程的部分，不是额外猜出的新方程。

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

### 最小记忆包与反馈

规范化→判点→设形式→最低次指标→统一下标递推→两支与初值检查。我的指标方程：______；不确定处：______。

### 来源依据

教师11月13日1—3页为续讲；教材§9.1—9.3补前段。例9.6原方程题干缺失，未按续算反造题目。本课明确标自编的例题用于补齐可独立学习的递推步骤。


## 第27课：Bessel方程及两类解

关联：[[课程脉络]]；前置：第24、26课。核心：[[Bessel方程与独立解]]。

<a id="route-27"></a>
<!-- EXAM-FOCUS-27:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 识别Bessel标准式与阶数，选择独立两支并用条件定组合。

**教材题目对应：** 第9章题4、5与本课Bessel练习。查题见[[第九章教材习题-原题与完整解答|第9章原题与答案]]。

<!-- EXAM-FOCUS:END -->

### 1. 先认标准形式，阶数不等于求导次数

Bessel（贝塞尔）方程为
$$
x^2y''+xy'+(x^2-\nu^2)y=0.
$$
$\nu$ 叫阶数，是方程参数；方程仍是二阶。$x$ 通常为无量纲变量，若原式出现波数 $k$ 和长度 $r$，先令 $x=kr$。0为正则奇点，指标方程是 $r^2-\nu^2=0$。

### 2. 从递推得到第一类函数，理解归一化

<!-- STEPWISE-27:START -->
#### 从通项实际取出前三个系数

按教材§9.4定义，整数0阶时
$$
J_0(x)=\sum_{k=0}^\infty\frac{(-1)^k}{k!\Gamma(k+1)}(x/2)^{2k}.
$$
$\Gamma(k+1)=k!$。取 $k=0$：分母 $0!0!=1$，得到1；取 $k=1$：得到 $-(x/2)^2=-x^2/4$；取 $k=2$：得到 $(x/2)^4/(2!2!)=x^4/64$。因此 $J_0=1-x^2/4+x^4/64-\cdots$。

1阶时，幂次换成 $2k+1$，Gamma参数换成 $k+2$。取 $k=0$ 得 $(x/2)/\Gamma(2)=x/2$；取 $k=1$ 得 $-(x/2)^3/\Gamma(3)=-x^3/16$。这说明“阶数”决定从哪次幂开始及系数如何变化。通项中的 $k$ 是求和下标，$\nu$ 是方程的阶数参数，二者分工不同。
<!-- STEPWISE-END -->


取指标 $r=\nu$，设 $y=x^\nu\sum a_nx^n$。由第26课通式得
$$
[(n+\nu)^2-\nu^2]a_n+a_{n-2}=0,
$$
其中负下标系数按0计。对实 $\nu\ge0$，$a_1=0$，偶数递推
$$
a_{2k}=-\frac{a_{2k-2}}{4k(k+\nu)}.
$$
选 $a_0=1/[2^\nu\Gamma(\nu+1)]$，定义第一类函数
$$
J_\nu(x)=\sum_{k=0}^\infty\frac{(-1)^k}{k!\Gamma(k+\nu+1)}\left(\frac x2\right)^{2k+\nu}.
$$
该归一化使不同阶之间有整齐关系；它不由初值强制，而是函数名称的一部分。非整数阶在复平面须固定 $x^\nu$ 分支；正实轴上取实对数。对其他阶数可用同式的延拓或适当极限。

#### 将级数代入Bessel方程，递推的两项怎样对齐

取 $y=\sum_{n\ge0}a_nx^{r+n}$。由上一课，$x^2y''+xy'-\nu^2y$ 的 $x^{r+n}$ 系数为 $[(r+n)^2-\nu^2]a_n$。余下的 $x^2y$ 是 $\sum_{n\ge0}a_nx^{r+n+2}$；要和前面同次幂，就把它的下标改写为 $n-2$，系数变为 $a_{n-2}$。

因此最低次给 $r^2-\nu^2=0$，后续给 $[(r+n)^2-\nu^2]a_n+a_{n-2}=0$。取 $r=\nu$ 后，括号化为 $n(n+2\nu)$；再取偶数 $n=2k$，分母就是 $4k(k+\nu)$，得到上方的偶数系数递推。这些系数连乘后分别形成 $k!$ 与Gamma因子，才整理为 $J_\nu$ 的通项。

### 3. 第二支：非整数可用正负阶，整数会退化

非整数 $\nu$ 时，$J_\nu,J_{-\nu}$ 独立；整数 $n$ 时却有 $J_{-n}=(-1)^nJ_n$，不能把它们当两个独立解。

定义第二类函数（Neumann诺伊曼函数，亦记 $Y_\nu$）
$$
N_\nu(x)=\frac{\cos\pi\nu J_\nu(x)-J_{-\nu}(x)}{\sin\pi\nu},
$$
整数阶取 $\nu\to n$ 的极限，不能直接除以0。对 $x>0$，一般解可写 $A J_\nu+B N_\nu$。

判独立用Wronskian（朗斯基行列式）$W[y_1,y_2]=y_1y_2'-y_1'y_2$。对 $y''+Py'+Qy=0$，微分并代回得 $W'=-PW$，所以 $W=Ce^{-\int Pdx}$。本题 $P=1/x$，故 $W=C/x$，标准归一化有
$$
W[J_\nu,N_\nu]=\frac2{\pi x}\ne0.
$$

<details class="background"><summary>教师原页</summary>

![[媒体库/第27课-教师2026-11-18原页08.png]]

上半部从 $\ln W$ 积分得到 $C/x$，中部利用行列式线性性，下部显示整数阶正负阶退化。Wronskian即朗斯基行列式，Neumann即诺伊曼函数，均不是额外的边界条件。

</details>

### 4. 半整数阶带练：还原熟悉的正弦余弦

令 $y=x^{-1/2}v$，代入 $\nu=1/2$ 的方程，可化为 $v''+v=0$。按上述归一化
$$
J_{1/2}(x)=\sqrt{\frac2{\pi x}}\sin x,
\quad J_{-1/2}(x)=\sqrt{\frac2{\pi x}}\cos x,
\quad N_{1/2}(x)=-\sqrt{\frac2{\pi x}}\cos x.
$$
例如要求 $x\to0+$ 有界，则 $x^{-1/2}\cos x$ 发散，而 $x^{-1/2}\sin x\sim\sqrt x$，应舍去前者。边界选择决定组合系数，不能看见二阶方程就把两系数都取非零。

### 5. 与第18课的生成函数联系

教师10月23日的生成式为
$$
\exp\!\left[\frac x2(t-t^{-1})\right]=\sum_{n=-\infty}^{\infty}J_n(x)t^n,\quad t\ne0.
$$
将两个指数分别展开后相乘，在紧子环上绝对收敛，可按相同 $t$ 次幂收集；$t^n$ 的系数恰为上面的整数阶 $J_n$。这也解释了Bessel函数为什么提前出现在Laurent展开章节。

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

### 最小记忆包与反馈

认标准式→指标 $\pm\nu$→递推得 $J$→整数查退化→用 $N$ 或半整数初等式→条件定系数。我的第二支选择：______；不确定处：______。

### 来源依据

教师11月13日3—4页、11月18日1—9页、10月23日1—2页；教材§9.4。后续柱函数专章的正交、渐近和边值谱不在本课强行展开。


## 第28课：delta分布与Fourier联系

关联：[[课程脉络]]；前置：积分与分部积分，本课先解释分布记号。核心：[[delta分布及其运算]]。

<a id="route-28"></a>
<!-- EXAM-FOCUS-28:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** δ先找抽样点及缩放权重，δ′把导数转给测试函数。

**教材题目对应：** 第10章题1。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

### 1. 点源怎样有有限总量

矩形脉冲宽度趋0、高度反比增长，总面积仍可为1。极限不能作为某个处处有限的普通函数理解，应该看它对积分的作用。取光滑、在有界区间外为0的测试函数 $\varphi$，定义
$$
\langle\delta,\varphi\rangle=\varphi(0),\qquad
\int\delta(x-a)\varphi(x)dx=\varphi(a).
$$
Dirac delta译狄拉克δ分布。测试函数像一个平滑探测窗口，分布给出对每个窗口的读数；$\delta$ 的总权为1，不能把“除0外为0”误读成积分为0。若 $x$ 有长度单位，$\delta(x)$ 的单位是长度的倒数。

### 2. 抽样、缩放、复合：先找根再算权重

<!-- STEPWISE-28:START -->
#### 缩放系数先用换元核对

教材的抽样性质为 $\int\delta(x-a)g(x)dx=g(a)$，前提是积分区间包含抽样点。计算 $\int_{\mathbb R}e^x\delta(2x-4)dx$，令 $y=2x-4$，则 $x=(y+4)/2,dx=dy/2$。代入得到
$$
\int_{\mathbb R}e^{(y+4)/2}\delta(y)\frac{dy}{2}
=\frac12e^{(0+4)/2}=\frac{e^2}{2}.
$$
等价地先写 $\delta(2x-4)=\tfrac12\delta(x-2)$，再抽样。若系数为负，换元会把上下限交换，最终权重仍为正，所以一般公式出现 $1/|b|$。

遇到 $\delta(x^2-a^2)$，先解 $x^2-a^2=0$ 得 $x=\pm a$，再分别除以导数模 $|2x|=2a$；两个抽样点各带自己的权重。
<!-- STEPWISE-END -->


$$
g(x)\delta(x-a)=g(a)\delta(x-a),\qquad
\delta(bx-c)=\frac1{|b|}\delta(x-c/b),\quad b\ne0.
$$
更一般，若实光滑 $h$ 的实零点 $x_j$ 均为简单零点，
$$
\delta(h(x))=\sum_j\frac{\delta(x-x_j)}{|h'(x_j)|}.
$$
权重的绝对值来自积分换元；重零点时不能使用此式。积分区间只取实际包含的根，落在端点时须说明采用的端点/逼近约定。

**带练（自编）。** 对 $a>0$，
$$
\int_{-\infty}^{\infty}x^2\delta(x^2-a^2)dx
=\frac{a^2}{2a}+\frac{a^2}{2a}=a.
$$
不能只保留正根，也不能把分母写成带正负号的 $2x_j$ 令两项抵消。

### 3. 分布导数：把导数转交给测试函数

定义 $\langle T',\varphi\rangle=-\langle T,\varphi'\rangle$，来自没有边界项的分部积分。因此
$$
\int\delta'(x-a)\varphi(x)dx=-\varphi'(a),\qquad
g(x)\delta'(x-a)=g(a)\delta'(x-a)-g'(a)\delta(x-a).
$$
第二式对任意测试函数作用，右边得到 $-g(a)\varphi'(a)-g'(a)\varphi(a)=-(g\varphi)'(a)$，与左边一致。

阶跃 $H$ 的分布导数为 $H'=\delta$。若分段光滑函数 $f$ 在 $a$ 有跳跃 $[f]_a=f(a+)-f(a-)$，则
$$
D f=f'_{\mathrm{分段}}+[f]_a\delta(x-a).
$$
因此点力问题往往表现为位移连续、斜率跳跃；若函数本身还跳跃，二阶导数会额外出现 $\delta'$。不要把 $\delta'$ 当成普通函数导数在某一点的数值。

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

### 4. Fourier约定与三维点源

本讲义固定
$$
\widehat f(k)=\int_{-\infty}^{\infty}f(x)e^{-ikx}dx,
\qquad f(x)=\frac1{2\pi}\int_{-\infty}^{\infty}\widehat f(k)e^{ikx}dk.
$$
Fourier译傅里叶；$k$ 是与 $x$ 共轭的波数，单位为长度倒数。在对应普通积分条件下，或在分布意义下，$\widehat\delta=1$、$\widehat{f'}=ik\widehat f$，以及
$$
\delta(x)=\frac1{2\pi}\int_{-\infty}^{\infty}e^{ikx}dk
$$
只能作为分布恒等式使用，右边不是通常收敛的反常积分。

对三维 $r=|\mathbf r|$，外部 $r>0$ 有 $\nabla^2(1/r)=0$，但包住原点的球面通量为
$$
\oint\nabla(1/r)\cdot\mathbf n\,dS=-4\pi,
\quad\boxed{\nabla^2(1/r)=-4\pi\delta^{(3)}(\mathbf r)}.
$$
$\mathbf n$ 为球面外法向，梯度沿径向向内，故负号必不可少。教师11月20日第11页红框漏负号，原图保留；不能把球外为0推广到含点源的整个空间。

### 5. 训练与答案

1. 算 $\int_{\mathbb R}e^x\delta(2x-4)dx$。
2. 化简 $x\delta'(x)$。
3. 若连续 $u$ 的斜率在 $a$ 跳跃 $J$，$u''$ 含哪项点源？

<details><summary>答案</summary>

1. $e^2/2$，根2、权重 $1/2$。
2. $-\delta(x)$，由乘积公式 $g(0)=0,g'(0)=1$。
3. 含 $J\delta(x-a)$，此外为分段普通二阶导数；连续性排除了 $\delta'$ 项。

</details>

### 最小记忆包与反馈

δ先抽样与缩放，δ导数先转交测试函数；复合先查简单根；Fourier先写正反变换约定；点源检查包围面通量。我的作用式：______；不确定处：______。

### 来源依据

教师11月20日1—11页；教材§10.1及与积分有关的必要补充。第十章题1附本课，Green专题与题2—8见第32课；本课只作Fourier与δ联系，不称完整Fourier专题。


## 第32课：δ函数与常微分方程的Green函数

关联：[[课程脉络]]；前置：第26—28课。教材*§10.3—10.4；这部分由教材补齐，现有教师材料未见完整专题。

<a id="route-32"></a>
<!-- EXAM-FOCUS-32:START -->
#### 本课先学什么，题目会怎样问

**本课要能完成：** 源点两侧解齐次，匹配函数值与导数跳跃，构造Green核。

**教材题目对应：** 第10章题2—8。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

### 1. 一个单位点源怎样变成一般外力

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

### 2. 加回初值并核对

初值 $y(0)=A,y'(0)=B$ 的齐次解是 $A\cos kt+B\sin kt/k$。一般外力的零初值响应由各点源叠加：
$$
y=A\cos kt+\frac Bk\sin kt+\int_0^t\frac{\sin k(t-\tau)}k f(\tau)d\tau.
$$
对积分求一次导数，上限项含 $\sin0=0$；求第二次时，上限项为 $\cos0\,f(t)=f(t)$，其余积分为原积分乘 $-k^2$。所以它满足方程，且在0值与导数均为0。

#### 教材题目

第十章题2—4的全部原题及三种方法对照，见[[第十章教材习题-原题与完整解答#ch10-2|题2—4]]；题目在下方对应考点后展开。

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

![[媒体库/逐步32-Green核连续与跳跃.png]]

图取算子 d²/dx²、区间(0,1)、源点ξ=0.4。函数值在源点相接，左右斜率差为1，正好产生单位δ。

### 3. 一般二阶算子怎样定跳跃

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

### 4. 初值核与边值核的区别体现在条件

边值问题 $y''-k^2y=f(x),0<x<1,y(0)=y(1)=0$，左支可取 $\sinh kx$，右支取 $\sinh k(1-x)$。计算 $W=-k\sinh k$，得
$$
g=-\frac{\sinh(kx_<)\sinh[k(1-x_>)]}{k\sinh k},\qquad
y(x)=\int_0^1g(x;\xi)f(\xi)d\xi.
$$
边值核不要求源点前为0，而是要求左右两端同时满足边界。非零边界时先找满足原边界的齐次解 $h$，再写 $y=h+\int gf$。若齐次边值问题存在非零解，Wronskian组合分母可能为0，此时需先讨论相容性与非唯一性。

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

### 本课回想

源点外解齐次→函数连续→导数跳跃为 $1/a(\xi)$→左右支各满足自己的条件→用核积分叠加。复习时重做第十章题5(1)，然后比较题2(1)的因果条件。

### 来源依据

教材*§10.3—10.4，书页160—170；原题逐页见第十章题册。第十章题1在第28课，初值/边值核的完整计算安排于本课。
