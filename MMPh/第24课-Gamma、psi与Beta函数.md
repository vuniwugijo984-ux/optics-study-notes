# 第24课：Gamma、psi与Beta函数

关联：[[课程脉络]]；前置：第14、19、23课。核心：[[Gamma与Beta积分]]。

<a id="route-24"></a>
<!-- EXAM-FOCUS-24:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** 先匹配Gamma/Beta参数，再递推、换元或对参数求导。

**教材题目对应：** 第7章题1—6。查题见[[第七章教材习题-原题与完整解答|第7章原题与答案]]。

<!-- EXAM-FOCUS:END -->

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

<!-- BANK-7:START -->
### 教材第七章·题1：连乘积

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

### 教材第七章·题2：振荡积分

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

### Gamma递推式的分部积分逐项写出

从定义 $\Gamma(s+1)=\int_0^\infty t^se^{-t}dt$ 出发，取幂函数作被微分项、指数作被积分项。由于 $(t^s)'=st^{s-1}$、$\int e^{-t}dt=-e^{-t}$，得到
$$
\Gamma(s+1)=[-t^se^{-t}]_0^\infty
+s\int_0^\infty t^{s-1}e^{-t}dt.
$$
当 $\operatorname{Re}s>0$，0端的 $t^s$ 模趋0，∞端的指数压过幂函数，因此边界项为0，余下就是 $s\Gamma(s)$。先在积分定义成立的区域证明，再用递推向左延拓，保持这两个步骤的先后。

## 3. Beta把两端幂次与Gamma连接

<!-- STEPWISE-24:START -->
### 先匹配幂次，再代Gamma值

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
### 教材第七章·题4：Beta换元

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

### 教材第七章·题5：三重积分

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

## 4. psi与有限和：递推相减可以望远镜

定义 $\psi(s)=\Gamma'(s)/\Gamma(s)$。对递推取对数导数，得
$$
\psi(s+1)=\psi(s)+\frac1s,
\quad \psi(n+1)=-\gamma+\sum_{k=1}^n\frac1k.
$$
$\gamma=\lim_{n\to\infty}(\sum_{k=1}^n1/k-\ln n)$ 是欧拉常数，$\psi(1)=-\gamma$ 为常用初值。给分式和时先把每项改成psi相邻差，不必逐项积分。多Gamma乘积的导数也可先取对数再用psi，适用点须避开极点。

<!-- BANK-7:START -->
### 教材第七章·题3：psi关系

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

### 教材第七章·题6：级数和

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

教师11月4日5—7页、11月6日1—2页；教材§7.1—7.4。无穷乘积与大参数渐近后置；第七章题1—6已全部随对应知识列答；乘积/渐近专节仍待单独理论审查。
