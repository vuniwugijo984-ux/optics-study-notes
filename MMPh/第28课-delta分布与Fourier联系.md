# 第28课：delta分布与Fourier联系

关联：[[课程脉络]]；前置：积分与分部积分，本课先解释分布记号。核心：[[delta分布及其运算]]。

<a id="route-28"></a>
<!-- EXAM-FOCUS-28:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** δ先找抽样点及缩放权重，δ′把导数转给测试函数。

**教材题目对应：** 第10章题1。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

<!-- BEGINNER-REWRITE-20261206 -->

## 1. 一个很窄的脉冲，为什么能在积分中抽出一个值

取宽 $\varepsilon$、高 $1/\varepsilon$、中心在 $a$ 的矩形脉冲。它的面积恒为1。乘连续函数 $g(x)$ 再积分，窄区间上的 $g$ 都接近 $g(a)$，结果就趋 $g(a)$。

教材用 $\delta(x-a)$ 表示这个单位点源的积分作用：
$$
\int_{\mathbb R}\delta(x-a)g(x)dx=g(a).
$$
严谨定义先让 $g$ 取光滑、在有界区间外为0的“测试函数”，以对所有测试函数的作用来定义分布。做题时，先找抽样位置 $a$，再代入函数值。$x$ 有长度单位时，$\delta$ 有长度倒数单位，才能使积分总量为1。

## 2. 缩放和复合：根的位置与权重分开算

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

## 3. $\delta'$ 怎么积：一次分部积分产生负号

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
### 教材第十章·题1：δ函数性质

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

## 4. Fourier与三维点源：先写约定再用公式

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

## 学后短回想

$\delta$ 找根、除导数模、代值；$\delta'$ 把导数移给被乘函数并加负号。乘积先对测试函数验算。函数跳跃产生 $\delta$，斜率跳跃在二阶导数中产生 $\delta$。Fourier系数跟随所写正反变换约定。

## 来源依据

教师11月20日1—11页；教材§10.1及与积分有关的必要补充。第十章题1附本课，Green专题与题2—8见第32课；本课只作Fourier与δ联系，不称完整Fourier专题。

本课讲解顺序重新编排；用于说明步骤的算例为教学补充，教材原题、教师原页及其勘误分别保留。
