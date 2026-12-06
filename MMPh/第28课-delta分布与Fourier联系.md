# 第28课：delta分布与Fourier联系

关联：[[课程脉络]]；前置：积分与分部积分，本课先解释分布记号。核心：[[delta分布及其运算]]。

<a id="route-28"></a>
<!-- EXAM-FOCUS-28:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** δ先找抽样点及缩放权重，δ′把导数转给测试函数。

**教材题目对应：** 第10章题1。查题见[[第十章教材习题-原题与完整解答|第10章原题与答案]]。

<!-- EXAM-FOCUS:END -->

## 1. 点源怎样有有限总量

矩形脉冲宽度趋0、高度反比增长，总面积仍可为1。极限不能作为某个处处有限的普通函数理解，应该看它对积分的作用。取光滑、在有界区间外为0的测试函数 $\varphi$，定义
$$
\langle\delta,\varphi\rangle=\varphi(0),\qquad
\int\delta(x-a)\varphi(x)dx=\varphi(a).
$$
Dirac delta译狄拉克δ分布。测试函数像一个平滑探测窗口，分布给出对每个窗口的读数；$\delta$ 的总权为1，不能把“除0外为0”误读成积分为0。若 $x$ 有长度单位，$\delta(x)$ 的单位是长度的倒数。

## 2. 抽样、缩放、复合：先找根再算权重

<!-- STEPWISE-28:START -->
### 缩放系数先用换元核对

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

## 3. 分布导数：把导数转交给测试函数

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

## 4. Fourier约定与三维点源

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

## 5. 训练与答案

1. 算 $\int_{\mathbb R}e^x\delta(2x-4)dx$。
2. 化简 $x\delta'(x)$。
3. 若连续 $u$ 的斜率在 $a$ 跳跃 $J$，$u''$ 含哪项点源？

<details><summary>答案</summary>

1. $e^2/2$，根2、权重 $1/2$。
2. $-\delta(x)$，由乘积公式 $g(0)=0,g'(0)=1$。
3. 含 $J\delta(x-a)$，此外为分段普通二阶导数；连续性排除了 $\delta'$ 项。

</details>

## 最小记忆包与反馈

δ先抽样与缩放，δ导数先转交测试函数；复合先查简单根；Fourier先写正反变换约定；点源检查包围面通量。我的作用式：______；不确定处：______。

## 来源依据

教师11月20日1—11页；教材§10.1及与积分有关的必要补充。第十章题1附本课，Green专题与题2—8见第32课；本课只作Fourier与δ联系，不称完整Fourier专题。
