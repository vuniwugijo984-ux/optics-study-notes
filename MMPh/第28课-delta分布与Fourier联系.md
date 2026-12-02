# 第28课：delta分布与Fourier联系

关联：[[课程脉络]]；前置：积分与分部积分，本课先解释分布记号。核心：[[delta分布及其运算]]。

<a id="route-28"></a>
## 1. 点源怎样有有限总量

矩形脉冲宽度趋0、高度反比增长，总面积仍可为1。极限不能作为某个处处有限的普通函数理解，应该看它对积分的作用。取光滑、在有界区间外为0的测试函数 $\varphi$，定义
$$
\langle\delta,\varphi\rangle=\varphi(0),\qquad
\int\delta(x-a)\varphi(x)dx=\varphi(a).
$$
Dirac delta译狄拉克δ分布。测试函数像一个平滑探测窗口，分布给出对每个窗口的读数；$\delta$ 的总权为1，不能把“除0外为0”误读成积分为0。若 $x$ 有长度单位，$\delta(x)$ 的单位是长度的倒数。

## 2. 抽样、缩放、复合：先找根再算权重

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

教师11月20日1—11页；教材§10.1及与积分有关的必要补充。完整Green函数专题和第十章全部原题后置；本课不冒充完整Fourier变换专题。
