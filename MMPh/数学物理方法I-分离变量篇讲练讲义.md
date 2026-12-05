# 数学物理方法 I：分离变量篇讲练讲义

按教材定义与课堂方法学习，题目附在相关知识之后，解析可展开。教材原题与自编训练分别标注。

## 第38课：固定弦自由振动与模态展开

关联：[[课程脉络]]；前置：第26、29、33课；教材§13.1及*§13.2。

<a id="route-38"></a>
### 1. 先把定解问题完整写出

长为 $l$、两端固定的均匀弦，波速 $a>0$，求 $u(x,t)$ 满足
$$
u_{tt}=a^2u_{xx},\quad0<x<l,t>0;\qquad
u(0,t)=u(l,t)=0;\qquad
u(x,0)=\varphi(x),\ u_t(x,0)=\psi(x).
$$
方程说明每点如何变化，边界规定两端怎样运动，初值规定从什么形状和速度出发。分离变量先寻找形状与时间各占一个因子的特殊解 $u=X(x)T(t)$；最终用叠加组合出初始形状。

### 2. 分离常数与全部符号分支

代入并在因子非零处整理：$T''/(a^2T)=X''/X$。左边只依赖 $t$，右边只依赖 $x$，在乘积区域中相等就只能同为常数，记为 $-\lambda$。因此
$$
X''+\lambda X=0,\quad X(0)=X(l)=0,\qquad
T''+a^2\lambda T=0.
$$
先解空间问题，因为边界决定允许哪些 $\lambda$。

- $\lambda=0$：$X=Ax+B$，两端为0给 $A=B=0$。
- $\lambda=-\sigma^2<0$：$X=A\sinh\sigma x+B\cosh\sigma x$，先得 $B=0$，再由 $\sinh\sigma l\ne0$ 得 $A=0$。
- $\lambda=k^2>0$：$X=A\sin kx+B\cos kx$，先得 $B=0$；要 $A\ne0$，需 $\sin kl=0$，即 $k=n\pi/l,n=1,2,\ldots$。

允许的数 $\lambda_n=(n\pi/l)^2$ 称本征值，对应形状 $X_n=\sin(n\pi x/l)$ 称本征函数。其时间系数为 $A_n\cos\omega_nt+B_n\sin\omega_nt$，$\omega_n=an\pi/l$。

![[媒体库/逐步38-固定弦模态.png]]

图画前两个空间本征函数，横轴是同一平衡位置x，红色标记是固定端。图中的纵向幅度为归一化示意，实际系数由初值投影给出。

### 3. 怎样用初值确定所有系数

将各允许模态叠加：
$$
u=\sum_{n=1}^\infty[A_n\cos\omega_nt+B_n\sin\omega_nt]X_n(x).
$$
令 $t=0$，得 $\varphi=\sum A_nX_n$；对 $t$ 求导再代0，得 $\psi=\sum\omega_nB_nX_n$。用
$$
\int_0^lX_mX_ndx=\begin{cases}0,&m\ne n,\\l/2,&m=n,\end{cases}
$$
这里 $n$ 遍历所有模态，$m$ 是我们现在想单独取出的某一项。先对初位移等式两边乘 $X_m$ 并积分：
$$
\begin{aligned}
&\int_0^l\varphi(x)X_m(x)dx\\
&=\sum_{n=1}^\infty A_n\int_0^lX_nX_mdx\\
&=A_m\frac l2.
\end{aligned}
$$
当 $n\ne m$，对应积分为0；只有 $n=m$ 的一项留下。两边乘 $2/l$，就解出 $A_m$。对初速度等式同样处理，留下的是 $\omega_m B_m l/2$，所以还要多除以 $\omega_m$。把任意选定的下标 $m$ 改记为 $n$，得到
$$
A_n=\frac2l\int_0^l\varphi(x)\sin\frac{n\pi x}l\,dx,
$$
$$
B_n=\frac2{l\omega_n}\int_0^l\psi(x)\sin\frac{n\pi x}l\,dx.
$$
正交公式可由 $2\sin A\sin B=\cos(A-B)-\cos(A+B)$ 积分验证。初速度系数多除一个频率，来自时间求导，做题须保留。

<!-- BANK-13:START -->
#### 教材第十三章·题1：阻尼弦与回复力弦

**原题。** 求解第十一章习题第1题。

<details><summary>解析：给出带初边数据的通用解</summary>

**关键方法：** 空间仍用与端点对应的本征函数，每个系数解一个阻尼振子方程。

第十一章题1只要求建立方程，未另给弦长、端点和初值。按本章两端固定弦的情形，设长度 $l$、初位移 $\varphi$、初速度 $\psi$；其他边界须更换相应本征函数，不能凭原题唯一确定一个数值解。

写 $u_{tt}+2\beta u_t+\omega_0^2u-a^2u_{xx}=0$，其中 $a^2=T/\mu,2\beta=\alpha/\mu$，仅阻尼时 $\omega_0=0$，同时有回复力时 $\omega_0^2=k/\mu$。取 $u=\sum q_n(t)\sin(k_nx)$，投影后
$$
q_n''+2\beta q_n'+(a^2k_n^2+\omega_0^2)q_n=0,\quad
q_n(0)=\varphi_n,\ q_n'(0)=\psi_n.
$$
令 $\Omega_n^2=a^2k_n^2+\omega_0^2-\beta^2$，则
$$
u=\sum_{n=1}^\infty e^{-\beta t}
\left[\varphi_n\cos\Omega_nt+(\psi_n+\beta\varphi_n)\frac{\sin\Omega_nt}{\Omega_n}\right]\sin(k_nx).
$$
$\Omega_n=0$ 时取 $\sin(\Omega_nt)/\Omega_n=t$；$\Omega_n^2<0$ 时换为双曲函数。该形式逐项满足方程、固定端及给定两初值。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-1)。

#### 教材第十三章·题2：三角形初位移

**原题。** 长为 $l$、两端固定的均匀弦，初始时弦被拉开如图13.1，达到平衡后突然放手。求解此问题。

![[媒体库/第十三章习题2-原图13.1.png]]

<details><summary>完整解析</summary>

**关键方法：** 先照原图写分段初位移，再计算一个正弦投影系数。

原图顶点在 $(c,h)$，$0<c<l$。初位移为 $\varphi(x)=hx/c$（$0\le x\le c$）及 $h(l-x)/(l-c)$（$c\le x\le l$），放手时初速度0。方程 $u_{tt}=a^2u_{xx}$、两端位移0，故每模态只留余弦时间项。
$$
\varphi_n=\frac2l\left[\int_0^c\frac{hx}c\sin(k_nx)dx+
\int_c^l\frac{h(l-x)}{l-c}\sin(k_nx)dx\right]
=\frac{2hl^2\sin(n\pi c/l)}{n^2\pi^2c(l-c)}.
$$
分部积分后两段在 $c$ 的余弦边界项相消，只剩上式。因此
$$
u=\sum_{n=1}^\infty\frac{2hl^2\sin(n\pi c/l)}{n^2\pi^2c(l-c)}
\cos\frac{an\pi t}l\sin\frac{n\pi x}l.
$$
$c=l/2$ 时偶数模态为0，与初形关于中点对称一致。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-2)。

#### 教材第十三章·题3：抛物线初温

**原题。** 求解细杆的导热问题。杆长 $l$，两端（$x=0,l$）均保持为零度，初始温度分布为 $u|_{t=0}=hx(l-x)/l^2$。

<details><summary>完整解析</summary>

**关键方法：** 与固定弦使用相同空间正弦，时间因子改为衰减指数。

设热扩散率为 $\kappa>0$。投影初温，分部积分两次得
$$
\int_0^lx(l-x)\sin(k_nx)dx=\frac{2[1-(-1)^n]}{k_n^3},\qquad
\varphi_n=\frac{4h[1-(-1)^n]}{n^3\pi^3}.
$$
时间方程 $q_n'+\kappa k_n^2q_n=0$，所以
$$
u=\sum_{n=1}^\infty\frac{4h[1-(-1)^n]}{n^3\pi^3}
e^{-\kappa n^2\pi^2t/l^2}\sin\frac{n\pi x}l.
$$
偶数项为0，各项随时间衰减，最终温度趋0。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-3)。
<!-- BANK-13:END -->

### 4. 同一空间边界换方程后，哪些部分改变

热方程 $u_t=\kappa u_{xx}$、两端0，仍用相同 $X_n$；时间方程改为 $T_n'=-\kappa\lambda_nT_n$，所以 $u=\sum\varphi_ne^{-\kappa\lambda_nt}X_n$，只需一个初始条件。

左固定、右自由时，空间条件为 $X(0)=X'(l)=0$。从 $X=\sin kx$ 得 $\cos kl=0$，允许 $k=(n+1/2)\pi/l,n\ge0$。两端自由时还出现常数零模态，必须保留，不能沿用两固定端的 $n\ge1$。

**模态的物理含义：** 每个 $X_n$ 是一个可独立振动的空间形状，初始形状是这些形状的叠加。资料中写出无限和后，还要按初值光滑性检查收敛和逐项求导；分段光滑的折角形状可按相应展开意义理解，不能要求它在所有角点都有经典二阶导数。

### 本课回想

写方程与条件→设乘积→空间本征问题分正负零→边界筛波数→时间方程→初位移和初速度分别投影→代回检查。教材第十三章题1—3随对应考点。

### 来源依据

教材§13.1及*§13.2书页202—208；第十三章原题见完整题册。第17章正交展开不作本课前置，所需正交关系已在正文证明并说明其用途。


## 第39课：矩形区域的稳定问题

关联：[[课程脉络]]；前置：第31、38课；教材§13.3。

<a id="route-39"></a>
### 1. 一组边界决定本征函数，另一组决定系数

在 $0<x<a,0<y<b$ 解 $u_{xx}+u_{yy}=0$，先取 $u(0,y)=u(a,y)=u(x,0)=0,u(x,b)=g(x)$。设 $u=X(x)Y(y)$，得到 $X''/X=-Y''/Y=-\lambda$。

把两端齐次的 $x$ 边界用于本征问题：$X''+\lambda X=0,X(0)=X(a)=0$，所以 $X_n=\sin(k_nx),k_n=n\pi/a$。另一个方程为 $Y_n''-k_n^2Y_n=0$，它用双曲函数而非振荡正弦。由 $Y_n(0)=0$，可取 $Y_n=\sinh(k_ny)$。

![[媒体库/逐步39-矩形边界与坐标.png]]

坐标原点在左下，顶边y=b给定g(x)，其余三边为0；下面双曲正弦比值承接顶边，正弦承接左右边。

### 2. 把非齐次边界准确投影

写
$$
u=\sum_{n=1}^\infty g_n\frac{\sinh(k_ny)}{\sinh(k_nb)}\sin(k_nx),\qquad
g_n=\frac2a\int_0^ag(x)\sin(k_nx)dx.
$$
当 $y=b$，双曲函数比值为1，所以边界恰还原 $g$。当 $y=0$，分子为0。$x$ 方向求两次给 $-k_n^2$，$y$ 方向给 $+k_n^2$，在方程中相消。

若四边都有非零数据，可分成若干子问题，使每个子问题只有一组边界非零，再相加。每一份都要检查其余边界为0；角点处两边给的数值若不同，原问题就没有连续到该角点的经典解，不能悄悄修改数据。

### 3. 零法向导数与常数模态

若 $y=0,b$ 给 $u_y=0$，本征函数改为 $\cos(n\pi y/b)$，包括 $n=0$ 常数项。对非零 $n$，另一方向仍解 $X''-(n\pi/b)^2X=0$；对 $n=0$，解 $X''=0$，得到线性函数。常数模态承接边界数据的平均值。教材题5就需要这一步。

### 4. Poisson方程的双展开

若四边0且 $-\Delta u=f(x,y)$，取两个方向的正弦乘积，记 $k_m=m\pi/a,h_n=n\pi/b$。源项系数为
$$
f_{mn}=\frac4{ab}\int_0^a\int_0^bf(x,y)\sin(k_mx)\sin(h_ny)dy\,dx.
$$
因 $-\Delta(X_mY_n)=(k_m^2+h_n^2)X_mY_n$，各模态直接给 $u_{mn}=f_{mn}/(k_m^2+h_n^2)$。这里右端写成 $-\Delta u=f$，若题给 $\Delta u=f$，应先改对应符号。平移矩形的坐标时，源项也同步换元。

<!-- BANK-13:START -->
#### 教材第十三章·题5：上下绝热的矩形稳态

**原题。** 求解 $u_{xx}+u_{yy}=0$，$u(0,y)=u_0$，$u(a,y)=u_0[3(y/b)^2-2(y/b)^3]$，$u_y(x,0)=u_y(x,b)=0$，其中 $b$ 为已知常数。

<details><summary>完整解析</summary>

**关键方法：** 零导数边界用余弦，常数模态单独保留。

记 $g(y)=3(y/b)^2-2(y/b)^3$。余弦展开的常数项为 $\bar g=b^{-1}\int_0^bgdy=1/2$；其余系数
$$
g_n=\frac2b\int_0^bg(y)\cos(n\pi y/b)dy
=-\frac{24[1-(-1)^n]}{(n\pi)^4}.
$$
为计算它，令 $s=y/b$，对 $g(s)$ 分部积分两次，$g'(0)=g'(1)=0$，余下 $g''=6-12s$ 的积分，再积分即可得到上式。

常数模态在 $x$ 上满足 $X''=0$，两端值 $u_0,u_0/2$，给 $u_0(1-x/(2a))$。非零模态左端0、右端 $u_0g_n$，给双曲正弦比值。所以
$$
u=u_0\left(1-\frac{x}{2a}\right)
+u_0\sum_{n=1}^\infty g_n
\frac{\sinh(n\pi x/b)}{\sinh(n\pi a/b)}\cos\frac{n\pi y}b.
$$
对 $y$ 求导后上下边界都出现正弦0；逐项对 $x,y$ 求两次，双曲和三角的符号相消。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-5)。

#### 教材第十三章·题7：矩形Poisson问题

**原题。** 在矩形 $0\le x\le a,-b/2\le y\le b/2$ 中求解：(1) $\nabla^2u=-2$；(2) $\nabla^2u=-x^2y$；两题均有 $u|_{x=0,a}=u|_{y=\pm b/2}=0$。

<details><summary>逐分问解析</summary>

**关键方法：** 把纵坐标平移到 $[0,b]$，双正弦投影后用本征值除源项。

记 $k_m=m\pi/a,h_n=n\pi/b$，用 $X_{mn}=\sin(k_mx)\sin[h_n(y+b/2)]$，满足 $-\nabla^2X_{mn}=(k_m^2+h_n^2)X_{mn}$。若 $-\nabla^2u=f$，则
$$
u=\sum_{m,n\ge1}\frac{f_{mn}}{k_m^2+h_n^2}X_{mn},\qquad
f_{mn}=\frac4{ab}\int_0^a\int_{-b/2}^{b/2}fX_{mn}\,dy\,dx.
$$
(1) $f=2$，两积分分别为 $[1-(-1)^m]/k_m$、$[1-(-1)^n]/h_n$，所以 $f_{mn}=8[1-(-1)^m][1-(-1)^n]/(mn\pi^2)$。代入即为完整解，仅两个下标都奇数时非零。

(2) $f=x^2y$ 可分离。分部积分得
$$
I_m=\int_0^ax^2\sin k_mx\,dx
=-\frac{a^2(-1)^m}{k_m}+\frac{2[(-1)^m-1]}{k_m^3},
$$
$$
J_n=\int_{-b/2}^{b/2}y\sin[h_n(y+b/2)]dy
=-\frac{b[1+(-1)^n]}{2h_n}.
$$
故 $f_{mn}=4I_mJ_n/(ab)$，代入共用式。只有偶数 $n$ 留下，与源项关于 $y$ 的奇性一致。所有系数均已显式给出，无须再解积分方程。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-7)。
<!-- BANK-13:END -->

### 本课回想

两条齐次边界选正弦或余弦；另一方向解双曲式；非齐次边界投影定系数。Neumann边界保留零模态；Poisson双展开除以本征值之和。

### 来源依据

教材§13.3书页208—212，联系§13.6末段四边叠加；教材题5、7原题与完整系数附在相应部分。


## 第40课：多于两个自变量的分离变量

关联：[[课程脉络]]；前置：第38—39课；教材§13.4。

<a id="route-40"></a>
### 1. 每个独立方向分别完成一个本征问题

矩形膜 $0<x<a,0<y<b$ 的波动方程为 $u_{tt}=c^2(u_{xx}+u_{yy})$，四周固定。设 $u=X(x)Y(y)T(t)$，除以乘积后有 $T''/(c^2T)=X''/X+Y''/Y$。分别取 $X''/X=-\lambda,Y''/Y=-\mu$，得到三个常微分方程：
$$
X''+\lambda X=0,\quad Y''+\mu Y=0,\quad
T''+c^2(\lambda+\mu)T=0.
$$
边界分别给 $X_m=\sin(m\pi x/a)$、$Y_n=\sin(n\pi y/b)$，所以频率
$$
\Omega_{mn}=c\sqrt{(m\pi/a)^2+(n\pi/b)^2}.
$$
空间模态有两个下标，每个方向各一个；不同下标可能碰巧得到相同频率，仍是不同空间形状。

### 2. 两个方向的正交投影怎样连续进行

初位移 $\varphi(x,y)$ 写成 $\sum A_{mn}X_mY_n$。两边乘 $X_rY_s$ 对矩形积分，先用 $x$ 正交关系留下 $m=r$，再用 $y$ 正交关系留下 $n=s$；归一化乘积为 $(a/2)(b/2)=ab/4$，故
$$
A_{mn}=\frac4{ab}\int_0^a\int_0^b\varphi(x,y)X_mY_n\,dy\,dx.
$$
初速度系数同样投影后除 $\Omega_{mn}$。若 $\varphi=P(x)Q(y)$，二重积分可拆成两个一重积分，能减少运算；若不能分离，保留二重积分计算。

### 3. 三维热方程的对应形式

长方体三组对边均为0，取 $\sin(m\pi x/a)\sin(n\pi y/b)\sin(p\pi z/c)$。空间本征值为三项平方之和，热方程的时间因子为 $e^{-\kappa\lambda_{mnp}t}$，初温投影归一化系数是 $8/(abc)$。这来自三次使用一维正交关系，结构与二维一致。

<!-- BANK-13:START -->
#### 教材第十三章·题4：方形膜的横振动

**原题。** 一均匀各向同性的弹性薄膜，$0\le x\le l,0\le y\le l$，四周夹紧，初始位移为 $Axy(l-x)(l-y)$，初始速度为0。求解膜的横振动。

<details><summary>完整解析</summary>

**关键方法：** 四边零值选择两个正弦的乘积，初始函数可分离，两个投影分别计算。

设膜波速为 $c$，方程为 $u_{tt}=c^2(u_{xx}+u_{yy})$。本征函数 $\sin(m\pi x/l)\sin(n\pi y/l)$，频率 $\Omega_{mn}=c\pi\sqrt{m^2+n^2}/l$。初速度0，时间因子为 $\cos\Omega_{mn}t$。

用上一题的积分，初位移系数为
$$
A_{mn}=\frac{4A}{l^2}\frac{2l^3[1-(-1)^m]}{m^3\pi^3}
\frac{2l^3[1-(-1)^n]}{n^3\pi^3}
=\frac{16Al^4[1-(-1)^m][1-(-1)^n]}{m^3n^3\pi^6}.
$$
所以 $u=\sum_{m,n\ge1}A_{mn}\cos(\Omega_{mn}t)\sin(m\pi x/l)\sin(n\pi y/l)$。仅奇 $m$、奇 $n$ 模态出现。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-4)。
<!-- BANK-13:END -->

### 本课回想

每个方向单独按边界找本征函数→空间本征值相加→时间方程→按全部空间变量投影。波动频率取平方根，热衰减率直接用本征值。教材第十三章题4是方形膜的完整训练。

### 来源依据

教材§13.4书页212—214；本课先解释多重指标与归一化，再附原题投影计算。


## 第41课：受迫振动与模态响应

关联：[[课程脉络]]；前置：第32、38课；教材§13.5。

<a id="route-41"></a>
### 1. 右端也用相同的空间模态展开

两端固定弦满足 $u_{tt}-a^2u_{xx}=f(x,t)$。这里 $f$ 是方程已经除以线密度后的加速度源。若题给单位长度力 $q$，先写 $f=q/\mu$。

取 $u=\sum q_n(t)\sin(k_nx)$，源项也展开为 $f=\sum f_n(t)\sin(k_nx)$，其中 $k_n=n\pi/l$，$f_n=(2/l)\int_0^lf(x,t)\sin(k_nx)dx$。代入并用正交投影，得到
$$
q_n''+\Omega_n^2q_n=f_n(t),\qquad \Omega_n=ak_n.
$$
空间问题仍由固定端决定，外力改变每个模态的时间响应。

### 2. 一般时间响应保留卷积

若初位移、初速度的投影为 $\varphi_n,\psi_n$，第32课的初值核给
$$
q_n=\varphi_n\cos\Omega_nt+\frac{\psi_n}{\Omega_n}\sin\Omega_nt
+\int_0^t\frac{\sin[\Omega_n(t-\tau)]}{\Omega_n}f_n(\tau)d\tau.
$$
题给任意时间外力时，这个积分表示就是完整解；若给具体常数或正弦，还要把积分算完。

### 3. 常力、周期力与共振各算一次

零初值、常力 $f_n=F_n$，积分得到 $q_n=F_n(1-\cos\Omega_nt)/\Omega_n^2$。

零初值、$f_n=F_n\sin\omega t$，非共振时
$$
q_n=\frac{F_n}{\Omega_n^2-\omega^2}
\left(\sin\omega t-\frac\omega{\Omega_n}\sin\Omega_nt\right).
$$
第一项是同频特解，第二项调整初速度为0。若 $\omega=\Omega_n$，分母为0，要回到卷积或取极限，得到
$$
q_n=\frac{F_n}{2\Omega_n^2}(\sin\Omega_nt-\Omega_nt\cos\Omega_nt).
$$
含 $t$ 的增长项体现无阻尼模型的共振；若外力在该模态的投影 $F_n=0$，即使频率相等也不激发该模态。

<!-- BANK-13:START -->
#### 教材第十三章·题6：固定弦受恒定分布外力

**原题。** 求解 $u_{tt}-a^2u_{xx}=bx(l-x)$，$u(0,t)=u(l,t)=0$，$u(x,0)=u_t(x,0)=0$。

<details><summary>完整解析</summary>

**关键方法：** 先把外力投影，每个模态解零初值常力振子。

右端正弦系数 $f_n=4bl^2[1-(-1)^n]/(n^3\pi^3)$。令 $\Omega_n=an\pi/l$，时间方程为 $q_n''+\Omega_n^2q_n=f_n$，零初值给 $q_n=f_n(1-\cos\Omega_nt)/\Omega_n^2$。因此
$$
u=\sum_{n=1}^\infty\frac{4bl^4[1-(-1)^n]}{a^2n^5\pi^5}
\left(1-\cos\frac{an\pi t}l\right)\sin\frac{n\pi x}l.
$$
两初值为0；每一项的二阶时间导数与空间项相加恢复原力的投影。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-6)。
<!-- BANK-13:END -->

### 4. 边界外力先转换成齐次边界

本课的正弦基底预设两端固定。若右端直接给端力或端位移，先用下一课的辅助函数承接边界，再对余下未知量投影；原来的初值也需相应改变。端力与体力的单位、施加位置不同，不能直接放进同一个 $f_n$ 而省去边界转换。

### 本课回想

源项投影→每模态初值方程→卷积或明确母式→共振单独取极限→检查全部初值与边界。教材第十三章题6为常分布力，题8为端部周期力。

### 来源依据

教材§13.5书页214—220，初值Green核按第十章联系；常力与周期力的公式均包含初值修正。


## 第42课：非齐次边界条件的齐次化

关联：[[课程脉络]]；前置：第33、38—41课；教材§13.6。

<a id="route-42"></a>
### 1. 先让一个简单函数承担端点值

若 $u(0,t)=A(t),u(l,t)=B(t)$，选
$$
g(x,t)=(1-x/l)A(t)+(x/l)B(t),\qquad u=g+w.
$$
代 $x=0,l$，可见 $g$ 恰好承担原端点值，因此 $w(0,t)=w(l,t)=0$。$g$ 选择不唯一，选容易求导且满足边界的形式即可。

对热方程 $u_t-\kappa u_{xx}=f$，代入后把 $g$ 的项移到右边：
$$
w_t-\kappa w_{xx}=f-g_t+\kappa g_{xx},\qquad
w(x,0)=\varphi(x)-g(x,0).
$$
对波动方程则为
$$
w_{tt}-a^2w_{xx}=f-g_{tt}+a^2g_{xx},\quad
w(x,0)=\varphi-g(x,0),\quad w_t(x,0)=\psi-g_t(x,0).
$$
边界、方程和初值是同一次变量替换的三个结果，逐项写出后再解。

![[媒体库/逐步42-辅助函数与齐次边界.png]]

图取一个固定时刻的端值A=1、B=2；灰线g承接两端，橙线w两端为0，绿线为二者相加。纵坐标只示函数值，时间变化仍须在方程和初值中计算。

### 2. 端力边界怎样选辅助函数

杆左端固定、右端 $ESu_x(l,t)=F(t)$，可选 $g=xF(t)/(ES)$。它在左端为0，在右端导数为 $F/(ES)$。余下 $w$ 满足 $w(0,t)=w_x(l,t)=0$，因此采用混合本征函数 $\sin[(n+1/2)\pi x/l]$。

原初速度若为0，$w_t(x,0)=-xF'(0)/(ES)$，即使 $F(0)=0$ 也可能非零。教材题8中的 $F=A\sin\omega t$ 就会产生这个初速度修正。

### 3. 热方程的一个指数输入，先把时间系数算完

投影后若有 $w_n'+\lambda_nw_n=\nu H_ne^{-\nu t}$、$w_n(0)=-H_n$，乘 $e^{\lambda_nt}$，得
$$
e^{\lambda_nt}w_n(t)+H_n
=\nu H_n\int_0^te^{(\lambda_n-\nu)\tau}d\tau.
$$
当 $\lambda_n\ne\nu$，积分为 $[e^{(\lambda_n-\nu)t}-1]/(\lambda_n-\nu)$，整理后
$$
w_n=H_n\frac{\nu e^{-\nu t}-\lambda_ne^{-\lambda_nt}}{\lambda_n-\nu}.
$$
当两者相等，原积分直接为 $t$，得到 $w_n=H_n(\lambda_nt-1)e^{-\lambda_nt}$。原题参数与某模态重合时据此处理，完整解始终是 $u=g+\sum w_nX_n$。

<!-- BANK-13:START -->
#### 教材第十三章·题8：端部周期拉力

**原题。** 一细长杆，$x=0$ 端固定，$x=l$ 端受周期力 $A\sin\omega t$ 作用。设初位移和初速度均为0，求解此杆的纵振动问题。

<details><summary>完整解析，含共振</summary>

**关键方法：** 先构造承接端力的辅助函数，使余下未知量满足齐次边界。

方程 $u_{tt}=c^2u_{xx},c^2=E/\rho$，边界 $u(0,t)=0,ESu_x(l,t)=A\sin\omega t$。取 $g=Ax\sin\omega t/(ES)$，令 $u=g+w$，则 $w(0,t)=w_x(l,t)=0$。

新方程 $w_{tt}-c^2w_{xx}=A\omega^2x\sin\omega t/(ES)$，新初值 $w(x,0)=0,w_t(x,0)=-A\omega x/(ES)$。取 $k_n=(n+1/2)\pi/l,\Omega_n=ck_n$，并记
$$
B_n=\frac2l\int_0^l\frac{Ax}{ES}\sin k_nx\,dx
=\frac{2A(-1)^n}{ESl k_n^2}.
$$
于是模态方程 $w_n''+\Omega_n^2w_n=B_n\omega^2\sin\omega t$，$w_n(0)=0,w_n'(0)=-B_n\omega$。解得
$$
w_n=B_n\frac{\omega^2\sin\omega t-\omega\Omega_n\sin\Omega_nt}{\Omega_n^2-\omega^2},
\quad u=\frac{Ax}{ES}\sin\omega t+\sum_{n\ge0}w_n\sin k_nx.
$$
共振 $\omega=\Omega_n$ 时该模态取极限 $w_n=-\tfrac12B_n[\sin\Omega_nt+\Omega_nt\cos\Omega_nt]$。保留辅助函数，右端拉力由它明确承担，余下级数的右端导数为0。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-8)。

#### 教材第十三章·题9：非齐次端位移与一个混合模态

**原题。** 求解 $u_{tt}-a^2u_{xx}=0$，$u(0,t)=\cos(\pi at/l),u_x(l,t)=0$，$u(x,0)=\cos(\pi x/l),u_t(x,0)=\sin(\pi x/(2l))$。

<details><summary>完整解析</summary>

**关键方法：** 先挑出已经满足非齐次边界和初位移的一个已知解。

取 $g=\cos(\pi x/l)\cos(\pi at/l)$，它满足原方程、两个边界和原初位移，初速度为0。故 $w=u-g$ 满足左端0、右端零导数，初位移0，初速度恰为最低混合模态 $\sin(\pi x/(2l))$。它的频率为 $a\pi/(2l)$，所以
$$
\boxed{u=\cos\frac{\pi x}l\cos\frac{\pi at}l
+\frac{2l}{\pi a}\sin\frac{\pi x}{2l}\sin\frac{\pi at}{2l}.}
$$
对时间求一次再代0，第二项系数与频率相消，得到题给初速度。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-9)。

#### 教材第十三章·题10：端温度作简谐变化

**原题。** 求解 $u_t-\kappa u_{xx}=0$，$u(0,t)=Ae^{i\omega t},u(l,t)=0,u(x,0)=0$。

<details><summary>完整解析</summary>

**关键方法：** 承接边界的线性函数也随时间变，方程右端和初值都要同步改变。

取 $g=A(1-x/l)e^{i\omega t}$，令 $u=g+w$。则 $w$ 两端为0，满足 $w_t-\kappa w_{xx}=-i\omega g$、$w(x,0)=-A(1-x/l)$。

记 $k_n=n\pi/l,\lambda_n=\kappa k_n^2,H_n=2A/(n\pi)$。$g$ 的第 $n$ 个系数为 $H_ne^{i\omega t}$；模态方程 $w_n'+\lambda_nw_n=-i\omega H_ne^{i\omega t}$、$w_n(0)=-H_n$。乘积分因子 $e^{\lambda_nt}$ 从0积分，得
$$
\boxed{u=A(1-x/l)e^{i\omega t}
-\sum_{n=1}^\infty H_n\frac{\lambda_ne^{-\lambda_nt}+i\omega e^{i\omega t}}{\lambda_n+i\omega}\sin k_nx.}
$$
若取实温度场，最后取实部。初始内部值由线性函数的正弦展开相消；当 $A\ne0$，$x=0,t=0$ 数据不相容，经典解按 $t>0$ 的边界及内部初值理解。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-10)。

#### 教材第十三章·题11：两端指数衰减温度

**原题。** 求解 $u_t-\kappa u_{xx}=0$，$u(0,t)=Ae^{-\alpha^2\kappa t},u(l,t)=Be^{-\beta^2\kappa t},u(x,0)=0$。

<details><summary>完整解析，含参数重合</summary>

**关键方法：** 先承接两端值，再用一阶模态方程处理每一个指数输入。

令 $\nu_1=\alpha^2\kappa,\nu_2=\beta^2\kappa$，取 $g=A(1-x/l)e^{-\nu_1t}+Bx e^{-\nu_2t}/l$。令 $u=g+w$，则 $w$ 两端0，$w_t-\kappa w_{xx}=-g_t$，$w(x,0)=-g(x,0)$。

记 $\lambda_n=\kappa(n\pi/l)^2$，$H_{n1}=2A/(n\pi),H_{n2}=2B(-1)^{n+1}/(n\pi)$。每个边界指数对第 $n$ 模态的贡献为
$$
w_{nj}(t)=H_{nj}\frac{\nu_je^{-\nu_jt}-\lambda_ne^{-\lambda_nt}}{\lambda_n-\nu_j}.
$$
这是解 $w_{nj}'+\lambda_nw_{nj}=\nu_jH_{nj}e^{-\nu_jt}$、$w_{nj}(0)=-H_{nj}$ 得到的。若 $\nu_j=\lambda_n$，取极限
$$
w_{nj}=H_{nj}(\lambda_nt-1)e^{-\lambda_nt}.
$$
完整解为 $u=g+\sum_{n\ge1}(w_{n1}+w_{n2})\sin(n\pi x/l)$。该形式包括 $\alpha,\beta$ 与本征波数重合的情况。与上一题一样，非零端温度在初边角点可能不相容，内部初值与 $t>0$ 边界分别核对。

</details>

[本题原页与全章题册](第十三章教材习题-原题与完整解答.html#ch13-11)。
<!-- BANK-13:END -->

### 4. 回代检查与初边角点

先把 $x$ 代到各边界，检查 $g$ 承担原数据、$w$ 给0；再令 $t=0$，检查辅助函数与新初值相加恢复原初值；最后用新方程核对源项正负。

若热题同时给内部初温0、端点在 $t=0$ 后立即非零，初边角点数据不相容。可在 $t>0$ 满足边界，并在内部趋回初值；这不等于存在连续到整个闭区域的经典解。保留原题并写明取值范围，避免擅自改动端点数据。

### 本课回想

构造 $g$ 满足原边界→令 $w=u-g$→重写方程与全部初值→按齐次边界选基底→模态求解→最后加回 $g$。教材第十三章题8—11附在下方，参数重合已单列。

### 来源依据

教材§13.6书页220—225；杆端力边界同时对应教师12月2日7—8页，原页移项勘误保留在第33课。各原题的系数计算详见题后解析。
