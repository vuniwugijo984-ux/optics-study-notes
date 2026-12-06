# 第25课：Laplace变换与初值问题

关联：[[课程脉络]]；前置：实积分、线性微分方程；需要的代数与卷积在本课解释。核心：[[Laplace变换与初值方程]]。

<a id="route-25"></a>
<!-- EXAM-FOCUS-25:START -->
### 本课先学什么，题目会怎样问

**本课要能完成：** 写变换和全部初值，解像函数，再反变换并代回原问题。

**教材题目对应：** 第8章题1—8，电路原图在题5。查题见[[第八章教材习题-原题与完整解答|第8章原题与答案]]。

<!-- EXAM-FOCUS:END -->

## 1. 一条主线：把求导变成代数，再反变换

Laplace（拉普拉斯）变换定义为
$$
F(p)=\mathcal L[f](p)=\int_0^\infty e^{-pt}f(t)dt.
$$
$t$ 通常为时间，$p$ 是复频率，单位为时间倒数；$F$ 的单位为 $f$ 的单位乘时间。局部可积且具有指数增长上界是常用充分条件，例如 $|f(t)|\le Me^{\sigma_0t}$ 在充分大 $t$ 成立时，对 $\operatorname{Re}p>\sigma_0$ 绝对收敛。积分存在域与积分求得的代数式延拓域须区分。

例如 $\mathcal L[e^{bt}]=1/(p-b)$ 的积分只对 $\operatorname{Re}p>\operatorname{Re}b$ 存在，不能因右式在其他点也能写就说原积分也收敛。

## 2. 最少母式，配合平移与部分分式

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
### 教材第八章·题1：正变换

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

### 教材第八章·题2：周期函数的变换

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

### 教材第八章·题3：绝对正弦与锯齿函数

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

## 3. 导数与积分性质为什么带初值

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

### 导数变换中的初值项来自哪里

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

## 4. 完整带练：初值要在第一行代进去

<!-- STEPWISE-25:START -->
### 先把带练的代数式单独解出来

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
### 教材第八章·题4：反变换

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

### 教材第八章·题5：电路与积分方程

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

## 5. 反变换的选法

有理式优先部分分式：$(p+a)^{-n}$ 对应 $t^{n-1}e^{-at}/(n-1)!$。出现 $e^{-ap}$ 先取出延迟；乘积可能用卷积。必要时用Bromwich反演
$$
f(t)=\frac1{2\pi i}\int_{\sigma-i\infty}^{\sigma+i\infty}e^{pt}F(p)dp,
$$
$\sigma$ 在所有相关奇性右侧，积分按截断极限理解并需相应反演条件；分段光滑时跳点得到左右平均。对适合闭合且弧积分消失的式子，再由留数计算，不能把任何增长的像函数都机械当成普通函数的变换。

<!-- BANK-8:START -->
### 教材第八章·题6：用变换求实积分

**原题。** 利用Laplace变换计算：(1) $\int_0^\infty(e^{-ax}-e^{-bx})\cos(cx)/x\,dx,a,b,c>0$；(2) $\int_0^\infty(1-\cos bx)/x^2dx,b>0$；(3) $\int_0^\infty\sin(xt)/[x(x^2+1)]dx$。

<details><summary>逐分问解析</summary>

**关键方法：** 对参数求导使积分变成基本变换，再用零参数值定常数。

(1) 对 $b$ 求导，得到 $\int_0^\infty e^{-bx}\cos cx\,dx=b/(b^2+c^2)$。在 $b=a$ 时原积分0，从 $a$ 积到 $b$，结果为 $\tfrac12\log[(b^2+c^2)/(a^2+c^2)]$。

(2) 对 $b$ 求导后为 $\int_0^\infty\sin bx/x\,dx=\pi/2$，而 $b=0$ 时为0，得 $\pi b/2$。可先加指数衰减再取极限，保证求导步骤的端点处理合法。

(3) 记 $I(t)$。当 $t\ge0$，$I'(t)=\int_0^\infty\cos xt/(1+x^2)dx=\pi e^{-t}/2$，且 $I(0)=0$，所以 $I(t)=\pi(1-e^{-t})/2$。负 $t$ 时用奇性延伸为 $\tfrac\pi2\operatorname{sgn}(t)(1-e^{-|t|})$。

</details>

[本题原页与全章题册](第八章教材习题-原题与完整解答.html#ch8-6)。

### 教材第八章·题7：普遍反演公式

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

### 教材第八章·题8：级数和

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

## 6. 练习与答案

1. 反变换 $1/(p+2)^3$。
2. 反变换 $e^{-3s}/(p^2+4)$。
3. 解 $y'+2y=0,y(0)=3$。

<details><summary>完整答案</summary>

1. $t^2e^{-2t}/2$。
2. $\tfrac12\eta(t-3)\sin[2(t-3)]$；系数 $1/2$ 来自正弦母式的分子应是2。
3. $pY-3+2Y=0$，故 $Y=3/(p+2)$，$y=3e^{-2t}$。

</details>

## 最小记忆包与反馈

写变换定义/存在域→每个导数带初值→解代数式→分式/平移/卷积→验方程和全部初值。我的变换等式：______；不确定处：______。

## 来源依据

教师11月6日2—7页只含引入与部分性质；教材§8.1—8.5及章末题补主线。原电路动机按一般符号整理；本课其余练习自编。第八章原图电路、级数和及题1—8已随对应知识编入。
