# 第25课：Laplace变换与初值问题

关联：[[课程脉络]]；前置：实积分、线性微分方程；需要的代数与卷积在本课解释。核心：[[Laplace变换与初值方程]]。

<a id="route-25"></a>
## 1. 一条主线：把求导变成代数，再反变换

Laplace（拉普拉斯）变换定义为
$$
F(s)=\mathcal L[f](s)=\int_0^\infty e^{-st}f(t)dt.
$$
$t$ 通常为时间，$s$ 是复频率，单位为时间倒数；$F$ 的单位为 $f$ 的单位乘时间。局部可积且具有指数增长上界是常用充分条件，例如 $|f(t)|\le Me^{\sigma_0t}$ 在充分大 $t$ 成立时，对 $\operatorname{Re}s>\sigma_0$ 绝对收敛。积分存在域与积分求得的代数式延拓域须区分。

例如 $\mathcal L[e^{bt}]=1/(s-b)$ 的积分只对 $\operatorname{Re}s>\operatorname{Re}b$ 存在，不能因右式在其他点也能写就说原积分也收敛。

## 2. 最少母式，配合平移与部分分式

| 时域 $t\ge0$ | 像函数 | 常用条件 |
| --- | --- | --- |
| $1$ | $1/s$ | $\operatorname{Re}s>0$ |
| $t^n$ | $n!/s^{n+1}$ | $n=0,1,\ldots$，$\operatorname{Re}s>0$ |
| $e^{bt}$ | $1/(s-b)$ | $\operatorname{Re}s>\operatorname{Re}b$ |
| $\cos\omega t$ | $s/(s^2+\omega^2)$ | 实 $\omega$，$\operatorname{Re}s>0$ |
| $\sin\omega t$ | $\omega/(s^2+\omega^2)$ | 同上 |
| $t^{\alpha-1}$ | $\Gamma(\alpha)/s^\alpha$ | $\operatorname{Re}\alpha>0$，右半平面取一致对数分支 |

令 $H(t-a)$ 为阶跃：$t<a$ 时0，$t>a$ 时1，单点值不影响普通积分。两种平移必须分开：
$$
\mathcal L[e^{bt}f(t)]=F(s-b),\qquad
\mathcal L[H(t-a)f(t-a)]=e^{-as}F(s),\quad a\ge0.
$$
前式改变增长率，后式延迟整段波形。若写 $H(t-a)f(t)$，要先将 $f(t)$ 改写成以 $t-a$ 为自变量的表达式，不能直接照抄后式。

## 3. 导数与积分性质为什么带初值

分部积分给
$$
\mathcal L[f']=sF-f(0+),\qquad
\mathcal L[f'']=s^2F-sf(0+)-f'(0+).
$$
前提是对应函数/导数满足使积分与无穷远边界项合法的条件。减去的项来自0端，不是可省的“常数修正”。对从0起的积分：
$$
\mathcal L\left[\int_0^tf(\tau)d\tau\right]=F(s)/s.
$$
对卷积 $(f*g)(t)=\int_0^tf(\tau)g(t-\tau)d\tau$，在绝对收敛半平面换序得 $\mathcal L[f*g]=FG$。它把两个系统连续作用时的“过去累积”化成乘积。

<details class="background"><summary>教师原页</summary>

![[媒体库/第25课-教师2026-11-06原页07.png]]

上部正是 $f'\mapsto sF-f(0)$，下部把时域积分对应到像函数除以 $s$。Laplace为拉普拉斯；Heaviside为亥维赛阶跃。教师主段材料缺页，本课定义、反变换与完整解题步骤由教材补齐。

</details>

## 4. 完整带练：初值要在第一行代进去

**自编。** $y''+y=1$，$y(0)=y'(0)=0$。取变换：
$$
(s^2Y-sy(0)-y'(0))+Y=\frac1s,
\quad Y=\frac1{s(s^2+1)}=\frac1s-\frac{s}{s^2+1}.
$$
逐项反变换得 $y=1-\cos t$。核验 $y''+y=\cos t+1-\cos t=1$，两个初值都满足。若右端改为 $H(t-a)$，用延迟得 $H(t-a)[1-\cos(t-a)]$。

**教师RL动机补齐。** 电感 $L>0$、电阻 $R>0$ 串联接恒压 $E_0$，$L i'+Ri=E_0$、$i(0)=i_0$。取变换再部分分式得
$$
i(t)=\frac{E_0}{R}+\left(i_0-\frac{E_0}{R}\right)e^{-Rt/L}.
$$
检查初值、稳态 $E_0/R$、时间常数 $L/R$，都比单记闭式可靠。

## 5. 反变换的选法

有理式优先部分分式：$(s+a)^{-n}$ 对应 $t^{n-1}e^{-at}/(n-1)!$。出现 $e^{-as}$ 先取出延迟；乘积可能用卷积。必要时用Bromwich反演
$$
f(t)=\frac1{2\pi i}\int_{\sigma-i\infty}^{\sigma+i\infty}e^{st}F(s)ds,
$$
$\sigma$ 在所有相关奇性右侧，积分按截断极限理解并需相应反演条件；分段光滑时跳点得到左右平均。对适合闭合且弧积分消失的式子，再由留数计算，不能把任何增长的像函数都机械当成普通函数的变换。

## 6. 练习与答案

1. 反变换 $1/(s+2)^3$。
2. 反变换 $e^{-3s}/(s^2+4)$。
3. 解 $y'+2y=0,y(0)=3$。

<details><summary>完整答案</summary>

1. $t^2e^{-2t}/2$。
2. $\tfrac12H(t-3)\sin[2(t-3)]$；系数 $1/2$ 来自正弦母式的分子应是2。
3. $sY-3+2Y=0$，故 $Y=3/(s+2)$，$y=3e^{-2t}$。

</details>

## 最小记忆包与反馈

写变换定义/存在域→每个导数带初值→解代数式→分式/平移/卷积→验方程和全部初值。我的变换等式：______；不确定处：______。

## 来源依据

教师11月6日2—7页只含引入与部分性质；教材§8.1—8.4补主线。原电路动机按一般符号整理；本课其余练习自编。复杂电路原图题、级数和及全章原题后置。
