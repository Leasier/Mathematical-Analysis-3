### Fourier 级数的系数与基本计算

我们先前讨论过通过多项式来一致逼近闭区间上的连续函数——这是一种通过“简单”的函数族来表示一般函数的方式。但当目标函数是周期函数，由于多项式通常不具有周期性，在远离展开点时可能会迅速偏离周期函数。

因此，若要逼近周期函数，最自然的可能是用本身具有周期性的“简单”函数，如三角函数系：

$$
1, \quad \cos x, \sin x, \quad \cos 2x, \sin 2x, \quad \cdots
$$

自然，就像高等代数中研究标准正交基一样，我们期待所采取的“简单”函数也构成一族“正交基”。首先定义连续（周期）函数的内积。

#### 定义：实连续函数空间的内积

在函数空间 $C[-\pi, \pi]$ 上定义内积：

$$
\langle f, g \rangle = \int_{-\pi}^{\pi} f(x) g(x) \text{d} x
$$

~~在《数学分析（一）》或《数学分析 (II)》中我们已经学过如何验证这确是一个内积了，不再赘述。~~

称 $f, g \in C[-\pi, \pi]$ 正交，若 $\langle f, g \rangle = 0$。

#### 定理：三角函数系的正交性

内容：

- (1) $\langle 1, 1 \rangle = 2 \pi$。
- (2) $\forall n \in \mathbb{N}_+, \langle 1, \cos nx \rangle = \langle 1, \sin nx \rangle = 0$。
- (3) $\forall n, m \in \mathbb{N}_+, \langle \cos nx, \cos mx \rangle = \langle \sin nx, \sin mx \rangle = \pi \delta_{n, m}, \langle \cos nx, \sin mx \rangle = 0$。

~~在《数学分析（一）》或《数学分析 (II)》中我们已经学过如何验证上面的等式了，不再赘述。~~

------

总之，三角函数系构成一组正交函数系；当然你也可以把它归一化得到标准正交函数系：

$$
\frac{1}{\sqrt{2 \pi}}, \quad \frac{\cos x}{\sqrt{\pi}}, \frac{\sin x}{\sqrt{\pi}}, \quad \frac{\cos 2x}{\sqrt{\pi}}, \frac{\sin 2x}{\sqrt{\pi}}, \quad \cdots
$$

下面我们默认采取未归一化的形式，因此 Fourier 系数中将会自然出现 $\dfrac{1}{\pi}, \dfrac{a_0}{2}$ 之类的系数。

#### 定义：三角多项式与三角级数

形如

$$
\frac{a_0}{2} + \sum_{n = 1}^N (a_n \cos nx + b_n \sin nx)
$$

的有限和称为次数不超过 $N$ 的三角多项式。同时可以写出对应的级数

$$
\frac{a_0}{2} + \sum_{n = 1}^{+\infty} (a_n \cos nx + b_n \sin nx)
$$

称为三角级数。此处不预设其敛散性。

------

现在有了“多项式”，我们自然需要考虑如何提取其系数。首先来看一致收敛的情形。

#### 定理：Euler-Fourier 公式

内容：

- 设三角级数在 $[-\pi, \pi]$ 上一致收敛到和函数 $f$，即

$$
\frac{a_0}{2} + \sum_{k = 1}^N (a_k \cos kx + b_k \sin kx) \rightrightarrows f(x), x \in [-\pi, \pi]
$$

- 则 $f \in C[-\pi, \pi]$，且有

$$
\begin{aligned}
a_n = \frac{1}{\pi} \int_{-\pi}^{\pi} f(x) \cos nx \text{d} x, &\quad n \in \mathbb{N} \\
b_n = \frac{1}{\pi} \int_{-\pi}^{\pi} f(x) \sin nx \text{d} x, &\quad n \in \mathbb{N}_+
\end{aligned}
$$

证明：

- 首先由三角级数中各项连续可知其一致收敛到的 $f$ 也连续。
- 对于常数项，直接积分（或者说，求其与 $1$ 的内积）得到

$$
\int_{-\pi}^{\pi} f(x) \text{d} x = \frac{a_0}{2} \int_{-\pi}^{\pi} 1 \text{d} x + \sum_{k = 1}^{+\infty} \left( a_k \int_{-\pi}^{\pi} \cos kx \text{d} x + b_k \int_{-\pi}^{\pi} \sin kx \text{d} x \right) = \pi a_0
$$

- 也即 $a_0 = \dfrac{1}{\pi} \displaystyle\int_{-\pi}^{\pi} f(x) \text{d} x$。
- 对于 $a_n \ (n \in \mathbb{N}_+)$，乘上 $\cos nx$ 积分（或者说，求其与 $\cos nx$ 的内积）得到

$$
\int_{-\pi}^{\pi} f(x) \cos nx \text{d} x = \frac{a_0}{2} \int_{-\pi}^{\pi} \cos nx \text{d} x + \sum_{k = 1}^{+\infty} \left( a_k \int_{-\pi}^{\pi} \cos kx \cos nx \text{d} x + b_k \int_{-\pi}^{\pi} \sin kx \cos nx \text{d} x \right) = \pi a_n
$$

- 也即 $a_n = \dfrac{1}{\pi} \displaystyle\int_{-\pi}^{\pi} f(x) \cos nx \text{d} x$。同理可知 $b_n = \dfrac{1}{\pi} \displaystyle\int_{-\pi}^{\pi} f(x) \sin nx \text{d} x$。

------

上面我们从一个已知一致收敛的三角级数出发，推出其系数必由和函数的积分给出。现在我们反过来，把 Euler-Fourier 公式作为定义，而不预先要求级数收敛。

#### 定义：Fourier 系数与 Fourier 级数

设 $f$ 有周期为 $2 \pi$，且 $f \in R[-\pi, \pi]$、或 $f$ 在 $[-\pi, \pi]$ 上存在有限个瑕点但瑕积分 $\displaystyle\int_{-\pi}^{\pi} |f(x)| \text{d} x$ 收敛（常略作广义绝对可积），定义

$$
\begin{aligned}
a_n &= \frac{1}{\pi} \int_{-\pi}^{\pi} f(x) \cos nx \text{d} x, &\quad n \in \mathbb{N} \\
b_n &= \frac{1}{\pi} \int_{-\pi}^{\pi} f(x) \sin nx \text{d} x, &\quad n \in \mathbb{N}_+
\end{aligned}
$$

称为 $f$ 的 Fourier 系数，并称相应的三角级数为 $f$ 的 Fourier 级数，记作

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} (a_n \cos nx + b_n \sin nx)
$$

这里的系数对瑕积分情形也存在，是因为 $|f(x) \cos nx|, |f(x) \sin nx| \leq |f(x)|$，这意味着这一系列瑕积分绝对收敛。同时我们可以初步估计一下系数的取值范围：

$$
|a_n|, |b_n| \leq \frac{1}{\pi} \int_{-\pi}^{\pi} |f(x)| \text{d} x
$$

故 Fourier 系数总是有界。

由于 Fourier 系数用积分定义，改变函数在有限个点的取值，不会影响其可积性或瑕积分的敛散性，亦不会影响其 Fourier 系数的取值，故 Fourier 级数不能唯一决定原函数；但连续函数的情形则不然。

#### 定理：连续函数的 Fourier 级数唯一

内容：设 $f, g \in C(\mathbb{R})$ 有周期为 $2 \pi$，若二者的 Fourier 系数逐项相同，则 $f = g$。

证明：

- 只需说明：对有周期为 $2 \pi$ 的 $h = f - g \in C(\mathbb{R})$ 而言，若 $h$ 的 Fourier 级数逐项为 $0$，则 $h = 0$。
- 假设 $h \neq 0$，则 $\exists x_0 \in \mathbb{R}, \text{s.t. } h(x_0) \neq 0$（不妨设 $h(x_0) > 0$，否则可将 $h$ 换为 $-h$），由连续性可知

$$
\exists \delta \in \left( 0, \frac{\pi}{2} \right), m > 0, \text{s.t. } \forall x \in U(x_0, \delta), h(x) \geq m
$$

- 同时设 $h$ 在 $\mathbb{R}$ 上（也即一个周期上）有界为 $M > m$。
- 构造一次三角多项式

$$
T_0(x) = 1 + \cos(x - x_0) - \cos \delta
$$

- 在 $U(x_0, \delta)$ 中它 $> 1$、在 $[x_0 - \pi, x_0 + \pi] \backslash U(x_0, \delta)$ 中它的绝对值 $\leq 1$。令 $q = T_0 \left( x_0 + \dfrac{\delta}{2} \right) > 1$，则 $T_0$ 在 $\overline{U \left( x_0, \dfrac{\delta}{2} \right)}$ 中 $\geq q$。
- 令 $T = T_0^N$，其仍为三角多项式，则

$$
\begin{aligned}
0 &= \int_{x_0 - \pi}^{x_0 + \pi} h(x) T_0(x)^N \text{d} x \\
&= \int_{x_0 - \pi}^{x_0 - \delta} h(x) T_0(x)^N \text{d} x + \int_{x_0 - \delta}^{x_0 + \delta} h(x) T_0(x)^N \text{d} x + \int_{x_0 + \delta}^{x_0 + \pi} h(x) T_0(x)^N \text{d} x \\
&\geq \int_{x_0 - \frac{\delta}{2}}^{x_0 + \frac{\delta}{2}} h(x) T_0(x)^N \text{d} x - 2M(\pi - \delta) \\
&\geq m \delta q^N - 2M(\pi - \delta) \to +\infty \ (N \to +\infty)
\end{aligned}
$$

- 矛盾！故 $h = 0$。

------

下面考虑 $2 \pi$ 周期函数的 Fourier 级数的计算。可以将 $[-\pi, \pi]$ 平移到任何 $[c, c + 2 \pi]$ 上积分。特别地：

- 若 $f$ 为奇函数，则 $a_n = 0, b_n = \dfrac{2}{\pi} \displaystyle\int_0^{\pi} f(x) \sin nx \text{d} x$。
- 若 $f$ 为偶函数，则 $a_n = \dfrac{2}{\pi} \displaystyle\int_0^{\pi} f(x) \cos nx \text{d} x, b_n = 0$。

注意端点处的有限个例外不影响积分值。

[例 1] 锯齿波：求 $2 \pi$ 周期函数 $f(x) = x \ (-\pi \leq x < \pi)$ 的 Fourier 级数。

由 $f$ 为奇函数可知 $a_n = 0$，并求得

$$
b_n = \frac{2}{\pi} \int_0^{\pi} x \sin nx \text{d} x = \frac{2}{\pi} \left. \left( \frac{\sin nx}{n^2} - \frac{x \cos nx}{n} \right) \right|_0^{\pi} = \frac{2 (-1)^{n + 1}}{n}
$$

故其 Fourier 级数为

$$
f(x) \sim \sum_{n = 1}^{+\infty} \frac{2 (-1)^{n + 1}}{n} \sin nx
$$

[例 2] 求 $2 \pi$ 周期函数 $f(x) = \dfrac{\pi - x}{2} \ (0 \leq x < 2 \pi)$ 的 Fourier 级数。

注意其周期延拓在 $[-\pi, \pi]$ 中除 $0$ 外为奇函数，故 $a_n = 0$，并求得

$$
b_n = \frac{1}{\pi} \int_0^{2 \pi} \frac{\pi - x}{2} \sin nx \text{d} x = \frac{1}{n}
$$

故其 Fourier 级数为

$$
f(x) \sim \sum_{n = 1}^{+\infty} \frac{\sin nx}{n}
$$

[例 3] 求 $2 \pi$ 周期函数 $f(x) = x^2 \ (0 \leq x < 2 \pi)$ 的 Fourier 级数。

$$
\begin{aligned}
a_0 &= \frac{1}{\pi} \int_0^{2 \pi} x^2 \text{d} x = \frac{8 \pi^2}{3} \\
a_n &= \frac{1}{\pi} \int_0^{2 \pi} x^2 \cos nx \text{d} x = \frac{4}{n^2} \\
b_n &= \frac{1}{\pi} \int_0^{2 \pi} x^2 \sin nx \text{d} x = -\frac{4 \pi}{n}
\end{aligned}
$$

故其 Fourier 级数为

$$
f(x) \sim \frac{4 \pi^2}{3} + \sum_{n = 1}^{+\infty} \left( \frac{4}{n^2} \cos nx - \frac{4 \pi}{n} \sin nx \right)
$$

[例 4] 矩形波：求 $2 \pi$ 周期函数 $f(x) = E_1 \ (-\pi \leq x < 0), f(x) = E_2 \ (0 \leq x < \pi)$ 的 Fourier 级数。

注意其减去 $\dfrac{E_1 + E_2}{2}$ 后，除有限个点外为奇函数，故

$$
a_0 = E_1 + E_2, \quad a_n = 0 \ (n \in \mathbb{N}_+)
$$

同时算得

$$
b_n = \frac{1}{\pi} \left( E_1 \int_{-\pi}^0 \sin nx \text{d} x + E_2 \int_0^{\pi} \sin nx \text{d} x \right) = \begin{cases}
0, &\quad n \text{ 为偶数} \\
\dfrac{2(E_2 - E_1)}{n \pi}, &\quad n \text{ 为奇数}
\end{cases}
$$

故其 Fourier 级数为

$$
f(x) \sim \frac{E_1 + E_2}{2} + \frac{2(E_2 - E_1)}{\pi} \sum_{k = 1}^{+\infty} \frac{\sin((2k - 1)x)}{2k - 1}
$$

[例 5] 求 $2 \pi$ 周期函数 $f(x) = x^2 \ (-\pi \leq x < \pi)$ 的 Fourier 级数。

注意跟例 3 不同，这次 $f$ 为偶函数，故 $b_n = 0$，且算得

$$
\begin{aligned}
a_0 &= \frac{1}{\pi} \int_{-\pi}^{\pi} x^2 \text{d} x = \frac{2 \pi^2}{3} \\
a_n &= \frac{1}{\pi} \int_{-\pi}^{\pi} x^2 \cos nx \text{d} x = \frac{4(-1)^n}{n^2}
\end{aligned}
$$

故其 Fourier 级数为

$$
f(x) \sim \frac{\pi^2}{3} + \sum_{n = 1}^{+\infty} \frac{4(-1)^n}{n^2} \cos nx
$$

------

接下来考虑一般的有周期为 $2l$ 的函数——这无非是简单的伸缩变换。

设 $f \in R[-l, l]$ 有周期为 $2l \ (l > 0)$，命系数

$$
\begin{aligned}
a_n &= \frac{1}{l} \int_{-l}^l f(x) \cos \frac{n \pi x}{l} \text{d} x, &\quad n \in \mathbb{N} \\
b_n &= \frac{1}{l} \int_{-l}^l f(x) \sin \frac{n \pi x}{l} \text{d} x, &\quad n \in \mathbb{N}_+
\end{aligned}
$$

则其 Fourier 级数为

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} \left( a_n \cos \frac{n \pi x}{l} + b_n \sin \frac{n \pi x}{l} \right)
$$

[例 6] 求 $\pi$ 周期函数 $f(x) = x \cos x \ \left( -\dfrac{\pi}{2} \leq x < \dfrac{\pi}{2} \right)$ 的 Fourier 级数。

此时 $l = \dfrac{\pi}{2}$，由 $f$ 为奇函数可知 $a_n = 0$，且算得

$$
\begin{aligned}
b_n &= \frac{4}{\pi} \int_0^{\frac{\pi}{2}} x \cos x \sin 2nx \text{d} x \\
&= \frac{2}{\pi} \int_0^{\frac{\pi}{2}} x(\sin((2n + 1)x) + \sin((2n - 1)x)) \text{d} x \\
&= \frac{2}{\pi} \left. \left( \left( \frac{\sin((2n + 1)x)}{(2n + 1)^2} - \frac{x \cos((2n + 1)x)}{2n + 1} \right) + \left( \frac{\sin((2n - 1)x)}{(2n - 1)^2} - \frac{x \cos((2n - 1)x)}{2n - 1} \right) \right) \right|_0^{\frac{\pi}{2}} \\
&= \frac{2(-1)^n}{\pi} \left( \frac{1}{(2n + 1)^2} - \frac{1}{(2n - 1)^2} \right)
\end{aligned}
$$

则其 Fourier 级数为

$$
f(x) \sim \frac{2}{\pi} \sum_{n = 1}^{+\infty} (-1)^n \left( \frac{1}{(2n + 1)^2} - \frac{1}{(2n - 1)^2} \right) \sin 2nx
$$

------

若只给出了半个周期（如 $[0, l]$）上的函数，如何补齐另外半个周期？常用的方法自然包括延拓为奇函数和偶函数两种。

#### 定义：正弦级数与余弦级数

设 $f$ 在 $[0, l]$ 上 Riemann 可积或广义绝对可积。令

$$
b_n = \frac{2}{l} \int_0^l f(x) \sin \frac{n \pi x}{l} \text{d} x, \quad n \in \mathbb{N}_+
$$

所得

$$
f(x) \sim \sum_{n = 1}^{+\infty} b_n \sin \frac{n \pi x}{l}
$$

称为 $f$ 对应的正弦级数，这对应于 $f$ 奇延拓到 $[-l, l]$ 上的结果；特别地端点值不影响 Fourier 级数。类似地，令

$$
a_n = \frac{2}{l} \int_0^l f(x) \cos \frac{n \pi x}{l} \text{d} x, \quad n \in \mathbb{N}
$$

所得

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} a_n \cos \frac{n \pi x}{l}
$$

称为 $f$ 对应的余弦级数，这对应于 $f$ 偶延拓到 $[-l, l]$ 上的结果；特别地端点值也不影响 Fourier 级数。

[例 7] 求 $f(x) = x + 1 \ (0 \leq x \leq 1)$ 的正弦级数和余弦级数。

这里 $l = 1$。先求正弦级数：

$$
\begin{aligned}
& b_n = 2 \int_0^1 (x + 1) \sin n \pi x \text{d} x = \frac{2(1 - 2(-1)^n)}{n \pi} \\
\Rightarrow \ & f(x) \sim \frac{2}{\pi} \sum_{n = 1}^{+\infty} \frac{1 - 2(-1)^n}{n} \sin n \pi x
\end{aligned}
$$

再求余弦级数：

$$
\begin{aligned}
& a_0 = 2 \int_0^1 (x + 1) \text{d} x = 3 \\
& a_n = 2 \int_0^1 (x + 1) \cos n \pi x \text{d} x = \frac{2((-1)^n - 1)}{n^2 \pi^2} \\
\Rightarrow \ & f(x) \sim \frac{3}{2} - \frac{4}{\pi^2} \sum_{k = 1}^{+\infty} \frac{\cos((2k - 1) \pi x)}{(2k - 1)^2}
\end{aligned}
$$

#### 命题：平移后的 Fourier 级数

内容：设 $2l$ 周期函数 $f$ 的 Fourier 级数为

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} \left( a_n \cos \frac{n \pi x}{l} + b_n \sin \frac{n \pi x}{l} \right)
$$

- (1) 设 $c \in \mathbb{R}$，则 $f + c$ 的 Fourier 级数为

$$
f(x) + c \sim \left( \frac{a_0}{2} + c \right) + \sum_{n = 1}^{+\infty} \left( a_n \cos \frac{n \pi x}{l} + b_n \sin \frac{n \pi x}{l} \right)
$$

- (2) 设 $x_0 \in \mathbb{R}$，则 $f(x - x_0)$ 的 Fourier 级数为

$$
f(x - x_0) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} \left( \left( a_n \cos \frac{n \pi x_0}{l} - b_n \sin \frac{n \pi x_0}{l} \right) \cos \frac{n \pi x}{l} + \left( a_n \sin \frac{n \pi x_0}{l} + b_n \cos \frac{n \pi x_0}{l} \right) \sin \frac{n \pi x}{l} \right)
$$

证明略。

### Fourier 级数的点收敛性

下面先给出一个 Riemann-Lebesgue 引理稍加推广的形式。

#### Riemann-Lebesgue 引理

内容：设 $f$ 在 $[a, b]$ 上 Riemann 可积或广义绝对可积，则

$$
\lim_{\lambda \to +\infty} \int_a^b f(x) \sin \lambda x \text{d} x = 0, \quad \lim_{\lambda \to +\infty} \int_a^b f(x) \cos \lambda x \text{d} x = 0
$$

证明：

- 这里我们只补充广义绝对可积的情形。不失一般性地，假设 $a$ 为唯一瑕点。
- 任给 $\epsilon > 0$，由广义绝对可积可知

$$
\exists \delta \in (0, b - a), \text{s.t. } \int_a^{a + \delta} |f(x)| \text{d} x < \frac{\epsilon}{2}
$$

- 因此任给 $\lambda \in \mathbb{R}$，皆有

$$
\left| \int_a^{a + \delta} f(x) \sin \lambda x \text{d} x \right| \leq \int_a^{a + \delta} |f(x)| \text{d} x < \frac{\epsilon}{2}
$$

- 与此同时，由于 $f \in R[a + \delta, b]$，由 Riemann 可积情形的 Riemann-Lebesgue 引理可知

$$
\exists \Lambda \in \mathbb{R}, \text{s.t. } \forall \lambda > \Lambda, \left| \int_{a + \delta}^b f(x) \sin \lambda x \text{d} x \right| < \frac{\epsilon}{2}
$$

- 因此对这些 $\lambda$ 也有

$$
\left| \int_a^b f(x) \sin \lambda x \text{d} x \right| \leq \left| \int_a^{a + \delta} f(x) \sin \lambda x \text{d} x \right| + \left| \int_{a + \delta}^b f(x) \sin \lambda x \text{d} x \right| < \frac{\epsilon}{2} + \frac{\epsilon}{2} = \epsilon
$$

- 由 $\epsilon$ 的任意性，明所欲证。

#### 定义：Dirichlet 核

设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积，记 Fourier 级数的部分和为

$$
S_n(x) = \frac{a_0}{2} + \sum_{k = 1}^n (a_k \cos kx + b_k \sin kx)
$$

注意有限和可以直接交换求和与积分，计算得到

$$
\begin{aligned}
S_n(x) &= \frac{1}{2 \pi} \int_{-\pi}^{\pi} f(u) \text{d} u + \sum_{k = 1}^n \left( \frac{\cos kx}{\pi} \int_{-\pi}^{\pi} f(u) \cos ku \text{d} u + \frac{\sin kx}{\pi} \int_{-\pi}^{\pi} f(u) \sin ku \text{d} u \right) \\
&= \frac{1}{\pi} \int_{-\pi}^{\pi} f(u) \left( \frac{1}{2} + \sum_{k = 1}^n (\cos kx \cos ku + \sin kx \sin ku) \right) \text{d} u \\
&= \frac{1}{\pi} \int_{-\pi}^{\pi} f(u) \left( \frac{1}{2} + \sum_{k = 1}^n  \cos(k(x - u)) \right) \text{d} u \\
&\triangleq \int_{-\pi}^{\pi} f(u) D_n(x - u) \text{d} u
\end{aligned}
$$

其中

$$
D_n(t) \triangleq \frac{1}{\pi} \left( \frac{1}{2} + \sum_{k = 1}^n \cos kt \right) = \begin{cases}
\dfrac{n + \frac{1}{2}}{\pi}, &\quad t = 2k \pi, k \in \mathbb{Z} \\
\dfrac{\sin((n + \frac{1}{2}) t)}{2 \pi \sin \frac{t}{2}}, &\quad \text{otherwise}
\end{cases}
$$

称为 Dirichlet 核。$n \in \mathbb{N}$ 确定时，它是偶函数，也是 $2 \pi$ 周期函数。

换元 $t = u - x$，根据被积函数的周期性将积分区间平移回 $[-\pi, \pi]$，再利用 $D_n$ 的偶性，就得到部分和的积分表示：

$$
S_n(x) = \int_{-\pi}^{\pi} f(x + t) D_n(t) \text{d} t = \int_0^{\pi} (f(x + t) + f(x - t)) D_n(t) \text{d} t
$$

这样，我们将 Fourier 级数的点收敛问题完全转化为含参积分的极限问题，此时 $n \to +\infty$ 为参数。

#### 命题：Dirichlet 核的基本性质

内容：

- (1) $\displaystyle\int_{-\pi}^{\pi} D_n(t) \text{d} t = 1, \int_0^{\pi} D_n(t) \text{d} t = \frac{1}{2}$。
- (2) $\displaystyle\lim_{n \to +\infty} \int_0^{\pi} \frac{\sin((n + \frac{1}{2}) t)}{t} \text{d} t = \lim_{n \to +\infty} \int_0^{\pi} \frac{\sin((n + \frac{1}{2}) t)}{2 \sin \frac{t}{2}} \text{d} t = \frac{\pi}{2}$。

证明：

- (1) 逐项积分即得。
- (2) 第二个等号只需代入 $D_n(t)$ 的分解式后逐项积分，下面证明第一个等号，即

$$
\lim_{n \to +\infty} \int_0^{\pi} q(t) \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t = 0, \quad q(t) = \begin{cases}
0, &\quad t = 0 \\
\dfrac{1}{2 \sin \frac{t}{2}} - \dfrac{1}{t}, &\quad t \neq 0
\end{cases}
$$

- 由 Taylor 展开可以算得 $q(t) = \dfrac{t}{24} + O(t^3) \ (t \to 0)$，则 $q \in C[0, \pi]$，故由 Riemann-Lebesgue 引理即证。

#### 命题：Dirichlet 积分

内容：

$$
\int_0^{+\infty} \frac{\sin x}{x} \text{d} x = \frac{\pi}{2}
$$

证明：由 Dirichlet 判别法可知该广义积分收敛。设 $n \in \mathbb{N}_+$，换元 $t = \dfrac{x}{n + \frac{1}{2}}$，则由上一命题 (2) 即得

$$
\begin{aligned}
& \int_0^{+\infty} \frac{\sin x}{x} \text{d} x \\
= \ & \lim_{n \to +\infty} \int_0^{(n + \frac{1}{2}) \pi} \frac{\sin x}{x} \text{d} x \\
= \ & \lim_{n \to +\infty} \int_0^{\pi} \frac{\sin((n + \frac{1}{2}) t)}{t} \text{d} t \\
= \ & \frac{\pi}{2}
\end{aligned}
$$

#### 命题：Dirichlet 核的集中性

内容：任意给定 $\delta \in (0, \pi)$，有

$$
\lim_{n \to +\infty} \int_{-\delta}^{\delta} D_n(t) \text{d} t = 1, \quad \lim_{n \to +\infty} \int_0^{\delta} D_n(t) \text{d} t = \frac{1}{2}
$$

证明：

- 注意函数 $\dfrac{1}{2 \sin \frac{t}{2}}$ 在 $[\delta, \pi]$ 上连续，于是由 Riemann-Lebesgue 引理可知

$$
\lim_{n \to +\infty} \int_{\delta}^{\pi} D_n(t) \text{d} t = 0
$$

- 故有

$$
\lim_{n \to +\infty} \int_0^{\delta} D_n(t) \text{d} t = \frac{1}{2} - \lim_{n \to +\infty} \int_{\delta}^{\pi} D_n(t) \text{d} t = \frac{1}{2}
$$

- 另一式由 $D_n(t)$ 的偶性即得。

------

接下来正式进入 Fourier 级数点收敛性的讨论。固定 $x_0 \in \mathbb{R}$，考虑候选极限 $\eta \in \mathbb{R}$，令

$$
G_{\eta}(t) = f(x_0 + t) + f(x_0 - t) - 2 \eta
$$

则有

$$
S_n(x_0) - \eta = \int_0^{\pi} G_{\eta}(t) D_n(t) \text{d} t
$$

只需考虑右边的积分。

#### Riemann 局部化定理

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积，则其 Fourier 级数在 $x_0$ 处的敛散性与收敛时的值，只由 $f$ 在 $x_0$ 的任意小邻域内的性质决定。

证明：

- 任意给定 $\delta \in (0, \pi)$，注意函数 $\dfrac{G_{\eta}(t)}{2 \sin \frac{t}{2}}$ 在 $[\delta, \pi]$ 上 Riemann 可积或广义绝对可积，于是由 Riemann-Lebesgue 引理可知

$$
\lim_{n \to +\infty} \int_{\delta}^{\pi} D_n(t) \text{d} t = 0
$$

- 于是 $\displaystyle\lim_{n \to +\infty} S_n(x_0) = \eta$ 当且仅当 $\displaystyle\int_0^{\delta} G_{\eta}(t) D_n(t) \text{d} t = 0$，这只涉及 $f$ 在 $U(x_0, \delta)$ 上的取值。

#### 引理：带权分母替换

内容：设 $\delta \in (0, \pi]$，$h$ 在 $[0, \delta]$ 上 Riemann 可积或广义绝对可积，则

$$
\lim_{n \to +\infty} \int_0^{\delta} h(t) \sin \left( \left( n + \frac{1}{2} \right) t \right) \left( \frac{1}{2 \sin \frac{t}{2}} - \frac{1}{t} \right) \text{d} t = 0
$$

证明：由 $h$ 在 $[0, \delta]$ 上 Riemann 可积或广义绝对可积、$q$ 在 $[0, \delta]$ 上连续可知，$hq$ 仍在 $[0, \delta]$ 上 Riemann 可积或广义绝对可积。进而由 Riemann-Lebesgue 引理即证。

> _Rmk._ 这意味着两种分母对应的积分序列同敛散，且收敛时极限相等。

#### 定理：收敛性条件 (convergence condition, CC)

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。固定 $x_0, \eta \in \mathbb{R}$，有

$$
\lim_{n \to +\infty} S_n(x_0) = \eta \Leftrightarrow \exists \delta \in (0, \pi], \text{s.t. } \lim_{n \to +\infty} \int_0^{\delta} \frac{G_{\eta}(t)}{t} \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t = 0 \quad (\text{CC})
$$

证明无非是上面几个结论的组合，此处不再赘述。

------

接下来我们将介绍几个基于 CC 的收敛条件——它们都在研究如何使 CC 中的积分趋于 $0$。

#### 定理：Dirichlet-1 条件 / 单调性

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。设 $x_0 \in \mathbb{R}$，若存在 $\delta \in (0, \pi]$，使得 $f$ 在 $(x_0 - \delta, x_0)$ 和 $(x_0, x_0 + \delta)$ 上分别单调且具有有限极限，则

$$
\lim_{n \to +\infty} S_n(x_0) = \frac{f(x_0^+) + f(x_0^-)}{2}
$$

证明：

- 记 $\eta^+ = f(x_0^+), \eta^- = f(x_0^-)$，令 $\eta = \dfrac{\eta^+ + \eta^-}{2}$，将 CC 的分子拆成

$$
G_{\eta}(t) = (f(x_0 + t) - \eta^+) + (f(x_0 - t) - \eta^-)
$$

- 两项分别单调，且在 $t \to 0^+$ 时趋于 $0$。分开处理，下面只考虑右侧的 $g(t) = f(x_0 + t) - \eta^+$，欲证

$$
\lim_{n \to +\infty} \int_0^{\delta} \frac{g(t)}{t} \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t = 0
$$

- 欲控制其绝对值小于给定的 $\epsilon > 0$。考虑拆成两段：
- - (1) 由 Dirichlet 积分的收敛性可知

$$
\exists M > 0, \text{s.t. } \forall 0 < a < b, \left| \int_a^b \frac{\sin x}{x} \text{d} x \right| \leq M
$$

- - 由 $\displaystyle\lim_{t \to 0} g(t) = 0$ 可知 $\exists \rho \in (0, \delta), \text{s.t. } |g(\rho)| < \dfrac{\epsilon}{2M}$。
- - 令 $\lambda = n + \dfrac{1}{2}$，由 $g$ 的单调性和积分第二中值定理可知存在 $\xi \in [0, \rho]$，使得

$$
\begin{aligned}
& \left| \int_0^{\rho} g(t) \frac{\sin \lambda t}{t} \text{d} t \right| \\
= \ & \left| g(\rho) \int_{\xi}^{\rho} \frac{\sin \lambda t}{t} \text{d} t \right| \\
= \ & |g(\rho)| \cdot \left| \int_{\lambda \xi}^{\lambda \rho} \frac{\sin \lambda u}{u} \text{d} u \right| &\quad (\text{换元 } u = \lambda t) \\
< \ & \frac{\epsilon}{2M} \cdot M \\
= \ & \frac{\epsilon}{2}
\end{aligned}
$$

- - (2) 当 $t$ 远离 $0$，$\dfrac{g(t)}{t}$ 可积，于是可以使用 Riemann-Lebesgue 引理。
- 其余细节不再赘述。总之明所欲证。

#### 命题：带权 Dirichlet 积分

内容：设 $f$ 满足上述局部单侧条件，则

$$
\lim_{\lambda \to +\infty} \int_0^{\delta} f(x_0 \pm t) \frac{\sin \lambda t}{t} \text{d} t = \frac{\pi}{2} f(x_0^{\pm})
$$

证明：将被积函数减去 $\eta^{\pm}$，同 Dirichlet-1 条件的证明可知差的积分趋于 $0$；同时由 Dirichlet 积分的结果可知剩余部分正是 $\dfrac{\pi}{2} \eta^{\pm}$。相加即得。

#### 定理：Dirichlet-2 条件 / 有界变差性

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。设 $x_0 \in \mathbb{R}$，若存在 $\delta \in (0, \pi]$，使得 $f$ 在 $(x_0 - \delta, x_0)$ 和 $(x_0, x_0 + \delta)$ 上分别为有界变差函数，则

$$
\lim_{n \to +\infty} S_n(x_0) = \frac{f(x_0^+) + f(x_0^-)}{2}
$$

证明：将有界变差函数分解为单调递增函数之差，将二者在邻域外作有界的周期延拓，对延拓后的两个函数分别应用 Dirichlet-1 条件，再相减即得。

------

#### 定理：可导条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。设 $x_0 \in \mathbb{R}$，若 $f$ 在 $x_0$ 处可导，则

$$
\lim_{n \to +\infty} S_n(x_0) = f(x_0)
$$

- 特别地，若 $f$ 在 $(-\pi, \pi)$ 上可导，则 $S_n(x) \to f(x), x \in (-\pi, \pi)$。

证明：

- 令 $\eta = f(x_0)$，由有限增量公式可知

$$
f(x_0 + t) = f(x_0) + f'(x_0) t + o(t), \quad f(x_0 - t) = f(x_0) - f'(x_0) t + o(t)
$$

- 故 $\displaystyle\lim_{t \to 0^+} \frac{G_{\eta}(t)}{t} = 0$。也就是说，$\dfrac{G_{\eta}(t)}{t}$ 在 $0$ 附近有界、在远离 $0$ 处 Riemann 可积或广义绝对可积，对 $t = 0$ 补充定义为 $0$，由 Riemann-Lebesgue 引理和 CC 即证。

#### 定义：分段可导

设 $f$ 在 $[a, b]$ 上有定义，若存在分割 $a = x_0 < \cdots < x_n = b$，使得 $f$ 在每个 $(x_{i - 1}, x_i)$ 内可导，在分点处具有相应的单侧极限、以及有限的广义单侧导数，则称 $f$ 在 $[a, b]$ 上分段可导。此处广义单侧导数定义为

$$
f'_+(x) = \lim_{h \to 0^+} \frac{f(x + h) - f(x^+)}{h}, \quad f'_-(x) = \lim_{h \to 0^-} \frac{f(x + h) - f(x^-)}{h}
$$

这里对端点来说，我们只要求区间内侧的条件。

#### 定理：分段可导条件

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上分段可导，则

$$
S_n(x) \to \frac{1}{2} (f(x^+) + f(x^-)), \quad x \in \mathbb{R}
$$

证明：

- 任给 $x \in \mathbb{R}$，令 $\eta = \dfrac{1}{2} (f(x^+) + f(x^-))$，则

$$
\lim_{t \to 0^+} \frac{G_{\eta}(t)}{t} = f'_+(x) - f'_-(x)
$$

- 由分段可导可知该极限有限。故同可导条件的证明，由 Riemann-Lebesgue 引理和 CC 即证。

------

#### 定理：Dini 条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。设 $x_0 \in \mathbb{R}$，若存在 $\delta \in (0, \pi], \eta \in \mathbb{R}$，使得

$$
\int_0^{\delta} \left| \frac{G_{\eta}(t)}{t} \right| \text{d} t < +\infty
$$

- 则 $\displaystyle\lim_{n \to +\infty} S_n(x_0) = \eta$。

证明：由广义 Riemann-Lebesgue 引理即得。

#### 定理：Lipschitz 条件 / 局部 $\alpha$-Hölder 连续性条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。设 $x_0 \in \mathbb{R}$，若存在 $L > 0, \delta > 0, \alpha \in (0, 1]$，使得

$$
\forall |t| < \delta, |f(x_0 + t) - f(x_0)| \leq L|t|^{\alpha}
$$

- 则 $\displaystyle\lim_{n \to +\infty} S_n(x_0) = f(x_0)$。

证明：

- 取 $\eta = f(x_0)$，则

$$
\forall t \in (0, \delta), |G_{\eta}(t)| \leq |f(x_0 + t) - f(x_0)| + |f(x_0 - t) - f(x_0)| \leq 2Lt^{\alpha}
$$

- 于是有

$$
\int_0^{\delta} \left| \frac{G_{\eta}(t)}{t} \right| \text{d} t \leq \int_0^{\delta} 2Lt^{\alpha - 1} \text{d} t = \frac{2L \delta^{\alpha}}{\alpha} < +\infty
$$

- 故由 Dini 条件即得。

------

有了收敛条件，就可以对具体的函数确定其 Fourier 级数的和函数：先算出系数，再验证某个收敛条件，最后由单侧极限与延拓方式读出各点的值。要注意端点处的值通常不是 $f$ 在该点的函数值。

前面几个例子中的周期延拓都有界且分段单调，故由 Dirichlet-1 条件，相应的 Fourier 级数在每一点都收敛到 $\dfrac{f(x^+) + f(x^-)}{2}$。下面补上它们的和函数。

[例 1] 中 $f(x) = x \ (-\pi \leq x < \pi)$。当 $-\pi < x < \pi$ 时 $f$ 连续，故收敛到 $x$；当 $x = \pm \pi$ 时，周期延拓在两侧的极限分别为 $\pi$ 与 $-\pi$，故收敛到 $0$。于是

$$
\sum_{n = 1}^{+\infty} \frac{2(-1)^{n+1}}{n} \sin nx = \begin{cases}
x, &\quad -\pi < x < \pi \\
0, &\quad x = \pm \pi
\end{cases}
$$

[例 2] 中 $f(x) = \dfrac{\pi - x}{2} \ (0 \leq x < 2 \pi)$ 的周期延拓在 $0$ 两侧的极限为 $f(0^+) = \dfrac{\pi}{2}$ 与 $f(0^-) = f(2 \pi^-) = -\dfrac{\pi}{2}$，故

$$
\sum_{n = 1}^{+\infty} \frac{\sin nx}{n} = \begin{cases}
\frac{\pi - x}{2}, &\quad 0 < x < 2 \pi \\
0, &\quad x = 0, 2 \pi
\end{cases}
$$

[例 3] 中 $f(x) = x^2 \ (0 \leq x < 2 \pi)$ 的周期延拓在 $0$ 与 $2 \pi$ 两侧的极限为 $0$ 与 $4 \pi^2$，故

$$
\frac{4 \pi^2}{3} + \sum_{n = 1}^{+\infty} \left( \frac{4}{n^2} \cos nx - \frac{4 \pi}{n} \sin nx \right) = \begin{cases}
x^2, &\quad 0 < x < 2 \pi \\
2 \pi^2, &\quad x = 0, 2 \pi
\end{cases}
$$

注意端点的值是两侧极限的平均 $\dfrac{0 + 4 \pi^2}{2} = 2 \pi^2$，既不是 $0$ 也不是 $4 \pi^2$。

[例 4] 的矩形波由有界分段单调性可知

$$
\frac{E_1 + E_2}{2} + \frac{2(E_2 - E_1)}{\pi} \sum_{n = 1}^{+\infty} \frac{\sin((2n - 1)x)}{2n - 1} = \begin{cases}
E_1, &\quad -\pi < x < 0 \\
E_2, &\quad 0 < x < \pi \\
\dfrac{E_1 + E_2}{2}, &\quad x = 0, \pm \pi
\end{cases}
$$

取 $E_1 \neq E_2$，由 $0 < x < \pi$ 的结果整理得

$$
\sum_{n = 1}^{+\infty} \frac{\sin((2n - 1)x)}{2n - 1} = \begin{cases}
\dfrac{\pi}{4}, &\quad 0 < x < \pi \\
-\dfrac{\pi}{4}, &\quad -\pi < x < 0
\end{cases}
$$

取 $x = \dfrac{\pi}{2}$，此时 $\sin \dfrac{(2n - 1)\pi}{2} = (-1)^{n - 1}$，故

$$
\sum_{n = 1}^{+\infty} \frac{(-1)^{n - 1}}{2n - 1} = \frac{\pi}{4}
$$

[例 5] 中 $f(x) = x^2 \ (-\pi \leq x < \pi)$ 的周期延拓在端点处也连续，两侧极限均为 $\pi^2$，故

$$
x^2 = \frac{\pi^2}{3} + \sum_{n = 1}^{+\infty} \frac{4(-1)^n}{n^2} \cos nx, \quad -\pi \leq x \leq \pi
$$

取 $x = 0$ 得 $\displaystyle\sum_{n = 1}^{+\infty} \frac{(-1)^{n-1}}{n^2} = \frac{\pi^2}{12}$，取 $x = \pi$ 得 $\displaystyle\sum_{n = 1}^{+\infty} \frac{1}{n^2} = \frac{\pi^2}{6}$。

[例 8] 求 $2 \pi$ 周期函数 $f(x) = -\pi \ (-\pi \leq x < 0), f(x) = x \ (0 \leq x < \pi)$ 的 Fourier 级数与和函数。

$$
\begin{aligned}
\frac{a_0}{2} &= \frac{1}{2 \pi} \left( -\pi^2 + \frac{\pi^2}{2} \right) = -\frac{\pi}{4} \\
a_n &= \frac{1}{\pi} \left( \int_{-\pi}^0 -\pi \cos nx \text{d} x + \int_0^{\pi} x \cos nx \text{d} x \right) = \frac{(-1)^n - 1}{\pi n^2} \\
b_n &= \frac{1}{\pi} \left( \int_{-\pi}^0 -\pi \sin nx \text{d} x + \int_0^{\pi} x \sin nx \text{d} x \right) = \frac{1 - 2(-1)^n}{n}
\end{aligned}
$$

$f$ 的周期延拓有界且分段单调，故由 Dirichlet-1 条件可知

$$
-\frac{\pi}{4} + \sum_{n = 1}^{+\infty} \left( \frac{(-1)^n - 1}{\pi n^2} \cos nx + \frac{1 - 2(-1)^n}{n} \sin nx \right) = \begin{cases}
-\pi, &\quad -\pi < x < 0 \\
x, &\quad 0 < x < \pi \\
-\dfrac{\pi}{2}, &\quad x = 0 \\
0, &\quad x = \pm \pi
\end{cases}
$$

代入 $x = 0$，注意此时正弦项全为 $0$、余弦项中只有 $n$ 为奇数的项留了下来，整理可得

$$
\sum_{n = 1}^{+\infty} \frac{1}{(2n - 1)^2} = \frac{\pi^2}{8}
$$

------

至于一般 $2l$ 周期的情形，只需作伸缩 $y = \dfrac{\pi x}{l}$ 化为 $2 \pi$ 周期，前面的系数公式与收敛条件都随之作相应的伸缩变换，不再重复。下面看几个与周期、延拓方式的选择有关的例子。

[例 6] 的 $f(x) = x \cos x \ \left( -\dfrac{\pi}{2} \leq x < \dfrac{\pi}{2} \right)$。把已算得的系数整理为

$$
b_n = \frac{2}{\pi} (-1)^n \left( \frac{1}{(2n + 1)^2} - \frac{1}{(2n - 1)^2} \right) = \frac{(-1)^{n+1} 16n}{\pi(4n^2 - 1)^2}
$$

它的 $\pi$ 周期延拓在 $\left( -\dfrac{\pi}{2}, \dfrac{\pi}{2} \right)$ 内可导，在两端点的内侧极限都是 $0$，于是分段可导，进而

$$
x \cos x = \sum_{n = 1}^{+\infty} \frac{(-1)^{n+1} 16n}{\pi(4n^2 - 1)^2} \sin 2nx, \quad -\frac{\pi}{2} \leq x \leq \frac{\pi}{2}
$$

[例 9] 求 $f(x) = \cos \alpha x \ (\alpha \in (0, 1))$ 在 $[-\pi, \pi]$ 上作 $2 \pi$ 周期延拓后的 Fourier 级数与和函数。

$f$ 为偶函数，故 $b_n = 0$，且

$$
\begin{aligned}
a_0 &= \frac{2}{\pi} \int_0^{\pi} \cos \alpha x \text{d} x \\
&= \frac{2 \sin \alpha \pi}{\pi \alpha} \\
a_n &= \frac{2}{\pi} \int_0^{\pi} \cos \alpha x \cos nx \text{d} x \\
&= \frac{1}{\pi} \left. \left( \frac{\sin((\alpha - n)x)}{\alpha - n} + \frac{\sin((\alpha + n)x)}{\alpha + n} \right) \right|_0^{\pi} \\
&= \frac{(-1)^n 2 \alpha \sin \alpha \pi}{\pi(\alpha^2 - n^2)}
\end{aligned}
$$

这里 $\alpha \in (0, 1)$ 保证了 $\alpha^2 - n^2 \neq 0$，且 $\sin((\alpha \pm n)\pi) = (-1)^n \sin \alpha \pi$。周期延拓在 $(-\pi, \pi)$ 内可导，在两端点两侧的极限都是 $\cos \alpha \pi$，于是分段可导，进而

$$
\cos \alpha x = \frac{\sin \alpha \pi}{\pi} \left( \frac{1}{\alpha} + \sum_{n = 1}^{+\infty} \frac{(-1)^n 2 \alpha}{\alpha^2 - n^2} \cos nx \right), \quad -\pi \leq x \leq \pi
$$

令 $x = 0$ 即得

$$
\frac{\pi}{\sin \alpha \pi} = \frac{1}{\alpha} + 2 \alpha \sum_{n = 1}^{+\infty} \frac{(-1)^n}{\alpha^2 - n^2}
$$

该数项级数绝对收敛。这也就补全了上一讲余元公式的证明。

[例 10] 求 $f(x) = x^2 \ (0 \leq x \leq \pi)$ 的正弦级数与余弦级数及其和函数。

先看正弦级数，即奇延拓。此时 $l = \pi$，分部积分两次可得

$$
\begin{aligned}
b_n &= \frac{2}{\pi} \int_0^{\pi} x^2 \sin nx \text{d} x \\
&= \frac{2}{\pi} \left. \left( -\frac{x^2 \cos nx}{n} + \frac{2x \sin nx}{n^2} + \frac{2 \cos nx}{n^3} \right) \right|_0^{\pi} \\
&= \frac{2 \pi (-1)^{n+1}}{n} + \frac{4((-1)^n - 1)}{\pi n^3}
\end{aligned}
$$

奇延拓在 $x = 0$ 处连续，在 $x = \pi$ 处跳跃、其两侧极限为 $\pi^2$ 与 $-\pi^2$，故由分段可导条件可知

$$
2 \pi \sum_{n = 1}^{+\infty} \frac{(-1)^{n+1}}{n} \sin nx - \frac{8}{\pi} \sum_{n = 1}^{+\infty} \frac{\sin((2n - 1)x)}{(2n - 1)^3} = \begin{cases}
x^2, &\quad 0 \leq x < \pi \\
0, &\quad x = \pi
\end{cases}
$$

再看余弦级数，即偶延拓。偶延拓正是 [例 5] 中的 $x^2$，故

$$
x^2 = \frac{\pi^2}{3} + \sum_{n = 1}^{+\infty} \frac{4(-1)^n}{n^2} \cos nx, \quad 0 \leq x \leq \pi
$$

两式在 $(0, \pi)$ 内给出同一个函数，在 $x = 0$ 处也都为 $0$，但在 $x = \pi$ 处正弦级数为 $0$、余弦级数为 $\pi^2$。
