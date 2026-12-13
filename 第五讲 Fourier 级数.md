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
\lim_{n \to +\infty} \int_{\delta}^{\pi} G_{\eta}(t) D_n(t) \text{d} t = 0
$$

- 于是 $\displaystyle\lim_{n \to +\infty} S_n(x_0) = \eta$ 当且仅当 $\displaystyle\lim_{n \to +\infty} \int_0^{\delta} G_{\eta}(t) D_n(t) \text{d} t = 0$，这只涉及 $f$ 在 $U(x_0, \delta)$ 上的取值。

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
= \ & |g(\rho)| \cdot \left| \int_{\lambda \xi}^{\lambda \rho} \frac{\sin u}{u} \text{d} u \right| &\quad (\text{换元 } u = \lambda t) \\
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

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上分段可导，则 $S_n(x) \to \dfrac{1}{2} (f(x^+) + f(x^-)), x \in \mathbb{R}$。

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

------

学习数列极限时，我们曾考虑过 **累计平均值**，Cauchy 命题指出原数列收敛时其累计平均数列收敛到同一值、反之则不然。那么对 Fourier 级数而言，若直接取 Dirichlet 核对应的 $S_n$ 不能保证收敛，那我们能考虑取其积累平均值吗？

#### 定义：Fejér 和

定义

$$
\tilde{S}_n(x) \triangleq \frac{1}{n + 1} \sum_{k = 0}^n S_k(x), \quad n \in \mathbb{N}
$$

其仍为次数不超过 $n$ 的三角多项式，称为 Fejér 和。

#### 定义：Fejér 核

下面像前面得到 Dirichlet 核一样，从部分和的平均值导出新的积分核。考虑交换有限求和与积分：

$$
\begin{aligned}
\tilde{S}_n(x) &= \frac{1}{n + 1} \sum_{k = 0}^n \int_{-\pi}^{\pi} f(x + t) D_k(t) \text{d} t \\
&= \frac{1}{\pi} \int_{-\pi}^{\pi} f(x + t) \left( \frac{\pi}{n + 1} \sum_{k = 0}^n D_k(t) \right) \text{d} t \\
&= \frac{1}{\pi} \int_{-\pi}^{\pi} f(x + t) \Phi_n(t) \text{d} t
\end{aligned}
$$

其中

$$
\Phi_n(t) = \frac{\pi}{n + 1} \sum_{k = 0}^n D_k(t)
$$

当 $t \in 2 \pi \mathbb{Z}$，$\Phi_n(t) = \dfrac{n + 1}{2}$；否则

$$
\begin{aligned}
\Phi_n(t) &= \frac{\pi}{n + 1} \sum_{k = 0}^n \frac{\sin((k + \frac{1}{2}) t)}{2 \pi \sin \frac{t}{2}} \\
&= \frac{1}{4(n + 1) \sin^2 \frac{t}{2}} \sum_{k = 0}^n \left( \cos kt - \cos((k + 1) t) \right) \\
&= \frac{1}{4(n + 1) \sin^2 \frac{t}{2}} (1 - \cos((n + 1) t)) \\
&= \frac{\sin^2 \frac{(n + 1) t}{2}}{2(n + 1) \sin^2 \frac{t}{2}}
\end{aligned}
$$

这一族函数称为 Fejér 核。容易发现 $\Phi_n(t)$ **非负**；并为偶函数，于是有积分表示

$$
\tilde{S}_n(x) = \frac{1}{\pi} \int_0^{\pi} (f(x + t) + f(x - t)) \Phi_n(t) \text{d} t
$$

有关 Fejér 核的实际效果，我们也可以换一个视角：

$$
\tilde{S}_n(x) = \frac{a_0}{2} + \sum_{k = 1}^n \left( 1 - \frac{k}{n + 1} \right) (a_k \cos kx + b_k \sin kx)
$$

可见取平均值对尾部高频部分施加了逐渐减少的权重。

#### 命题：Fejér 核的基本性质

内容：

- (1) $\displaystyle\int_{-\pi}^{\pi} \Phi_n(t) \text{d} t = \pi, \int_0^{\pi} \Phi_n(t) \text{d} t = \frac{\pi}{2}$。
- (2) $\forall \delta \in (0, \pi), \displaystyle\sup_{\delta \leq |t| \leq \pi} \Phi_n(t) \leq \frac{1}{2(n + 1) \sin^2 \frac{\delta}{2}}$。
- (3) $\forall \delta \in (0, \pi), \displaystyle\lim_{n \to +\infty} \int_{\delta}^{\pi} \Phi_n(t) \text{d} t = 0, \lim_{n \to +\infty} \int_0^{\delta} \Phi_n(t) \text{d} t = \frac{\pi}{2}$。

证明：

- (1) 取 $f \equiv 1$，得到 $S_n \equiv 1$，于是 $\tilde{S}_n \equiv 1$，也即 $\displaystyle\int_{-\pi}^{\pi} \Phi_n(t) \text{d} t = \pi$。再由偶性即得半周期上的结果。
- (2) $\delta \leq |t| \leq \pi$ 时分子在 $[0, 1]$ 中、分母在 $\left[ \sin^2 \dfrac{\delta}{2}, 1 \right]$ 中，故有结论。
- (3) 可以利用 (2) 的估计，也可以直接由 Dirichlet 核的集中性和 Cauchy 命题推出。

#### Weierstrass 第二逼近定理

内容：

- 设 $f \in C(\mathbb{R})$ 为 $2 \pi$ 周期函数，则 $\tilde{S}_n(x) \rightrightarrows f(x), x \in \mathbb{R}$。
- 特别地，任给 $\epsilon > 0$，存在形如 $\dfrac{\alpha_0}{2} + \displaystyle\sum_{k = 1}^n (\alpha_k \cos kx + \beta_k \sin kx)$ 的三角多项式 $T(x)$，使得 $\displaystyle\sup_{x \in \mathbb{R}} |T(x) - f(x)| < \epsilon$。

证明：

- 首先由 Fejér 核在一个周期上的积分可知

$$
\tilde{S}_n(x) - f(x) = \frac{1}{\pi} \int_{-\pi}^{\pi} (f(x + t) - f(x)) \Phi_n(t) \text{d} t
$$

- 由 $f$ 的连续性和周期性可知 $f$ 在 $\mathbb{R}$ 上一致连续且有界为 $M > 0$。
- 任给 $\epsilon > 0$，由一致连续性取 $\delta \in (0, \pi)$，使得

$$
\forall |t| < \delta, \forall x \in \mathbb{R}, |f(x + t) - f(x)| < \frac{\epsilon}{3}
$$

- 将积分分为三段：
- - (1) 对右边的一段 $I_{n, 1}(x) = \dfrac{1}{\pi} \displaystyle\int_{\delta}^{\pi} (f(x + t) - f(x)) \Phi_n(t) \text{d} t$ 有

$$
|I_{n, 1}(x)| \leq \frac{1}{\pi} \int_{\delta}^{\pi} |f(x + t) - f(x)| \Phi_n(t) \text{d} t \leq \frac{M}{(n + 1) \sin^2 \frac{\delta}{2}}
$$

- - (2) 对中间的一段 $I_{n, 2}(x) = \dfrac{1}{\pi} \displaystyle\int_{-\delta}^{\delta} (f(x + t) - f(x)) \Phi_n(t) \text{d} t$ 有

$$
|I_{n, 2}(x)| \leq \frac{1}{\pi} \int_{-\delta}^{\delta} |f(x + t) - f(x)| \Phi_n(t) \text{d} t < \frac{\epsilon}{3}
$$

- - (3) 对左边的一段 $I_{n, 3}(x) = \dfrac{1}{\pi} \displaystyle\int_{-\pi}^{-\delta} (f(x + t) - f(x)) \Phi_n(t) \text{d} t$，同 (1) 有

$$
|I_{n, 3}(x)| \leq \frac{M}{(n + 1) \sin^2 \frac{\delta}{2}}
$$

- 综上，令 $N = \left\lfloor \dfrac{3M}{\epsilon \sin^2 \frac{\delta}{2}} \right\rfloor$，则

$$
\forall n > N, \forall x \in \mathbb{R}, |\tilde{S}_n(x) - f(x)| \leq |I_{n, 1}(x) + I_{n, 2}(x) + I_{n, 3}(x)| < \frac{2M}{(n + 1) \sin^2 \frac{\delta}{2}} + \frac{\epsilon}{3} \leq \epsilon
$$

- 故 $\tilde{S}_n(x) \rightrightarrows f(x), x \in \mathbb{R}$；同时任取 $T = \tilde{S}_n \ (n > N)$ 即可。

> _Rmk._ 相比 Dirichlet 核，Fejér 核的优势在于：由其非负性与归一性可统一控制靠近 $0$ 的部分的积分，而远离 $0$ 的部分则由核的一致衰减性控制。结合 $f$ 的一致连续性，即可得到 Fejér 和的一致收敛性。

#### 推论：$2 \pi$ 周期上的三角多项式逼近

内容：设 $f \in C[-\pi, \pi]$，则 $f$ 可被上述三角多项式在 $[-\pi, \pi]$ 上一致逼近，当且仅当 $f(\pi) = f(-\pi)$。

证明：

- 先证充分性。由于端点值相等，可作 $2 \pi$ 周期的连续延拓，对延拓后的函数应用第二逼近定理即可。
- 再证必要性。任意这样的三角多项式 $T$ 都满足 $T(\pi) = T(-\pi)$，故对 $\epsilon > 0$ 对应的 $T$ 有

$$
|f(\pi) - f(-\pi)| \leq |T(\pi) - f(\pi)| + |T(-\pi) - f(-\pi)| < 2 \epsilon
$$

- 由 $\epsilon$ 的任意性即有 $f(\pi) = f(-\pi)$。

> _Rmk._ 对于任意的 $f \in C[a, b]$，可取 $L > b - a$，将 $f$ 从 $[a, b]$ 连续延拓到 $[a, a + L]$ 上（如接上一段线性函数），再做 $L$-周期延拓，最后伸缩到 $2 \pi$ 周期后即可应用第二逼近定理。\
> 对于周期延拓在端点处跳跃的 $f \in C[-\pi, \pi]$，取任意闭子区间 $I \subset (-\pi, \pi)$，类似地总能保证 $\tilde{S}_n(x) \rightrightarrows f(x), x \in I$。

#### 命题：Fejér 和的点收敛性

内容：设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。若 $f$ 在 $x_0$ 处的左右极限均存在且有限，则

$$
\lim_{n \to +\infty} \tilde{S}_n(x_0) = \frac{f(x_0^+) + f(x_0^-)}{2}
$$

证明：

- 任给 $\eta \in \mathbb{R}$，有

$$
\tilde{S}_n(x_0) - \eta = \frac{1}{\pi} \int_0^{\pi} G_{\eta}(t) \Phi_n(t) \text{d} t
$$

- 取 $\eta = \dfrac{f(x_0^+) + f(x_0^-)}{2}$，则 $\displaystyle\lim_{t \to 0^+} G_{\eta}(t) = 0$。
- 给定 $\epsilon > 0$，取 $\delta \in (0, \pi)$ 使得

$$
\forall t \in (0, \delta), |G_{\eta}(t)| < \epsilon
$$

- 于是

$$
\begin{aligned}
|\tilde{S}_n(x_0) - \eta| &\leq \frac{\epsilon}{\pi} \int_0^{\delta} \Phi_n(t) \text{d} t + \frac{1}{\pi} \int_{\delta}^{\pi} |G_{\eta}(t)| \Phi_n(t) \text{d} t \\
&< \frac{\epsilon}{2} + \frac{1}{2(n + 1) \pi \sin^2 \frac{\delta}{2}} \int_{\delta}^{\pi} |G_{\eta}(t)| \text{d} t
\end{aligned}
$$

- 注意 $f$ 在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积意味着 $\displaystyle\int_{\delta}^{\pi} |G_{\eta}(t)| \text{d} t$ 存在且有限，故当 $n$ 充分大时右边一项 $\leq \dfrac{\epsilon}{2}$，此时即有 $|\tilde{S}_n(x_0) - \eta| < \epsilon$。总之

$$
\lim_{n \to +\infty} \tilde{S}_n(x_0) = \eta = \frac{f(x_0^+) + f(x_0^-)}{2}
$$

#### 推论：普通 Fourier 级数的收敛值唯一性

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。若 $\displaystyle\lim_{n \to +\infty} S_n(x_0)$ 收敛，$f$ 在 $x_0$ 处的左右极限均存在且有限，则

$$
\lim_{n \to +\infty} S_n(x_0) = \frac{f(x_0^+) + f(x_0^-)}{2}
$$

- 特别地，若 $f$ 在 $x_0$ 处连续且 $\displaystyle\lim_{n \to +\infty} S_n(x_0)$ 收敛，则

$$
\lim_{n \to +\infty} S_n(x_0) = f(x_0)
$$

证明：由上一命题及 Cauchy 命题即得。

### Fourier 级数的一致收敛性

#### 一致 Riemann-Lebesgue 引理

内容：设 $f$ 在 $[A, B]$ 上 Riemann 可积或广义绝对可积，则

$$
\lim_{p \to +\infty} \sup_{A \leq a \leq b \leq B} \left| \int_a^b f(t) \sin pt \text{d} t \right| = \lim_{p \to +\infty} \sup_{A \leq a \leq b \leq B} \left| \int_a^b f(t) \cos pt \text{d} t \right| = 0
$$

证明：

- 下面只证 $\sin$ 的情形，$\cos$ 的情形是同理的。
- 令 $F(x) = \displaystyle\int_A^x |f(t)| \text{d} t$，由（广义）绝对可积性可知 $F \in C[A, B]$，从而 $F$ 在 $[A, B]$ 上一致连续，同时 $F$ 在 $[A, B]$ 上单调递增。
- 任给 $\epsilon > 0$，由 $F$ 的一致连续性可取 $\delta > 0$，使得只要 $A \leq a \leq b \leq B$ 满足 $b - a < \delta$，就有 $F(b) - F(a) < \dfrac{\epsilon}{3}$，于是对任意 $p \in \mathbb{R}$ 皆有

$$
\left| \int_a^b f(t) \sin pt \text{d} t \right| \leq \int_a^b |f(t)| \text{d} t = F(b) - F(a) < \frac{\epsilon}{3}
$$

- 任取分割 $A = t_0 < \cdots < t_n = B$，使得每一段长度均 $< \delta$。对于所有以分割点为端点的区间 $[t_i, t_j]$，分别使用通常的 Riemann-Lebesgue 引理，由于这样的区间只有有限个，取所有阈值中的最大者 $P \in \mathbb{R}$，使得

$$
\forall p > P, \forall 0 \leq i \leq j \leq n, \left| \int_{t_i}^{t_j} f(t) \sin pt \text{d} t \right| < \frac{\epsilon}{3}
$$

- 任给 $[a, b] \subset [A, B]$：
- - (1) 若 $a, b$ 落在同一段 $[t_{i - 1}, t_i]$ 中，有 $\displaystyle\left| \int_a^b f(t) \sin pt \text{d} t \right| < \frac{\epsilon}{3} < \epsilon$。
- - (2) 若 $a, b$ 落在不同段 $[t_{i - 1}, t_i], [t_{j - 1}, t_j]$ 中，有

$$
\left| \int_a^b f(t) \sin pt \text{d} t \right| \leq \left| \int_a^{t_i} f(t) \sin pt \text{d} t \right| + \left| \int_{t_i}^{t_{j - 1}} f(t) \sin pt \text{d} t \right| + \left| \int_{t_{j - 1}}^b f(t) \sin pt \text{d} t \right| < \epsilon
$$

- 综上，由 $\epsilon$ 的任意性即明所欲证。

#### 推论：含平移参数的一致 Riemann-Lebesgue 引理

内容：

- 设 $f$ 在 $[A, B]$ 上 Riemann 可积或广义绝对可积，则

$$
\int_a^b f(x \pm t) \sin pt \text{d} t \rightrightarrows 0, \quad \int_a^b f(x \pm t) \cos pt \text{d} t \rightrightarrows 0
$$

- 正号情形要求 $[x + a, x + b] \subset [A, B]$，负号情形要求 $[x - b, x - a] \subset [A, B]$；这里的收敛分别对所有满足相应条件的 $(a, b, x)$ 一致。

证明：

- 下面只证正号的情形，负号的情形是同理的。
- 考虑使用和差化积公式：

$$
\begin{aligned}
& \left| \int_a^b f(x + t) \sin pt \text{d} t \right| \\
= \ & \left| \int_{x + a}^{x + b} f(u) \sin(pu - px) \text{d} u \right| &\quad (\text{换元 } u = x + t) \\
= \ & \left| \cos px \int_{x + a}^{x + b} f(u) \sin pu \text{d} u - \sin px \int_{x + a}^{x + b} f(u) \cos pu \text{d} u \right| \\
\leq \ & \left| \int_{x + a}^{x + b} f(u) \sin pu \text{d} u \right| + \left| \int_{x + a}^{x + b} f(u) \cos pu \text{d} u \right|
\end{aligned}
$$

- 由一致 Riemann-Lebesgue 引理可知二者皆关于 $[x + a, x + b] \subset [A, B]$ 一致趋于 $0$，进而易证。

#### 引理：有界变差乘子

内容：

- 设 $f$ 在 $[A, B]$ 上 Riemann 可积或广义绝对可积，$g \in BV[A, B]$，则

$$
\int_a^b f(x \pm t) g(t) \sin pt \text{d} t, \quad \int_a^b f(x \pm t) g(t) \cos pt \text{d} t \rightrightarrows 0
$$

- 这里的收敛对所有满足 $[a, b] \subset [A, B]$，且正号时 $[x + a, x + b] \subset [A, B]$、负号时 $[x - b, x - a] \subset [A, B]$ 的 $(a, b, x)$ 一致。

证明：

- 由有界变差函数的单调函数分解及积分的线性性，不妨设 $g$ 单调递增。下面只证 $\sin$ 与正号的情形，令

$$
E(p) = \sup_{(a, b, x) : [a, b], [x + a, x + b] \subset [A, B]} \left| \int_a^b f(x + t) \sin pt \text{d} t \right|
$$

- 由上一推论可知 $\displaystyle\lim_{p \to +\infty} E(p) = 0$。
- 对于 $f \in R[A, B]$ 的情形，由积分第二中值定理可知

$$
\begin{aligned}
& \left| \int_a^b f(x + t) g(t) \sin pt \text{d} t \right| \\
= \ & \left| g(a) \int_a^{\xi} f(x + t) \sin pt \text{d} t + g(b) \int_{\xi}^b f(x + t) \sin pt \text{d} t \right| &\quad (\xi \in [a, b]) \\
\leq \ & (|g(a)| + |g(b)|) E(p) \\
\leq \ & 2 \|g\|_{\infty} E(p) \to 0 &\quad (p \to +\infty)
\end{aligned}
$$

- 至于 $f$ 在 $[A, B]$ 上广义绝对可积的情形，不妨设 $A$ 为唯一的瑕点，利用 $g(t) \sin pt$ 的有界性，同 Riemann-Lebesgue 引理中对瑕点的处理即证。

这里取有界变差版本的条件实际上是便于利用 **第二中值定理** 进行放缩；但事实上更一般的结论也是成立的。

#### 引理：Riemann 可积乘子

内容：

- 设 $f$ 在 $[A, B]$ 上 Riemann 可积或广义绝对可积，$g \in R[A, B]$，则

$$
\int_a^b f(x \pm t) g(t) \sin pt \text{d} t, \quad \int_a^b f(x \pm t) g(t) \cos pt \text{d} t \rightrightarrows 0
$$

- 这里的收敛对所有满足 $[a, b] \subset [A, B]$，且正号时 $[x + a, x + b] \subset [A, B]$、负号时 $[x - b, x - a] \subset [A, B]$ 的 $(a, b, x)$ 一致。

证明：

- 下面只证 $\sin$ 与正号的情形，其余情形是同理的。对于 $f \in R[A, B]$ 的情形，任给 $[A, B]$ 上的阶梯函数 $s$，估计误差

$$
\left| \int_a^b f(x + t) g(t) \sin pt \text{d} t - \int_a^b s(x + t) g(t) \sin pt \text{d} t \right| \leq \|f - s\|_1 \|g\|_{\infty}
$$

- 由 $g \in R[A, B]$ 可知 $g$ 有界，而阶梯逼近指出 $\|f - s\|_1$ 可以任意小。
- 记 $I_i = [t_{i - 1}, t_i]$。对于分割 $A = t_0 < \cdots < t_n = B$ 和 $c_1, \cdots, c_n \in \mathbb{R}$ 所确定的阶梯函数 $s = \displaystyle\sum_{i = 1}^n c_i \mathbf{1}_{I_i}$，有

$$
\int_a^b s(x + t) g(t) \sin pt \text{d} t = \sum_{i = 1}^n c_i \int_{[a, b] \cap (I_i - x)} g(t) \sin pt \text{d} t
$$

- 一致 Riemann-Lebesgue 引理指出，所有非空交集区间 $[a, b] \cap (I_i - x)$ 对应的积分一致趋于 $0$，故

$$
\int_a^b s(x + t) g(t) \sin pt \text{d} t \rightrightarrows 0
$$

- 进而明所欲证。
- 对于 $f$ 在 $[A, B]$ 上广义绝对可积的情形，可先挖去瑕点附近的充分小邻域，并将函数在挖去的部分置零，再对所得 Riemann 可积函数作阶梯逼近。由广义绝对可积性可知，仍可使逼近误差的 $L^1$ 范数任意小，故同理可证。

#### 引理：带权 Dirichlet 的一致版本

内容：设 $f \in C[A, B] \cap BV[A, B]$，$A < a < b < B$，令 $h_0 = \min(a - A, B - b)$，则对任意固定的 $h^* \in (0, h_0]$，当 $p \to +\infty$ 有

$$
\int_0^h f(x \pm t) \frac{\sin pt}{t} \text{d} t \rightrightarrows \frac{\pi}{2} f(x), x \in [a, b], h \in [h^*, h_0]
$$

证明：

- 首先考虑 $f$ 单调递增的情形。令 $g_x(t) = f(x \pm t) - f(x)$，则

$$
\begin{aligned}
& \left| \int_0^h f(x \pm t) \frac{\sin pt}{t} \text{d} t - \frac{\pi}{2} f(x) \right| \\
= \ & \left| \int_0^h g_x(t) \frac{\sin pt}{t} \text{d} t + f(x) \left( \int_0^h \frac{\sin pt}{t} \text{d} t - \frac{\pi}{2} \right) \right| \\
\leq \ & \left| \int_0^h g_x(t) \frac{\sin pt}{t} \text{d} t \right| + \|f\|_{\infty} \left| \int_0^{ph} \frac{\sin u}{u} \text{d} u - \frac{\pi}{2} \right| &\quad (\text{换元 } u = pt)
\end{aligned}
$$

- 注意 $ph \geq ph^* \to +\infty \ (p \to +\infty)$ 关于 $x, h$ 一致，而由 $f \in C[A, B]$ 可知 $\|f\|_{\infty}$ 有限，故后者一致趋于零。
- 至于前者，首先由 Dirichlet 积分收敛可知

$$
\exists M > 0, \text{s.t. } \forall 0 \leq p \leq q, \left| \int_p^q \frac{\sin u}{u} \text{d} u \right| \leq M
$$

- 任给 $\epsilon > 0$，由 $f$ 的一致连续性可取 $\delta \in (0, h^*)$，使得

$$
\forall x \in [a, b], |g_x(\delta)| < \frac{\epsilon}{2M}
$$

- 于是有

$$
\begin{aligned}
& \left| \int_0^h g_x(t) \frac{\sin pt}{t} \text{d} t \right| \\
\leq \ & \left| \int_0^{\delta} g_x(t) \frac{\sin pt}{t} \text{d} t \right| + \left| \int_{\delta}^h g_x(t) \frac{\sin pt}{t} \text{d} t \right| \\
= \ & |g_x(\delta)| \left| \int_{p \xi}^{p \delta} \frac{\sin u}{u} \text{d} u \right| + \left| \int_{\delta}^h g_x(t) \frac{\sin pt}{t} \text{d} t \right| &\quad (\xi \in [0, \delta]; \text{换元 } u = pt) \\
< \ & \frac{\epsilon}{2} + \left| \int_{\delta}^h g_x(t) \frac{\sin pt}{t} \text{d} t \right|
\end{aligned}
$$

- 最后将后者分成两部分：

$$
\int_{\delta}^h g_x(t) \frac{\sin pt}{t} \text{d} t = \int_{\delta}^h f(x \pm t) \frac{\sin pt}{t} \text{d} t - f(x) \int_{\delta}^h \frac{\sin pt}{t} \text{d} t
$$

- - 对第一项，注意 $\dfrac{1}{t} \in BV[\delta, h_0]$。将 $f$ 连续延拓，并将 $\dfrac{1}{t}$ 在 $[\delta, h_0]$ 外作有界变差延拓，使二者定义在同一个包含所需积分区间的公共区间上，即可由有界变差乘子引理得知该项关于 $x, h$ 一致趋于 $0$。
- - 对第二项，由 $f$ 的有界性以及一致 Riemann-Lebesgue 引理对所有子区间 $[\delta, h] \subset [\delta, h_0]$ 的一致性，可知其也关于 $x, h$ 一致趋于 $0$。
- 最后我们只需说明 $f$ 作为连续的有界变差函数可以分解为两个连续的单调递增函数之差。设 $F(x)$ 为 $f$ 在 $[A, x]$ 上的全变差函数，由于 $f \in C[A, B]$ 可知 $F \in C[A, B]$。由 $F$ 和 $g = F - f$ 在 $[A, B]$ 上单调递增，同时连续函数之差 $g \in C[A, B]$，即得 $f = F - g$ 满足条件。

------

接下来正式进入 Fourier 级数一致收敛性的讨论。

设 $\varphi(x, t) = f(x + t) + f(x - t) - 2f(x)$，则一致收敛性有如下刻画

$$
S_n(x) \rightrightarrows f(x), x \in I \Leftrightarrow \lim_{n \to +\infty} \sup_{x \in I} \left| \int_0^{\pi} \varphi(x, t) D_n(t) \text{d} t \right| = 0
$$

同时，由于各 $S_n$ 连续，故上述一致收敛的必要条件为 $f \in C(I)$。

#### 定理：一致 Dini 条件

内容：设 $f$ 为 $2 \pi$ 周期函数，$f$ 在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积，$I$ 为有界闭区间，$f \in C(I)$。若存在 $h \in (0, \pi]$，使得瑕积分 $\displaystyle\int_0^h \frac{|\varphi(x, t)|}{t} \text{d} t$ 关于 $x \in I$ 一致收敛，则 $S_n(x) \rightrightarrows f(x), x \in I$。

证明：

- 任给 $\epsilon > 0$，由瑕积分 $\displaystyle\int_0^h \frac{|\varphi(x, t)|}{t} \text{d} t$ 关于 $x \in I$ 一致收敛可知

$$
\exists \delta \in (0, h), \text{s.t. } \sup_{x \in I} \int_0^{\delta} \frac{|\varphi(x, t)|}{t} \text{d} t < \epsilon
$$

- 对 $0 \leq t \leq \delta < h \leq \pi$，由割线放缩可知 $\sin \dfrac{t}{2} \geq \dfrac{t}{\pi}$，故固定 $n$ 时有

$$
\begin{aligned}
& \sup_{x \in I} \left| \int_0^{\delta} \varphi(x, t) D_n(t) \text{d} t \right| \\
\leq \ & \sup_{x \in I} \int_0^{\delta} |\varphi(x, t)| \frac{|\sin((n + \frac{1}{2}) t)|}{2 \pi \sin \frac{t}{2}} \text{d} t \\
\leq \ & \sup_{x \in I} \int_0^{\delta} \frac{|\varphi(x, t)|}{2t} \text{d} t \\
< \ & \frac{\epsilon}{2}
\end{aligned}
$$

- 注意固定 $\delta$ 时 $w(t) = \dfrac{1}{2 \pi \sin \frac{t}{2}} \in BV[\delta, \pi]$。现展开 $\varphi$，分别对 $f(x + t), f(x - t), 1$ 应用带有界变差乘子 $w$ 的一致 Riemann-Lebesgue 引理。总之并由 $f$ 在 $I$ 上有界可知

$$
\lim_{n \to +\infty} \sup_{x \in I} \left| \int_{\delta}^{\pi} \varphi(x, t) w(t) \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t \right| = 0
$$

- 总之对充分大的 $n$ 有

$$
\sup_{x \in I} \left| \int_{\delta}^{\pi} \varphi(x, t) D_n(t) \text{d} t \right| = \sup_{x \in I} \left| \int_{\delta}^{\pi} \varphi(x, t) w(t) \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t \right| < \frac{\epsilon}{2}
$$

- 于是对这些 $n$ 成立

$$
\sup_{x \in I} \left| \int_0^{\pi} \varphi(x, t) D_n(t) \text{d} t \right| \leq \sup_{x \in I} \left| \int_0^{\delta} \varphi(x, t) D_n(t) \text{d} t \right| + \sup_{x \in I} \left| \int_{\delta}^{\pi} \varphi(x, t) D_n(t) \text{d} t \right| < \epsilon
$$

- 明所欲证。

#### 定理：一致 Lipschitz 条件 / 一致 $\alpha$-Hölder 连续性条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积，$I$ 为有界开区间。若存在 $L > 0, \alpha \in (0, 1]$，使得

$$
\forall x_1, x_2 \in I, |f(x_1) - f(x_2)| \leq L|x_1 - x_2|^{\alpha}
$$

- 则 $S_n(x)$ 在 $I$ 上内闭一致收敛到 $f(x)$。

证明思路：任给 $I$ 的闭子区间 $J$，取足够小的 $\delta \in (0, \pi]$ 使得 $J$ 的边界向左、右各 $\delta$ 不会离开 $I$，随后容易证明 $J$ 满足一致 Dini 条件的使用前提。

#### 定理：连续函数的有界变差条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。若 $f \in C[A, B] \cap BV[A, B]$，则 $S_n(x)$ 在 $(A, B)$ 上内闭一致收敛于 $f$。
- 特别地，若 $f \in C[-\pi, \pi] \cap BV[-\pi, \pi]$，则 $S_n(x) \rightrightarrows f(x), x \in \mathbb{R}$。

证明：

- 任给 $[a, b] \subset (A, B)$，固定 $0 < h < \min(a - A, B - b, \pi)$，令 $H(x, t) = f(x + t) + f(x - t)$，则

$$
S_n(x) = \int_0^h H(x, t) D_n(t) \text{d} t + \int_h^{\pi} H(x, t) D_n(t) \text{d} t
$$

- 照例应用带有界变差乘子的一致 Riemann-Lebesgue 引理说明后者一致趋于 $0$。至于前者，照例通过

$$
r(t) = \frac{1}{2 \sin \frac{t}{2}} - \frac{1}{t} = \frac{t}{24} + O(t^3) \ (t \to 0)
$$

- 更换分母（自然令 $r(0) = 0$），得到

$$
\int_0^h H(x, t) D_n(t) \text{d} t = \frac{1}{\pi} \left( \int_0^h H(x, t) \frac{\sin((n + \frac{1}{2}) t)}{t} \text{d} t + \int_0^h H(x, t) r(t) \sin \left( \left( n + \frac{1}{2} \right) t \right) \text{d} t \right)
$$

- 其中由 $r \in C[0, h] \subset R[0, h]$ 可应用带 Riemann 可积乘子的一致 Riemann-Lebesgue 引理说明后者一致趋于 $0$，前者则只需应用带权 Dirichlet 的一致版本说明

$$
\int_0^h f(x \pm t) \frac{\sin((n + \frac{1}{2}) t)}{t} \text{d} t \rightrightarrows \frac{\pi}{2} f(x), x \in I
$$

- 特别地，若 $f \in C[-\pi, \pi] \cap BV[-\pi, \pi]$，由周期性可知 $f$ 在任意有限闭区间上连续且有界变差。任取 $A < -\pi, B > \pi$，则 $[-\pi, \pi] \subset (A, B)$，故由内闭一致收敛可知 $S_n(x) \rightrightarrows f(x), x \in [-\pi, \pi]$。再由 $S_n$ 与 $f$ 均以 $2 \pi$ 为周期，上述一致收敛性在 $\mathbb{R}$ 上成立，明所欲证。

[例 11] 在 $[-\pi, \pi)$ 上令

$$
f(x) = \begin{cases}
0, &\quad x = 0 \\
\dfrac{1}{\log \frac{e}{|x|}}, &\quad |x| \in (0, 1] \\
1, &\quad \text{otherwise}
\end{cases}
$$

并 $2 \pi$ 周期延拓到 $\mathbb{R}$ 上。

容易验证 $f \in C[-\pi, \pi]$，且在 $[-\pi, \pi]$ 上分段单调，总之 $f \in C[-\pi, \pi] \cap BV[-\pi, \pi]$，故 $S_n(x) \rightrightarrows f(x), x \in \mathbb{R}$，但任给 $h \in (0, 1]$，瑕积分

$$
\begin{aligned}
& \int_0^h \frac{|\varphi(0, t)|}{t} \text{d} t \\
= \ & \int_0^h \frac{2}{t \log \frac{e}{|t|}} \text{d} t \\
= \ & 2\int_{\log \frac{e}{h}}^{+\infty} \frac{1}{u} \text{d} u &\quad \left( \text{换元 } u = \log \frac{e}{t} \right) \\
= \ & +\infty
\end{aligned}
$$

发散，故 $f$ 不适用一致 Dini 条件。这意味着一致 Dini 条件不必要。

### Fourier 级数的积分与微分

#### 定理：逐项积分公式

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，$f$ 在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积，若 $f(x) \sim \dfrac{a_0}{2} + \displaystyle\sum_{k = 1}^{+\infty} (a_k \cos kx + b_k \sin kx)$，则对 $x \in [-\pi, \pi]$ 有

$$
\int_0^x f(t) \text{d} t = \frac{a_0}{2} x + \sum_{k = 1}^{+\infty} \left( \frac{a_k}{k} \sin kx + \frac{b_k}{k} (1 - \cos kx) \right)
$$

- 特别地，数项级数 $\displaystyle\sum_{k = 1}^{+\infty} \frac{b_k}{k}$ 总是收敛。

> _Rmk._ 注意这里对 Fourier 级数本身的敛散性没有限制！

证明：

- 令 $q(x) = f(x) - \dfrac{a_0}{2}$（_即减去函数在一个周期上的平均值_），则 $q$ 为 $2 \pi$ 周期函数，且在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。令

$$
U(x) = \int_0^x f(t) \text{d} t, \quad F(x) = \int_0^x q(t) \text{d} t = U(x) - \frac{a_0}{2} x
$$

- 则：
- - (1) $F$ 为 $2 \pi$ 周期函数：

$$
F(x + 2 \pi) - F(x) = \int_x^{x + 2 \pi} f(t) \text{d} t - a_0 \pi = 0
$$

- - (2) $F \in C[-\pi, \pi]$：由 $q$ 的（广义绝对）可积性可知

$$
\varlimsup_{h \to 0} |F(x + h) - F(x)| = \varlimsup_{h \to 0} \left| \int_x^{x + h} q(t) \text{d} t \right| \leq \varlimsup_{h \to 0} \int_{\min(x, x + h)}^{\max(x, x + h)} |q(t)| \text{d} t = 0
$$

- - (3) $F \in BV[-\pi, \pi]$：任给 $[-\pi, \pi]$ 的分割 $-\pi = x_0 < \cdots < x_n = \pi$，有

$$
\sum_{i = 1}^n |F(x_i) - F(x_{i - 1})| \leq \sum_{i = 1}^n \int_{x_{i - 1}}^{x_i} |q(t)| \text{d} t = \int_{-\pi}^{\pi} |q(t)| \text{d} t
$$

- - 由 $q$ 的（广义绝对）可积性可见变差有公共有限上界 $\displaystyle\int_{-\pi}^{\pi} |q(t)| \text{d} t < +\infty$，故 $F \in BV[-\pi, \pi]$。
- 综上，设 $F$ 的 Fourier 系数为 $A_0, (A_k)_{k \in \mathbb{N}_+}, (B_k)_{k \in \mathbb{N}_+}$，由连续函数的有界变差条件可知

$$
\frac{A_0}{2} + \sum_{k = 1}^{+\infty} (A_k \cos kx + B_k \sin kx) \rightrightarrows F(x), x \in \mathbb{R}
$$

- 接下来只需确定这些系数的值。若 $q \in R[-\pi, \pi]$，任给 $\varphi \in C^1[-\pi, \pi]$，注意 $F, \varphi$ 分别为 $q, \varphi'$ 的变上限积分（至多相差常数），故由广义分部积分公式可知

$$
\int_{-\pi}^{\pi} F(t) \varphi'(t) \text{d} t = \left. F(t) \varphi(t) \right|_{-\pi}^{\pi} - \int_{-\pi}^{\pi} q(t) \varphi(t) \text{d} t
$$

- 若 $q$ 广义绝对可积，则以其各瑕点为分点，在每个小区间内部的闭子区间上应用上述公式。再令积分端点趋于各分点，由 $F, \varphi$ 的连续性及 $q \varphi$ 的绝对可积性，逐段相加即得上式。
- 对 $k \in \mathbb{N}_+$，由此可知

$$
\begin{aligned}
A_k &= \frac{1}{\pi} \int_{-\pi}^{\pi} F(t) \cos kt \text{d} t = \frac{1}{\pi} \left( \left| F(t) \frac{\sin kt}{k} \right|_{-\pi}^{\pi} - \int_{-\pi}^{\pi} q(t) \frac{\sin kt}{k} \text{d} t \right) = -\frac{b_k}{k} \\
B_k &= \frac{1}{\pi} \int_{-\pi}^{\pi} F(t) \sin kt \text{d} t = \frac{1}{\pi} \left( \left| F(t) \frac{-\cos kt}{k} \right|_{-\pi}^{\pi} - \int_{-\pi}^{\pi} q(t) \frac{-\cos kt}{k} \text{d} t \right) = \frac{a_k}{k} \\
\end{aligned}
$$

- 同时令 $x = 0$ 可知 $0 = F(0) = \dfrac{A_0}{2} + \displaystyle\sum_{k = 1}^{+\infty} A_k$，代入即得

$$
A_0 = 2 \sum_{k = 1}^{+\infty} \frac{b_k}{k}
$$

- 其中等号右侧的数项级数收敛。总之有

$$
\int_0^x f(t) \text{d} t = F(x) + \frac{a_0}{2} x = \frac{a_0}{2} x + \sum_{k = 1}^{+\infty} \left( \frac{a_k}{k} \sin kx + \frac{b_k}{k} (1 - \cos kx) \right)
$$

#### 定理：逐项微分的系数公式

内容：设 $f$ 为 $2 \pi$ 周期函数，$f \in C[-\pi, \pi]$，且 $f$ 在 $[-\pi, \pi]$ 上至多有有限个点不可导。将导函数 $f'$ 在这些点任意取值后，设其在 $[-\pi, \pi]$ 上 Riemann 可积或广义绝对可积。若 $f(x) \sim \dfrac{a_0}{2} + \displaystyle\sum_{k = 1}^{+\infty} (a_k \cos kx + b_k \sin kx)$，则

$$
f'(x) \sim \sum_{k = 1}^{+\infty} (kb_k \cos kx - ka_k \sin kx)
$$

> _Rmk._ 注意这里没有断言右侧级数逐点收敛到 $f'$！

证明：

- 记补充定义后的 $f'$ 为 $g$。首先以 $f$ 的不可导点和 $g$ 的瑕点分界，在每个小区间内部的紧子区间上应用 Newton-Leibniz 公式，再命端点趋向分点，由 $g$ 的（广义绝对）可积性，逐段相加即得

$$
\forall [u, v] \subset [-\pi, \pi], f(v) - f(u) = \int_u^v g(t) \text{d} t
$$

- 设 $g$ 的 Fourier 系数为 $A_0, (A_k)_{k \in \mathbb{N}_+}, (B_k)_{k \in \mathbb{N}_+}$，则

$$
A_0 = \frac{1}{\pi} \int_{-\pi}^{\pi} g(t) \text{d} t = \frac{f(\pi) - f(-\pi)}{\pi} = 0
$$

- 同时由广义分部积分公式可知

$$
\begin{aligned}
A_k &= \frac{1}{\pi} \int_{-\pi}^{\pi} g(t) \cos kt \text{d} t = \frac{1}{\pi} \left( \left. f(t) \cos kt \right|_{-\pi}^{\pi} - \int_{-\pi}^{\pi} f(t) \cdot (-k \sin kt) \text{d} t \right) = kb_k \\
B_k &= \frac{1}{\pi} \int_{-\pi}^{\pi} g(t) \sin kt \text{d} t = \frac{1}{\pi} \left( \left. f(t) \sin kt \right|_{-\pi}^{\pi} - \int_{-\pi}^{\pi} f(t) \cdot (k \cos kt) \text{d} t \right) = -ka_k \\
\end{aligned}
$$

- 总之有

$$
g(x) \sim \sum_{k = 1}^{+\infty} (kb_k \cos kx - ka_k \sin kx)
$$

#### 定理：逐项微分收敛的条件

内容：

- 设 $f$ 为 $2 \pi$ 周期函数，$f \in C[-\pi, \pi] \cap D[-\pi, \pi]$，若下列条件之一成立：
- - (1) $f' \in C[-\pi, \pi] \cap BV[-\pi, \pi]$；
- - (2) $f' \in D[-\pi, \pi]$ 且 $f'' \in R[-\pi, \pi]$。
- 则

$$
\sum_{k = 1}^{+\infty} (kb_k \cos kx - ka_k \sin kx) \rightrightarrows f'(x), x \in \mathbb{R}
$$

> _Rmk._ 此处 $D[-\pi, \pi]$ 在周期接缝处指**双侧**可导。

证明：

- (1) 由 $f$ 为 $2 \pi$ 周期函数可知 $f'$ 也为 $2 \pi$ 周期函数，故对 $f'$ 应用连续函数的有界变差条件即可说明一致收敛性，再由逐项微分的系数公式即得 $f'$ 的 Fourier 级数的各项系数。
- (2) 由 $f'' \in R[-\pi, \pi]$ 可知 $f''$ 有界，于是 $f'$ 在 $[-\pi, \pi]$ 上 Lipschitz 连续、进而有界变差，后同 (1)。

### Fourier 级数的均方收敛

#### 定义：平方可积

设 $f$ 在有限区间 $[a, b]$ 上去掉至多有限个瑕点后 Riemann 可积。称 $f$ 平方可积，若 $\displaystyle\int_a^b f^2(x) \text{d} x$ 为 Riemann 积分或存在且有限的瑕积分，此时令

$$
\|f\|_2 \triangleq \sqrt{\int_a^b f^2(x) \text{d} x}
$$

并记作 $f \in L^2[a, b]$。不难发现：

- (1) 由于 $f \in R[a, b]$ 蕴涵 $f^2 \in R[a, b]$，可见 Riemann 可积函数也平方可积。
- (2) 由于 $|f(x)| \leq \dfrac{f^2(x) + 1}{2}$，可见平方可积函数也绝对可积。

#### 定义：均方收敛

设 $\{f_n\} \subset L^2[a, b]$，$f \in L^2[a, b]$，称 $f_n$ 均方收敛于 $f$，若

$$
\lim_{n \to +\infty} \|f_n - f\|_2^2 = \lim_{n \to +\infty} \int_a^b (f_n(x) - f(x))^2 \text{d} x = 0
$$

记作 $f_n(x) \to f(x) \text{ in } L^2[a, b]$。

#### 引理：平方可积函数的和与积

内容：设 $f, g \in L^2[a, b]$，则：

- (1) $\forall \alpha, \beta \in \mathbb{R}, \alpha f + \beta g \in L^2[a, b]$。
- (2) $fg$ 在 $[a, b]$ 上绝对可积。

证明思路：

- (1) $(\alpha f + \beta g)^2 \leq 2(\alpha^2 f^2 + \beta^2 g^2)$。
- (2) $|fg| \leq \dfrac{f^2 + g^2}{2}$。

#### 引理：平方可积函数的 Cauchy 不等式

内容：设 $f, g \in L^2[a, b]$，则

$$
\int_a^b |f(x) g(x)| \text{d} x \leq \|f\|_2 \cdot \|g\|_2
$$

证明：

- 任给 $\lambda \in \mathbb{R}$，有

$$
0 \leq \int_a^b (\lambda |f(x)| - |g(x)|)^2 \text{d} x = \lambda^2 \|f\|_2^2 - 2 \lambda \int_a^b |f(x) g(x)| \text{d} x + \|g\|_2^2
$$

- 当 $\|f\|_2^2 > 0$，由判别式非正即证；当 $\|f\|_2^2 = 0$，由 $\lambda$ 的任意性即得 $\displaystyle\int_a^b |f(x) g(x)| \text{d} x = 0$。总之明所欲证。

#### 引理：平方可积函数的 Minkowski 不等式

内容：设 $f, g \in L^2[a, b]$，则

$$
\|f + g\|_2 \leq \|f\|_2 + \|g\|_2
$$

证明：

$$
\begin{aligned}
\|f + g\|_2^2 &= \int_a^b (f(x) + g(x))^2 \text{d} x \\
&= \int_a^b f(x)^2 \text{d} x + 2 \int_a^b f(x) g(x) \text{d} x + \int_a^b g(x)^2 \text{d} x \\
&\leq \int_a^b f(x)^2 \text{d} x + 2 \int_a^b |f(x) g(x)| \text{d} x + \int_a^b g(x)^2 \text{d} x &\quad (fg \text{ 在 } [a, b] \text{ 上绝对可积}) \\
&\leq \|f\|_2^2 + 2\|f\|_2 \cdot \|g\|_2 + \|g\|_2^2 &\quad (\text{Cauchy 不等式}) \\
&= (\|f\|_2 + \|g\|_2)^2
\end{aligned}
$$

- 开方即得 $\|f + g\|_2 \leq \|f\|_2 + \|g\|_2$。

------

下面讨论平方可积函数的均方最佳逼近。记

$$
\mathcal{T}_n = \text{span}(1, \cos x, \sin x, \cdots, \cos nx, \sin nx)
$$

#### 定理：Fourier 均方最佳逼近

内容：

- 设 $f \in L^2[-\pi, \pi]$，$S_n(x)$ 为其 Fourier 级数的部分和函数，则 $S_n$ 是 $f$ 在 $\mathcal{T}_n$ 上的均方误差最小者，即

$$
\forall T_n \in \mathcal{T}_n, \|f - S_n\|_2^2 \leq \|f - T_n\|_2^2
$$

- 且取等当且仅当 $T_n = S_n$。

证明：

- 任取 $T_n = \dfrac{\alpha_0}{2} + \displaystyle\sum_{k = 1}^n (\alpha_k \cos kx + \beta_k \sin kx) \in \mathcal{T}_n$，则

$$
f - T_n = (f - S_n) + (S_n - T_n)
$$

- 注意 $T_n - S_n \in \mathcal{T}_n$，而由三角函数系的正交性可知 $S_n - f$ 与 $\mathcal{T}_n$ 正交，于是

$$
\begin{aligned}
\|f - T_n\|_2^2 &= \|f - S_n\|_2^2 + \|S_n - T_n\|_2^2 \\
&= \|f - S_n\|_2^2 + \frac{\pi}{2}(a_0 - \alpha_0)^2 + \pi \sum_{k = 1}^n ((a_k - \alpha_k)^2 + (b_k - \beta_k)^2) \\
&\geq \|f - S_n\|_2^2
\end{aligned}
$$

- 且取等当且仅当 $\alpha_0 = a_0; \forall 1 \leq k \leq n, \alpha_k = a_k, \beta_k = b_k$，即 $T_n = S_n$。

#### 推论：均方误差单调

内容：设 $f \in L^2[-\pi, \pi]$，$n < m$，则 $\|f - S_m\|_2^2 \leq \|f - S_n\|_2^2$。

证明：注意 $S_n \in \mathcal{T}_n \subset \mathcal{T}_m$，由 $\mathcal{T}_m$ 中的最佳均方逼近为 $S_m$ 即证。

#### 推论：Bessel 不等式

内容：

- 设 $f \in L^2[-\pi, \pi]$，则对 $n \in \mathbb{N}$ 有

$$
\frac{a_0^2}{2} + \sum_{k = 1}^n (a_k^2 + b_k^2) \leq \frac{1}{\pi} \int_{-\pi}^{\pi} f^2(x) \text{d} x
$$

- 特别地，下列正项级数收敛

$$
\frac{a_0^2}{2} + \sum_{k = 1}^{+\infty} (a_k^2 + b_k^2) \leq \frac{1}{\pi} \int_{-\pi}^{\pi} f^2(x) \text{d} x
$$

证明：

- 对于给定的 $n$：

$$
\begin{aligned}
0 &\leq \|f - S_n\|_2^2 \\
&= \int_{-\pi}^{\pi} \left( f(x) - \frac{a_0}{2} - \sum_{k = 1}^n (a_k \cos kx + b_k \sin kx) \right)^2 \text{d} x \\
&= \int_{-\pi}^{\pi} f^2(x) \text{d} x +\int_{-\pi}^{\pi} \frac{a_0^2}{4} \text{d} x + \sum_{k = 1}^n \int_{-\pi}^{\pi} (a_k^2 \cos^2 kx + b_k^2 \sin^2 kx) \text{d} x \\
&- \int_{-\pi}^{\pi} a_0 f(x) \text{d} x - 2 \sum_{k = 1}^n \int_{-\pi}^{\pi} (a_k f(x) \cos kx + b_k f(x) \sin kx) \text{d} x &\quad (\text{三角函数系的正交性}) \\
&= \int_{-\pi}^{\pi} f^2(x) \text{d} x - \pi \left( \frac{a_0^2}{2} + \sum_{k = 1}^n (a_k^2 + b_k^2) \right)
\end{aligned}
$$

- 移项即证。再取上确界即证得正项级数收敛。

#### 定理：导函数可积条件

内容：设 $2 \pi$ 周期函数 $f \in D[-\pi, \pi]$，$f' \in R[-\pi, \pi]$，则 $f$ 的 Fourier 级数在 $\mathbb{R}$ 上绝对一致收敛到 $f$。

证明：

- 由于 $f' \in R[-\pi, \pi]$，可见 $f' \in L^2[-\pi, \pi]$。记 $f'$ 的 Fourier 系数为 $\alpha_0, \alpha_k, \beta_k$，则由逐项微分的系数公式可知

$$
\begin{aligned}
\alpha_0 &= 0 \\
\alpha_k = kb_k, &\quad k \in \mathbb{N}_+ \\
\beta_k = -ka_k, &\quad k \in \mathbb{N}_+
\end{aligned}
$$

- 对 $f'$ 使用 Bessel 不等式，可知

$$
\sum_{k = 1}^{+\infty} k^2(a_k^2 + b_k^2) = \sum_{k = 1}^{+\infty} (\alpha_k^2 + \beta_k^2) \leq \frac{1}{\pi} \int_{-\pi}^{\pi} (f'(x))^2 \text{d} x < +\infty
$$

- 又由 Cauchy 不等式可知

$$
\sum_{k = 1}^{+\infty} \sqrt{a_k^2 + b_k^2} \leq \sqrt{\sum_{k = 1}^{+\infty} k^2(a_k^2 + b_k^2)} \cdot \sqrt{\sum_{k = 1}^{+\infty} \frac{1}{k^2}} < +\infty
$$

- 由于 Fourier 级数逐项 $|a_k \cos kx + b_k \sin kx| \leq \sqrt{a_k^2 + b_k^2}$，由 Weierstrass 判别法即得 $f$ 的 Fourier 级数在 $\mathbb{R}$ 上绝对一致收敛。
- 最后，由点收敛的可导条件就得到 $f$ 的 Fourier 级数在 $\mathbb{R}$ 上绝对一致收敛到 $f$。

#### 引理：三角多项式的均方稠密性

内容：设 $f \in L^2[-\pi, \pi]$，则任给 $\epsilon > 0$，存在 $N \in \mathbb{N}$ 及 $T \in \mathcal{T}_N$，使得 $\|f - T\|_2 < \epsilon$。

证明：

- 由 $\displaystyle\int_{-\pi}^{\pi} f^2(x) \text{d} x$ 收敛，可在各瑕点附近取不交的小区间 $\{[l_i, r_i]\}_{i = 1}^m$ 将其包含，令 $g$ 在这些区间中为 $0$、在区间外与 $f$ 一致，使得

$$
\sum_{i = 1}^m \int_{l_i}^{r_i} f^2(x) \text{d} x < \left( \frac{\epsilon}{4} \right)^2
$$

- 且 $g \in R[-\pi, \pi]$，则 $\|f - g\|_2 < \dfrac{\epsilon}{4}$。
- 设 $m = \displaystyle\inf_{x \in [-\pi, \pi]} g(x), M = \sup_{x \in [-\pi, \pi]} g(x)$。对 $g$ 做分段线性逼近 $h$，使得 $\displaystyle\int_{-\pi}^{\pi} |g(x) - h(x)| \text{d} x < \frac{(\frac{\epsilon}{4})^2}{\max(M - m, 1)}$，且 $m \leq h \leq M$，于是

$$
\|g - h\|_2^2 = \int_{-\pi}^{\pi} (g(x) - h(x))^2 \text{d} x \leq (M - m) \int_{-\pi}^{\pi} |g(x) - h(x)| \text{d} x < \left( \frac{\epsilon}{4} \right)^2
$$

- 故 $h \in C[-\pi, \pi]$，且 $\|g - h\|_2 < \dfrac{\epsilon}{4}$。任取 $\mu \in [m, M]$ 及 $0 < d < \min \left( \dfrac{1}{2} \left( \dfrac{\epsilon}{4 \max(M - m, 1)} \right)^2, \pi \right)$，令

$$
p(x) = \begin{cases}
\mu + \dfrac{x + \pi}{d} (h(-\pi + d) - \mu), &\quad x \in [-\pi, -\pi + d) \\
\mu + \dfrac{\pi - x}{d} (h(\pi - d) - \mu), &\quad x \in (\pi - d, \pi] \\
h(x), &\quad \text{otherwise}
\end{cases}
$$

- 则 $p \in C[-\pi, \pi]$，$p(\pi) = p(-\pi)$，且

$$
\|h - p\|_2^2 \leq 2d(M - m)^2 < \left( \frac{\epsilon}{4} \right)^2
$$

- 故 $\|h - p\|_2 < \dfrac{\epsilon}{4}$，并可以将 $p$ 延拓为 $\mathbb{R}$ 上的连续函数。
- 最后，对 $p$ 应用 Weierstrass 第二逼近定理，取一致逼近误差小于 $\dfrac{\epsilon}{4 \sqrt{2 \pi}}$，即可取得三角多项式 $T \in \mathcal{T}_N \ (N \in \mathbb{N})$，使得

$$
\|p - T\|_2 \leq \sqrt{2 \pi} \sup_{x \in [-\pi, \pi]} |p(x) - T(x)| < \frac{\epsilon}{4}
$$

- 总之，由 Minkowski 不等式即得

$$
\|f - T\|_2 \leq \|f - g\|_2 + \|g - h\|_2 + \|h - p\|_2 + \|p - T\|_2 < \epsilon
$$

#### 定理：Fourier 级数的均方收敛

内容：设 $f \in L^2[-\pi, \pi]$，则 $S_n(x) \to f(x) \text{ in } L^2[-\pi, \pi]$。

证明：

- 任给 $\epsilon > 0$，由三角多项式的均方稠密性可取 $T \in \mathcal{T}_N$，使得 $\|f - T\|_2 < \epsilon$。
- 固定 $T$，则任给 $n > N$，由 $T \in \mathcal{T}_N \subset \mathcal{T}_n$ 及均方最佳逼近定理可知

$$
\|f - S_n\|_2 \leq \|f - T\|_2 < \epsilon
$$

- 故 $S_n(x) \to f(x) \text{ in } L^2[-\pi, \pi]$。

#### 推论：Parseval 等式

内容：设 $f \in L^2[-\pi, \pi]$，则

$$
\frac{1}{\pi} \int_{-\pi}^{\pi} f^2(x) \text{d} x = \frac{a_0^2}{2} + \sum_{k = 1}^{+\infty} (a_k^2 + b_k^2)
$$

证明：

- 由 Bessel 不等式的推导整理得

$$
\frac{1}{\pi} \int_{-\pi}^{\pi} f^2(x) \text{d} x = \left( \frac{a_0^2}{2} + \sum_{k = 1}^n (a_k^2 + b_k^2) \right) + \frac{1}{\pi} \int_{-\pi}^{\pi} (f(x) - S_n(x))^2 \text{d} x
$$

- 令 $n \to +\infty$，由 $S_n(x) \to f(x) \text{ in } L^2[-\pi, \pi]$ 可知均方误差趋于 $0$，明所欲证。

[例 12] $\displaystyle\sum_{n = 1}^{+\infty} \frac{\cos nx}{\sqrt{n}}$ 不是任何平方可积函数的 Fourier 级数，因为 $\displaystyle\sum_{n = 1}^{+\infty} \frac{1}{n}$ 发散。

#### 推论：Fourier 系数相等 $\Rightarrow L^1$ 意义下相等

内容：设 $f, g \in L^2[-\pi, \pi]$，若 $f, g$ 的 Fourier 级数相同，则 $\displaystyle\int_{-\pi}^{\pi} |f(x) - g(x)| \text{d} x = 0$。

证明：

- 对 $f - g$ 使用 Parseval 等式，再由 Cauchy 不等式可知

$$
\left( \int_{-\pi}^{\pi} |f(x) - g(x)| \text{d} x \right)^2 \leq 2 \pi \int_{-\pi}^{\pi} (f(x) - g(x))^2 \text{d} x = 0
$$

- 由平方的非负性即得 $\displaystyle\int_{-\pi}^{\pi} |f(x) - g(x)| \text{d} x = 0$。

#### 定理：广义 Parseval 等式

内容：设 $f, g \in L^2[-\pi, \pi]$，二者的 Fourier 系数分别为 $a_0, (a_k)_{k \in \mathbb{N}_+}, (b_k)_{k \in \mathbb{N}_+}$ 和 $\alpha_0, (\alpha_k)_{k \in \mathbb{N}_+}, (\beta_k)_{k \in \mathbb{N}_+}$，则

$$
\frac{1}{\pi} \int_{-\pi}^{\pi} f(x) g(x) \text{d} x = \frac{a_0 \alpha_0}{2} + \sum_{k = 1}^{+\infty} (a_k \alpha_k + b_k \beta_k)
$$

证明：

- 由 Cauchy 不等式可知 $fg$ 在 $[-\pi, \pi]$ 上绝对可积，而右边的级数绝对收敛，这是因为

$$
\begin{aligned}
\sum_{k = 1}^{+\infty} |a_k \alpha_k + b_k \beta_k| &\leq \sum_{k = 1}^{+\infty} |a_k \alpha_k| + \sum_{k = 1}^{+\infty} |b_k \beta_k| \\
&\leq \sqrt{\sum_{k = 1}^{+\infty} a_k^2} \cdot \sqrt{\sum_{k = 1}^{+\infty} \alpha_k^2} + \sqrt{\sum_{k = 1}^{+\infty} b_k^2} \cdot \sqrt{\sum_{k = 1}^{+\infty} \beta_k^2} \\
&\leq 2 \sqrt{\sum_{k = 1}^{+\infty} (a_k^2 + b_k^2)} \cdot \sqrt{\sum_{k = 1}^{+\infty} (\alpha_k^2 + \beta_k^2)} \\
&< +\infty &\quad (\text{Bessel 不等式})
\end{aligned}
$$

- 分别对 $f + g, f - g$ 使用 Parseval 等式，由系数的线性性将两式相减即得

$$
\begin{aligned}
& \frac{4}{\pi} \int_{-\pi}^{\pi} f(x) g(x) \text{d} x \\
= \ & \frac{1}{\pi} \int_{-\pi}^{\pi} (f(x) + g(x))^2 \text{d} x - \frac{1}{\pi} \int_{-\pi}^{\pi} (f(x) - g(x))^2 \text{d} x \\
= \ & \left( \frac{(a_0 + \alpha_0)^2}{2} + \sum_{k = 1}^{+\infty} ((a_k + \alpha_k)^2 + (b_k + \beta_k)^2) \right) \\
- \ & \left( \frac{(a_0 - \alpha_0)^2}{2} + \sum_{k = 1}^{+\infty} ((a_k - \alpha_k)^2 + (b_k - \beta_k)^2) \right) \\
= \ & 4 \left( \frac{a_0 \alpha_0}{2} + \sum_{k = 1}^{+\infty} (a_k \alpha_k + b_k \beta_k) \right)
\end{aligned}
$$

- 最后除以 $4$ 即证。

#### 推论：平方可积函数的逐项积分公式

内容：设 $f$ 为 $2 \pi$ 周期函数，$f \in L^2[-\pi, \pi]$，若 $f(x) \sim \dfrac{a_0}{2} + \displaystyle\sum_{k = 1}^{+\infty} (a_k \cos kx + b_k \sin kx)$，则对 $[a, b] \subset [-\pi, \pi]$ 有

$$
\int_a^b f(t) \text{d} t = \frac{a_0 (b - a)}{2} + \sum_{k = 1}^{+\infty} \left( a_k \frac{\sin kb - \sin ka}{k} + b_k \frac{\cos ka - \cos kb}{k} \right)
$$

证明：

- 观察到

$$
\int_a^b f(t) \text{d} t = \int_{-\pi}^{\pi} f(t) \chi_{[a, b]}(t) \text{d} t
$$

- 又由于 $\chi_{[a, b]}$ 的 Fourier 系数为

$$
\begin{aligned}
\alpha_0 &= \frac{b - a}{\pi} \\
\alpha_k &= \frac{\sin kb - \sin ka}{k \pi} \\
\beta_k &= \frac{\cos ka - \cos kb}{k \pi}
\end{aligned}
$$

- 故由广义 Parseval 等式即得结论。

[例 13] 已知等式 $x^2 = \dfrac{\pi^2}{3} + 4 \displaystyle\sum_{n = 1}^{+\infty} (-1)^n \frac{\cos nx}{n^2}$ 在 $[a, a + 2 \pi]$ 上成立，求 $a$ 的值，并由此求出 $\displaystyle\sum_{n = 1}^{+\infty} \frac{(-1)^{n - 1}}{n^2}$ 和 $\displaystyle\sum_{n = 1}^{+\infty} \frac{1}{n^4}$ 的闭式。

由右侧三角级数的周期性可知 $a^2 = (a + 2 \pi)^2$，故 $a = -\pi$。

随后令 $x = 0$ 即得 $0 = \dfrac{\pi^2}{3} + 4 \displaystyle\sum_{n = 1}^{+\infty} \frac{(-1)^n}{n^2}$，整理可得

$$
\sum_{n = 1}^{+\infty} \frac{(-1)^{n - 1}}{n^2} = \frac{\pi^2}{12}
$$

再由 Parseval 等式即得 $\dfrac{2 \pi^4}{5} = \dfrac{1}{\pi} \displaystyle\int_{-\pi}^{\pi} x^4 \text{d} x = \dfrac{2 \pi^4}{9} + 16 \sum_{n = 1}^{+\infty} \frac{1}{n^4}$，整理可得

$$
\sum_{n = 1}^{+\infty} \frac{1}{n^4} = \frac{\pi^4}{90}
$$

### 复数项级数与 Euler 公式

#### 定义：复数项级数的收敛

设 $z_n = u_n + \text{i} v_n \in \mathbb{C}$，其中 $u_n, v_n \in \mathbb{R}$。若实数项级数 $\displaystyle\sum_{n = 0}^{+\infty} u_n, \sum_{n = 0}^{+\infty} v_n$ 分别收敛到 $u, v$，则称 $\displaystyle\sum_{n = 0}^{+\infty} z_n$ 收敛，并定义

$$
\sum_{n = 0}^{+\infty} z_n = u + \text{i} v
$$

记 $S_N = \displaystyle\sum_{n = 0}^N z_n$，由于

$$
|S_N - (u + \text{i} v)|^2 = (\text{Re } S_N - u)^2 + (\text{Im } S_N - v)^2
$$

可见上述定义等价于复平面中的部分和序列按模收敛。

#### 命题：绝对收敛蕴涵收敛

内容：若实数项级数 $\displaystyle\sum_{n = 0}^{+\infty} |z_n|$ 收敛，则复数项级数 $\displaystyle\sum_{n = 0}^{+\infty} z_n$ 收敛。

证明：由 $|u_n|, |v_n| \leq |z_n|$ 可知两个实数项级数均绝对收敛、进而分别收敛，故由定义即得原复数项级数收敛。

#### 定义：复指数函数

给定 $z \in \mathbb{C}$，由于实数项级数 $\displaystyle\sum_{n = 0}^{+\infty} \dfrac{|z|^n}{n!} = e^{|z|}$ 收敛，以下定义对所有复数有意义：

$$
e^z \triangleq \sum_{n = 0}^{+\infty} \frac{z^n}{n!}
$$

且在 $\mathbb{R}$ 上与原有的指数函数相容。

#### 定理：Euler 公式

内容：设 $x \in \mathbb{R}$，则：

- (1) $e^{\text{i} x} = \cos x + \text{i} \sin x$。
- (2) $\cos x = \dfrac{e^{\text{i} x} + e^{-\text{i} x}}{2}, \sin x = \dfrac{e^{\text{i} x} - e^{-\text{i} x}}{2 \text{i}}$。

证明：

- (1) 由绝对收敛可将 $e^{\text{i} x}$ 中的偶数项与奇数项分开，再由 $\cos, \sin$ 的 Taylor 展开式可得

$$
\begin{aligned}
e^{\text{i} x} &= \sum_{k = 0}^{+\infty} \frac{(\text{i} x)^{2k}}{(2k)!} + \sum_{k = 0}^{+\infty} \frac{(\text{i} x)^{2k + 1}}{(2k + 1)!} \\
&= \sum_{k = 0}^{+\infty} \frac{(-1)^k x^{2k}}{(2k)!} + \text{i} \sum_{k = 0}^{+\infty} \frac{(-1)^k x^{2k + 1}}{(2k + 1)!} \\
&= \cos x + \text{i} \sin x
\end{aligned}
$$

- (2) 由 $\cos, \sin$ 的奇偶性可知

$$
e^{-\text{i} x} = \cos x - \text{i} \sin x
$$

- 加减整理即得

$$
\cos x = \frac{e^{\text{i} x} + e^{-\text{i} x}}{2}, \quad \sin x = \frac{e^{\text{i} x} - e^{-\text{i} x}}{2 \text{i}}
$$

#### Fourier 级数的复数形式

现考虑一般的周期 $T > 0$，令频率 $\omega = \dfrac{2 \pi}{T}$。设 $f$ 的 Fourier 级数为

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} (a_n \cos n \omega x + b_n \sin n \omega x)
$$

其中 $a_n = \dfrac{2}{T} \displaystyle\int_{-\frac{T}{2}}^{\frac{T}{2}} f(t) \cos n \omega t \text{d} t, b_n = \frac{2}{T} \int_{-\frac{T}{2}}^{\frac{T}{2}} f(t) \sin n \omega t \text{d} t$。将 Euler 公式代入得到

$$
f(x) \sim \frac{a_0}{2} + \sum_{n = 1}^{+\infty} \left( \frac{a_n - \text{i} b_n}{2} e^{\text{i} n \omega x} + \frac{a_n + \text{i} b_n}{2} e^{-\text{i} n \omega x} \right)
$$

若令

$$
c_n = \begin{cases}
\dfrac{a_0}{2}, &\quad n = 0 \\
\dfrac{a_n - \text{i} b_n}{2}, &\quad n > 0 \\
\dfrac{a_{-n} + \text{i} b_{-n}}{2}, &\quad n < 0
\end{cases}
$$

则有

$$
f(x) \sim \sum_{n = -\infty}^{+\infty} c_n e^{\text{i} n \omega x}
$$

称为 $f$ 的复数形式的 Fourier 级数。

> _Rmk._ 这里的双向求和采用对称部分和的约定，即取部分和
> $$
> \tilde{S}_N(x) = \sum_{n = -N}^N c_n e^{\text{i} n \omega x}
> $$
> 并以此定义相应的收敛性，故可直接继承实数形式 Fourier 级数的收敛结论。

事实上，利用 Euler 公式容易推知对 $n \in \mathbb{Z}$ 皆有

$$
c_n = \frac{1}{T} \int_{-\frac{T}{2}}^{\frac{T}{2}} f(t) e^{-\text{i} n \omega t} \text{d} t
$$

同时 $\{e^{\text{i} n \omega t}\}_{n \in \mathbb{Z}}$ 在复内积

$$
\langle u, v \rangle = \frac{1}{T} \int_{-\frac{T}{2}}^{\frac{T}{2}} u(t) \overline{v(t)} \text{d} t
$$

下恰好构成模长为 $1$、两两正交的函数系。
