### Fourier 级数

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

- 在 $U(x_0, \delta)$ 中它 $> 1$、在 $[x_0 - \pi, x_0 + \pi] \backslash U(x_0, \delta)$ 中它 $\leq 1$。令 $q = T_0 \left( x_0 + \dfrac{\delta}{2} \right) > 1$，则 $T_0$ 在 $\overline{U \left( x_0, \dfrac{\delta}{2} \right)}$ 中 $\geq q$。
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
&= \frac{2}{\pi} \left. \left( \left( \frac{\sin((2n + 1)x)}{(2n + 1)^2} - \frac{x \cos((2n + 1)x)}{2n + 1} \right) - \left( \frac{\sin((2n - 1)x)}{(2n - 1)^2} - \frac{x \cos((2n - 1)x)}{2n - 1} \right) \right) \right|_0^{\frac{\pi}{2}} \\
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

------

为了处理 Fourier 级数的系数，下面给出一个 Riemann-Lebesgue 引理稍加推广的形式。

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
