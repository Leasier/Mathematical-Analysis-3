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
