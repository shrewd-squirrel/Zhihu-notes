---
zhihu-title: 一篇带你搞定Feynman-Kac Formula
zhihu-topics: 马尔科夫过程 费曼卡茨公式
zhihu-link: https://zhuanlan.zhihu.com/p/2008454031119516062
zhihu-created-at: 2026-02-21 00:12
zhihu-updated-at: 2026-02-22 12:15
---

# 1. 马尔科夫半群 (The Markov Semigroup)

利用 PDE 方法研究扩散过程的核心在于其马尔科夫性（Markovianity）。为简化讨论，本节仅考虑**时齐（Time-homogeneous）** SDE：

$$ dX_t = b(X_t)dt + \sigma(X_t)dW_t $$

其中漂移项 $b$ 和扩散项 $\sigma$ 均不依赖于时间 $t$。此时转移核是时齐的，即 $p(B, t+s | y, s) = p(t, y, B)$。

对于任意有界可测函数 $f$，利用马尔科夫性可得如下关系：
$$ E_x [f(X_{t+s})] = E_x [ E (f(X_{t+s}) | \mathcal{F}_s) ] = E_x [ E_{X_s}[f(X_t)] ] $$
*(注：此处最后一步通常写作 $E_x[u(X_s, t)]$，其中 $u(y, t) = E_y[f(X_t)]$)*

在 $b$ 和 $\sigma$ 有界且满足 Lipschitz 条件下，我们可以定义马尔科夫半群 $T_t: C_0(\mathbb{R}^d) \to C_0(\mathbb{R}^d)$：
$$ T_t f(x) = E_x [f(X_t)] $$
该半群是强连续的（即 **Feller Semigroup**）：
$$ \lim_{t\to 0+} \|T_t f - f\|_\infty = 0, \quad \forall f \in C_0(\mathbb{R}^d) $$

基于此，定义 $T_t$ 的**无穷小生成元 (Infinitesimal Generator)** $A$：
$$ Af(x) = \lim_{t\to 0+} \frac{E_x[f(X_t)] - f(x)}{t} $$
对于光滑函数 $f \in C_c^2(\mathbb{R}^d)$，由 Itô 公式可知 $A$ 即为我们熟悉的二阶微分算子 $L$：
$$ Af(x) = Lf(x) = b(x) \cdot \nabla f(x) + \frac{1}{2} \text{Tr}(\sigma \sigma^T \nabla^2 f(x)) $$

### 定理：Kolmogorov Backward Equation

函数 $u(x, t) = E_x[f(X_t)]$ 满足如下柯尔莫哥洛夫后向方程（对于 $f \in C_c^2(\mathbb{R}^d)$）：

$$
\begin{cases}
\partial_t u = Au(x) \\
u|_{t=0} = f(x)
\end{cases}
$$

**证明：**

由于 $f \in C_c^2$，由 Itô 公式可知 $u(x, t)$ 关于 $t$ 可微。
对于固定的 $t > 0$，定义 $g(x) = u(x, t)$。
利用生成元的定义和马尔科夫性质：
$$
\begin{aligned}
Ag(x) &= \lim_{s\to 0+} \frac{1}{s} E_x [g(X_s) - g(x)] \\
&= \lim_{s\to 0+} \frac{1}{s} ( E_x [ u(X_s, t) ] - u(x, t) ) \\
&= \lim_{s\to 0+} \frac{1}{s} ( E_x [ E_{X_s}[f(X_t)] ] - E_x[f(X_t)] ) \\
&= \lim_{s\to 0+} \frac{1}{s} ( E_x [ f(X_{t+s}) ] - E_x[f(X_t)] ) \\
&= \lim_{s\to 0+} \frac{u(x, t+s) - u(x, t)}{s} \\
&= \partial_t u(x, t)
\end{aligned}
$$
即 $u(\cdot, t) \in D(A)$ 且 $\partial_t u = Au$。证毕。

# 2. 费曼-卡茨公式 (Feynman-Kac Formula)

此前我们主要利用 PDE 方法研究扩散过程，反之亦然：我们可以利用概率方法研究 PDE。对于某些 PDE，其解可以用随机过程明确表示，费曼-卡茨公式（Feynman-Kac Formula）即为经典一例。

考虑如下方程：
$$
\begin{cases}
\partial_t v = Lv + qv \\
v|_{t=0} = f(x)
\end{cases}
$$
其中 $L$ 是扩散过程 $\{X_t\}$ 的生成元，$q$ 是给定的光滑函数（物理上可视为势函数）。

若 $q=0$（无势函数项），我们已知：
$$ v(x,t) = E_x[f(X_t)] $$
这意味着 $q=0$ 时，方程的解即为扩散过程的平均值。费曼-卡茨公式则处理更一般的 $q$ 不为零的情形。

为了直观理解该公式，先考虑**没有扩散项**的情况。此时 PDE 变为：
$$ \partial_t v = b \cdot \nabla v + qv, \quad v|_{t=0} = f(x) $$
利用特征线法（Method of Characteristics），其解由 ODE $\frac{dX_t}{dt} = b(X_t), X_0=x$ 给出：
$$ v(x,t) = \exp\left( \int_0^t q(X_s) ds \right) f(X_t) $$

### 定理：费曼-卡茨公式

设 $f \in C_c^2(\mathbb{R}^d)$ 且 $q \in C(\mathbb{R}^d)$ 连续且有界。则上述 PDE (含扩散项) 的解为：
$$ v(x,t) = E_x \left[ \exp\left( \int_0^t q(X_s) ds \right) f(X_t) \right] $$

**证明：**

令 $Y_t = f(X_t)$，$Z_t = \exp\left( \int_0^t q(X_s) ds \right)$，并定义 $v(x,t) = E_x[Y_t Z_t]$。假设 $v(x,t)$ 关于 $t$ 可微，利用生成元 $A$ 的定义：

$$
\begin{aligned}
Av(x, t) &= \lim_{s \to 0} \frac{1}{s} \left( E_x[v(X_s, t)] - v(x, t) \right) \\
&= \lim_{s \to 0} \frac{1}{s} \left( E_x [ E_{X_s} [Z_t f(X_t)] ] - E_x [ Z_t f(X_t) ] \right) \\
&= \lim_{s \to 0} \frac{1}{s} \left( E_x \left[ \exp\left( \int_0^t q(X_{r+s}) dr \right) f(X_{t+s}) \right] - E_x [ Z_t f(X_t) ] \right) \\
&= \lim_{s \to 0} \frac{1}{s} E_x \left[ \exp\left( -\int_0^s q(X_r) dr \right) Z_{t+s} f(X_{t+s}) - Z_t f(X_t) \right]
\end{aligned}
$$

我们将上式拆分为两部分进行极限讨论：
$$
\begin{aligned}
&\frac{1}{s} E_x [ Z_{t+s} f(X_{t+s}) - Z_t f(X_t) ] \\
&+ \frac{1}{s} E_x \left[ Z_{t+s} f(X_{t+s}) \left( \exp\left( -\int_0^s q(X_r) dr \right) - 1 \right) \right]
\end{aligned}
$$

当 $s \to 0$ 时：
1. 第一项根据定义趋于 $\partial_t v(x, t)$；
2. 第二项中，由于 $\exp(-\int_0^s q(X_r) dr) - 1 \approx -s q(x)$，该项趋于 $-q(x)v(x, t)$。

综上所述，我们得到：
$$ Av(x, t) = \partial_t v - q(x)v(x, t) $$
整理即得 $\partial_t v = Av + qv$。证毕。

