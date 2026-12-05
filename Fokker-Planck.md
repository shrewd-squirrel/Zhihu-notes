---
zhihu-title: 全网最详细Fokker-Planck方程教程
zhihu-topics: Fokker-Planck
zhihu-link: https://zhuanlan.zhihu.com/p/2007897964954285784
zhihu-updated-at: 2026-02-19 22:44
---
# Derive of FP
考虑以下随机微分方程（SDE）：

$$
dX_t = b(X_t, t)dt + \sigma(X_t, t)dW_t
$$

我们假设其转移概率密度函数存在，并定义为：

$$
p(x, t|y, s)dx = P(X_t \in [x, x+dx) | X_s = y), \quad \text{for } t \ge s
$$

对于任意一个足够光滑的函数 $f$，根据伊藤公式（Itô's formula），我们有：

$$
df(X_t) = \nabla f(X_t) \cdot dX_t + \frac{1}{2}(dX_t)^T \cdot \nabla^2 f(X_t) \cdot (dX_t)
$$

代入SDE，可以得到：

$$
df(X_t) = \left( b \cdot \nabla f + \frac{1}{2}\sigma\sigma^T : \nabla^2 f \right)dt + \nabla f \cdot \sigma \cdot dW_t
$$

将两边从 $s$ 到 $t$ 进行积分，我们得到：

$$
f(X_t) - f(X_s) = \int_s^t \nabla f(X_\tau) \cdot \{b(X_\tau, \tau)d\tau + \sigma(X_\tau, \tau)dW_\tau\} + \frac{1}{2}\int_s^t \sum_{i,j} \frac{\partial^2}{\partial x_i \partial x_j}f(X_\tau) a_{ij}(X_\tau, \tau)d\tau
$$

其中，扩散矩阵 $A(x,t) = \sigma(x,t)\sigma^T(x,t) = (a_{ij}(x,t))$。在给定 $X_s = y$ 的条件下，对两边取期望，得到：

$$
E_{y,s}f(X_t) - f(y) = E_{y,s} \int_s^t (Lf)(X_\tau, \tau)d\tau
$$

这里的算子 $L$ 定义为：

$$
(Lf)(x,t) = b(x,t) \cdot \nabla f(x) + \frac{1}{2}\sum_{i,j} a_{ij}(x,t) \frac{\partial^2}{\partial x_i \partial x_j}f(x)
$$

$L$ 实际上是由该SDE定义的扩散过程的生成元。

用转移概率密度 $p(x,t|y,s)$ 来表示，我们有：

$$
\int_{\mathbb{R}^d} f(x)p(x,t|y,s)dx - f(y) = \int_s^t \int_{\mathbb{R}^d} (Lf)(x,\tau)p(x,\tau|y,s)dxd\tau
$$

这正是以下偏微分方程（PDE）弱解的定义：

$$
\frac{\partial}{\partial t}p(x,t|y,s) = (L^*p)(x,t|y,s), \quad p(x,t|y,s)|_{t=s} = \delta(x-y), \quad t > s
$$

其中算子 $L^*$ 是 $L$ 的形式伴随（formal adjoint），通过 $\langle Lf, g \rangle = \langle f, L^*g \rangle$ 定义。这里的 $\langle \cdot, \cdot \rangle$ 表示 $L^2(\mathbb{R}^d)$ 中的标准内积。通过简单的计算可以得到：

$$
(L^*f)(x,t) = -\nabla_x \cdot (b(x,t)f(x)) + \frac{1}{2}\nabla_x^2 : (A(x,t)f(x))
$$

其中 $\nabla_x^2 : (Af) = \sum_{i,j} \partial_{ij}^2(a_{ij}f)$。

这个方程被称为 **Kolmogorov前向方程**，在物理学文献中则被称为 **福克-普朗克方程**。“前向”一词意味着它描述的是时间上向前演化的过程，即 $t \ge s$ 且 $t$ 是自变量。

如果 $X_s$ 的概率密度是 $\rho_0$，并且我们用 $\rho(\cdot, t)$ 表示 $X_t$ 的概率密度，那么 $\rho$ 也满足前向Kolmogorov方程。这是因为：

$$
\rho(x,t) = \int p(x,t|y,s)\rho_0(y)dy
$$

我们可以将前向Kolmogorov方程的两边对 $\rho_0$ 进行积分得到该结论。

### 示例

**布朗运动**

SDE为：

$$
dX_t = dW_t, \quad X_0 = 0
$$

因此，福克-普朗克方程为：

$$
\frac{\partial p}{\partial t} = \frac{1}{2}\Delta p, \quad p(x,0) = \delta(x)
$$

这是一个热传导方程，其解是众所周知的：

$$
p(x,t) = \frac{1}{\sqrt{2\pi t}} \exp\left(-\frac{x^2}{2t}\right)
$$

这正是正态分布 $N(0, tI)$ 的概率密度函数。

**布朗动力学**

考虑由以下方程描述的随机粒子的过阻尼动力学：

$$
dX_t = -\frac{1}{\gamma}\nabla U(X_t)dt + \sqrt{\frac{2k_B T}{\gamma}}dW_t
$$

其福克-普朗克方程为：

$$
\frac{\partial p}{\partial t} - \nabla \cdot \left(\frac{1}{\gamma}\nabla U(x)p\right) = \frac{k_B T}{\gamma} \Delta p = D\Delta p
$$

其中 $D = k_B T / \gamma$ 是扩散系数。

这个方程在物理学中被称为 **Smoluchowski方程**。它也可以通过以下方式推导。首先，定义与概率密度 $p$ 相关的自由能：

$$
F[p] = U[p] - TS[p] = \int_{\mathbb{R}^d} U(x)p(x)dx + k_B T \int_{\mathbb{R}^d} p(x)\log p(x) dx
$$

其中第一项是内能，第二项是熵的相反数乘以温度。化学势 $\mu$ 定义为自由能相对于概率密度的变化，即：

$$
\mu = \frac{\delta F}{\delta p} = k_B T(1 + \log p(x)) + U(x)
$$

在过阻尼状态下，速度场 $u$ 由菲克定律（Fick's law）给出：

$$
u(x) = -\frac{1}{\gamma}\nabla\mu
$$

其中 $\gamma$ 是摩擦系数。那么，流密度为：

$$
j(x) = p(x)u(x)
$$

Smoluchowski方程就是连续性方程：

$$
\frac{\partial p}{\partial t} + \nabla \cdot j = 0
$$

这与我们之前推导的福克-普朗克方程是相同的。

**Stratonovich SDE**

如果底层的随机动力学是一个Stratonovich SDE，那么它的转移概率密度满足：

$$
\frac{\partial p}{\partial t} + \nabla \cdot (bp) = \frac{1}{2}\nabla \cdot (\sigma \cdot \nabla \cdot (\sigma p))
$$

其中 $\nabla \cdot (\sigma \cdot \nabla \cdot (\sigma p)) = \sum_{i,j,k} \partial_i(\sigma_{ik}\partial_j(\sigma_{jk}p))$。

**朗之万动力学 (Langevin dynamics)**

我们已经定义了惯性粒子在力场中受摩擦和噪声影响的朗之万动力学。我们可以直接写出其福克-普朗克方程：

$$
\frac{\partial p}{\partial t} + v \cdot \nabla_x p - \nabla_v \cdot \left(\left(-\gamma v + \nabla U(x)\right)p\right) = \frac{k_B T}{\gamma} \Delta_v p
$$

请注意，这里的扩散是退化的，因为我们只有关于速度的拉普拉斯项 $\Delta_v p$。

**单位球面上的布朗运动**

在单位球面 $S^{n-1}$ 上的布朗运动的SDE具有Stratonovich形式：

$$
dX_t = (I - X_t \otimes X_t) \circ dW_t, \quad X_t|_{t=0} = X_0 \in S^{n-1}
$$

该SDE的Itô形式为：

$$
dX_t = -\frac{n-1}{2}X_t dt + (I - X_t \otimes X_t)dW_t
$$

与此过程相关的算子 $L$ 为：

$$
Lf(x) = -\frac{n-1}{2}x \cdot \nabla f(x) + \frac{1}{2}\Delta f(x) + \frac{1}{2}x \otimes x : \nabla^2 f(x), \quad x \in S^{n-1}
$$

当 $n=3$ 时，福克-普朗克方程可以写成：

$$
\frac{\partial p}{\partial t} = \frac{1}{2}R_x^2 p, \quad x \in S^2
$$

其中 $R_x = x \times \nabla_x$ 且 $R_x^2 = R_x \cdot R_x$。在球坐标系下，对于 $R_x^2$，我们得到 $S^2$ 上的Laplace-Beltrami算子：

$$
R_x^2 = \Delta_{S^2} = \frac{1}{\sin\theta}\frac{\partial}{\partial\theta}\left(\sin\theta\frac{\partial}{\partial\theta}\right) + \frac{1}{\sin^2\theta}\frac{\partial^2}{\partial\phi^2}
$$

# 边界条件

许多随机问题发生在一个有界区域 $U$ 内，在这种情况下，需要设定边界条件。为了在不同情况下设定合适的边界条件，我们需要理解在福克-普朗克方程的连续性形式中的 **概率流**：

$$
j(x,t) = b(x,t)p(x,t) - \frac{1}{2}\nabla \cdot (A(x,t)p(x,t))
$$

福克-普朗克方程可以写作：

$$
\frac{\partial p(x,t)}{\partial t} + \nabla \cdot j(x,t) = 0
$$

为了理解概率流的角色，我们来研究由一个边界 $S_{12}$ 分隔的两个区域 $R_1$ 和 $R_2$ 之间的概率通量。

考虑在时间 $t$ 到 $t+\delta t$ 期间从区域 $R_1$ 转移到 $R_2$ 的概率。我们有：

$$
P_{1\to 2} = \int_{R_2} dx \int_{R_1} dy \, p(x, t+\delta t; y, t)
$$

同理，从区域 $R_2$ 转移到 $R_1$ 的概率形式为：

$$
P_{2\to 1} = \int_{R_1} dx \int_{R_2} dy \, p(x, t+\delta t; y, t)
$$

因此，从 $R_2$ 到 $R_1$ 的净概率流率为：

$$
J_{2\to 1} = \lim_{\delta t \to 0} (P_{2\to 1} - P_{1\to 2})/\delta t
$$

利用等式 $\int_{R_2} dx \int_{R_1} dy \, p(x, t; y, t) = 0$，我们得到：

$$
J_{2\to 1} = \int_{R_1} dx \int_{R_2} dy \, \frac{\partial p}{\partial t}(x,t;y,s=t) - \int_{R_2} dx \int_{R_1} dy \, \frac{\partial p}{\partial t}(x,t;y,s=t)
$$

$$
= \int_{R_2} dx \, \nabla_x \cdot j(x,t;R_1,t) - \int_{R_1} dx \, \nabla_x \cdot j(x,t;R_2,t)
$$

$$
= \int_{S_{12}} dS \, n \cdot (j(x,t;R_1,t) + j(x,t;R_2,t))
$$

其中 $j(x,t;R_1,t) := \int_{R_1} dy \, j(x,t;y,t)$，$n$ 是从 $R_2$ 指向 $R_1$ 的法向量。最后一个等式是通过散度定理以及 $j(x,t;R_2,t)=0$ 当 $x \in S_1$ 和 $j(x,t;R_1,t)=0$ 当 $x \in S_2$ 的事实得到的。

由于 $x \in R_1 \cup R_2$，我们有 $j(x,t) = \int_{\mathbb{R}^d} dy \, j(x,t;y,t) = j(x,t;R_1,t) + j(x,t;R_2,t)$，因此：

$$
J_{2\to 1} = \int_{S_{12}} dS \, n \cdot j(x,t)
$$

回想一下，在离散时间马尔可夫链中，概率通量定义为从状态 $i$ 到状态 $j$ 在时间 $n$ 的 $J_{ij}^n = \mu_{n,i} p_{ij} - \mu_{n,j} p_{ji}$，对于连续时间马尔可夫链则是 $J_{ij}(t) = \mu_i(t) p_{ij} - \mu_j(t) p_{ji}$。我们可以看到 $n \cdot j(x,t)$ 正是 $J_{ij}(t)$ 沿着特定方向 $n$ 的连续空间版本。

最常用的两种边界条件如下：

**反射边界条件**
粒子在边界 $\partial U$ 处被反射。因此，不会有概率通量穿过 $\partial U$。所以我们有：

$$
n \cdot j(x,t) = 0, \quad x \in \partial U
$$

在这种情况下，总概率是守恒的，因为：

$$
\frac{d}{dt} \int_U p(x,t) dx = - \int_U \nabla_x \cdot j(x,t) dx = - \oint_{\partial U} n \cdot j(x,t) dS = 0
$$

**吸收边界条件**
粒子一旦到达边界 $\partial U$ 就会被吸收（或移除）。因此，边界 $\partial U$ 上的概率为零。吸收边界条件为：

$$
p(x,t) = 0, \quad x \in \partial U
$$

在这种情况下，总概率不再守恒。

# 中期总结
所以说，FP方程其实就是动力学的一部分，物理里的动力学天生以概率去描述粒子的分布，而这个密度分布函数就满足一个PDE和BC。但是从随机的角度看，对于任何一个粒子我们也能以SDE进行描述。进一步我们衍生出流的概念，也就是已知一种分布，经过SDE演化或者动力学演化，会映射到什么分布，这也是随机SDE和确定的PDE连接的桥梁。进一步我们可以估计一种流的Uncertainty Quanlification。这都是比SDE更有用的信息。

# 向后方程
我们现在推导转移概率密度 $p(x,t|y,s)$ 关于变量 $y$ 和 $s$ 的方程。假设 $X_t$ 满足我们之前定义的SDE。令 $f$ 是一个具有紧支集的 smooth function，并令

$$
u(y,s) = E_{y,s}f(X_t) = \int_{\mathbb{R}^d} f(x)p(x,t|y,s)dx, \quad s \le t.
$$

在 $u(y,s)$ 光滑的假设下，通过伊藤公式，我们有以下形式计算：

$$
du(X_\tau, \tau) = (\partial_\tau u + Lu)(X_\tau, \tau)d\tau + \nabla u \cdot \sigma \cdot dW_\tau
$$

取期望后，我们得到：

$$
\lim_{t \to s} \frac{1}{t-s} (E_{y,s}u(X_t, t) - u(y,s)) = \lim_{t \to s} E_{y,s} \frac{1}{t-s} \int_s^t (\partial_\tau u + Lu)(X_\tau, \tau)d\tau
$$

$$
= \partial_s u(y,s) + (Lu)(y,s).
$$

另一方面，很明显：

$$
E_{y,s}u(X_t, t) = E_{y,s}f(X_t) = u(y,s).
$$

因此，我们得到：

$$
\partial_s u(y,s) + (Lu)(y,s) = 0.
$$

由于 $f$ 的任意性，我们可以得到关于 $p$ 的方程：

$$
\partial_s p(x,t|y,s) + (L_y p)(x,t|y,s) = 0, \quad p(x,t|y,t) = \delta(x-y), \quad s < t.
$$

这就是 **Kolmogorov向后方程**。其中 $L_y$ 表示算子 $L$ 作用于 $y$变量。

关于向后方程的边界条件，我们有：

**吸收边界条件**: 对于 $y \in \partial U$，有 $p(x,t|y,s) = 0$。

**反射边界条件**: 对于 $y \in \partial U$，有 $n \cdot A(y,s) \cdot \nabla_y p(x,t|y,s) = 0$，其中 $n$ 是 $\partial U$ 的单位法向量。在一维情况下，反射边界条件简化为 $\frac{\partial p}{\partial y} = 0$。

# 不变分布
假设扩散过程的漂移和扩散张量不依赖于时间 $t$。我们可以问这个过程是否存在一个平稳或不变的分布，以及这种分布是否唯一。使用福克-普朗克方程，这个问题就转化为，对于下面的偏微分方程，配上合适的边界条件和归一化条件，是否存在唯一解：

$$
\nabla_x \cdot (b(x)p_s(x)) = \frac{1}{2}\nabla_x^2 : (A(x) p_s(x))
$$

通常，如果张量 $A(x)$ 是一致有界且非退化的，即存在正常数 $c_1$ 和 $c_2$ 使得对于所有的 $x$ 和 $\xi, \zeta \in \mathbb{R}^d$，满足：

$$
|\xi^T A(x) \zeta| \le c_2 |\xi| |\zeta| \quad \text{和} \quad \xi^T A(x) \xi \ge c_1 |\xi|^2
$$

那么，在合适的边界条件下，我们期望该方程有一个唯一的归一化解。

考虑一个遵循布朗动力学的粒子。其不变分布满足 $\nabla \cdot j_s(x) = 0$，其中稳态通量 $j_s$ 的定义我们已经给出。在这种情况下，我们可以寻找满足更强条件的平衡解：

$$
j_s(x) = 0
$$

这就是连续情况下的 **细致平衡条件（detailed balance condition）**，它意味着化学势 $\mu$ 是一个常数。其解是众所周知的吉布斯分布：

$$
p_s(x) = \frac{1}{Z} \exp\left(-\frac{U(x)}{k_B T}\right)
$$

其中 $Z$ 是归一化常数：

$$
Z = \int_{\mathbb{R}^d} e^{-\frac{U(x)}{k_B T}} dx
$$

作为另一个例子，考虑 **Ornstein-Uhlenbeck 过程**。从细致平衡条件 $j_s(x)=0$，我们有：

$$
-\gamma x p_s(x) - \frac{1}{2}\sigma^2 \nabla p_s(x) = 0
$$

因此，不变的概率密度函数 $p_s(x)$ 的形式为：

$$
p_s(x) = \frac{1}{Z} \exp\left(-\frac{\gamma x^2}{\sigma^2}\right) \sim N\left(0, \frac{\sigma^2}{2\gamma}\right)
$$

这与我们之前得到的结果完全一致。

回到细致平衡条件，回想一下，离散时间马尔可夫链的细致平衡形式为 $\mu_{s,i} p_{ij} = \mu_{s,j} p_{ji}$，其中 $\mu_s$ 是不变分布。这等价于条件 $J_{ij} = 0$，即每条边上的净流为零。这显然比不变性条件（只要求每个节点的净流入和流出为零）要强。类似地，在连续情况下，电流 $j_s$ 为零的平衡条件比仅要求电流的散度为零的不变性条件要强。显然，有些系统的平衡条件是永远不会满足的。

实际上，上述的细致平衡条件是在一个更普遍的框架下的一个具体形式。首先，我们定义一个变量 $x$，如果它在时间反演变换下应该改变符号，则称其为 **奇变量（odd）**，否则为 **偶变量（even）**。例如，对于动力学 $\dot{x} = -\nabla U(x)$，变量 $x$ 是偶的，因为 $\tilde{x}(t) = x(-t)$ 简单地保持了时间反演对称性。对于动力学 $\dot{x} = v, \dot{v} = -\nabla U(x)$，变量 $x, v$ 分别是偶和奇的，因为 $(\tilde{x}(t), \tilde{v}(t)) = (x(-t), -v(-t))$ 保持了时间反演对称性。

用相应的对角符号矩阵 $s$（其中 $s_{ii} = 1$ 或 $-1$，取决于 $x_i$ 是偶变量还是奇变量），细致平衡条件要求平稳联合概率密度函数 $p_s$ 满足：

$$
p_s(z, t+s; x, s) = p_s(sx, t+s; sz, s) \quad \text{for all } s, t \ge 0
$$

这等价于：

$$
p_s(x) = p_s(sx), \quad p(z, t|x, 0)p_s(x) = p(sx, t|sz, 0)p_s(z)
$$

特别地，对于SDE $dY_t = b(Y_t)dt + \sigma(Y_t)dW_t$，可以证明该条件等价于：

(i) $s \cdot b(sy)p_s(y) = -b(y)p_s(y) + \nabla \cdot (A(y)p_s(y))$
(ii) $s \cdot A(sy) = A(y) \cdot s$

当所有变量都是偶类型时，即 $s = I$，条件(ii)是平凡的，而(i)给出了我们之前看到的细致平衡条件。这个广义的细致平衡条件在考虑朗之万过程的不变分布时非常有用。我们有：

$$
y = \begin{pmatrix} x \\ v \end{pmatrix}, \quad b = \begin{pmatrix} v \\ -\frac{\gamma}{m}v - \frac{1}{m}\nabla U \end{pmatrix}, \quad A(y) = \begin{pmatrix} 0 & 0 \\ 0 & \frac{2k_B T \gamma}{m^2}I \end{pmatrix}
$$

在这种情况下，$x$ 是偶的，$v$ 是奇的，所以我们设置：

$$
s = \begin{pmatrix} I & 0 \\ 0 & -I \end{pmatrix}
$$

通过这种设置，条件(ii)再次是平凡的，而(i)给出：

$$
\frac{1}{p_s(y)}\nabla_v p_s(y) = -\frac{mv}{k_B T}
$$

因此：

$$
p_s(y) = \frac{1}{Z_v} \exp\left(-\frac{mv^2}{2k_B T}\right)f(x)
$$

将此式代入稳态方程 $\nabla \cdot j_s = 0$，我们得到：

$$
f(x) = \frac{1}{Z_x} \exp\left(-\frac{U(x)}{k_B T}\right)
$$

总结来说，满足细致平衡条件的朗之万方程的不变分布具有很好的形式：

$$
p_s(y) = \frac{1}{Z} \exp\left(-\frac{H(x,v)}{k_B T}\right)
$$

其中 $H(x,v) = m|v|^2/2 + U(x)$ 是系统的哈密顿量。
