---
zhihu-title: 全网最详细的点估计方法
zhihu-topics: 数理统计
zhihu-link: https://zhuanlan.zhihu.com/p/2010951399974921140
zhihu-created-at: 2026-02-28 00:01
zhihu-updated-at: 2026-03-01 18:09
---
# 点估计 (Point Estimation)

## 1. 矩估计 (The Method of Moments, MoM)

假设参数为 $\theta = (\theta_1, \dots, \theta_k)$。首先定义样本矩：
$$
m_1 = \frac{1}{n} \sum_{i=1}^n X_i, \quad m_2 = \frac{1}{n} \sum_{i=1}^n X_i^2, \quad \dots, \quad m_k = \frac{1}{n} \sum_{i=1}^n X_i^k
$$

令 $\hat{\theta} = (\hat{\theta}_1, \dots, \hat{\theta}_k)$ 满足如下方程组：
$$
\begin{aligned}
\mu_1(\theta) &= E(X_i) = \int x p_\theta(x)dx \\
\mu_2(\theta) &= E(X_i^2) = \int x^2 p_\theta(x)dx \\
&\vdots \\
\mu_k(\theta) &= E(X_i^k) = \int x^k p_\theta(x)dx
\end{aligned}
$$
解方程组 $m_j = \mu_j(\theta), j = 1, \dots, k$。其核心思想是用 $k$ 个样本矩去逼近 $k$ 个理论（总体）矩，从而解出 $k$ 个未知参数。

**例 1** ($N(\beta, \sigma^2)$)
设 $\theta = (\beta, \sigma^2)$。理论矩为 $\mu_1 = \beta$ 和 $\mu_2 = \sigma^2 + \beta^2$。
建立等式：
$$
\frac{1}{n} \sum_{i=1}^n X_i = \beta, \quad \frac{1}{n} \sum_{i=1}^n X_i^2 = \sigma^2 + \beta^2
$$
解得矩估计量：
$$
\hat{\beta} = \bar{X}_n, \quad \hat{\sigma}^2 = \frac{1}{n} \sum_{i=1}^n (X_i - \bar{X}_n)^2
$$

**例 2** ($\text{Binomial}(k, p)$，其中 $k, p$ 均未知)
由理论矩 $E(X) = kp$ 和 $E(X^2) = kp(1-p) + k^2 p^2$，可得：
$$
kp = \bar{X}_n, \quad kp(1-p) + k^2 p^2 = \frac{1}{n} \sum X_i^2
$$
解得：
$$
\hat{p} = \frac{\bar{X}_n}{\hat{k}}, \quad \hat{k} = \frac{\bar{X}_n^2}{\bar{X}_n - \frac{1}{n} \sum (X_i - \bar{X}_n)^2}
$$

矩估计因其计算简便在历史上非常流行。近年，它在诸如估计高斯混合模型等复杂分布中再次受到学术界的关注。

---

## 2. 极大似然估计 (Maximum Likelihood Estimation, MLE)

极大似然估计是参数估计中最流行的方法，原因之一是在特定条件下 MLE 具有最优性。

极大似然估计量 $\hat{\theta}$ 被定义为似然函数 $L(\theta)$ 的最大值点：
$$
L(\theta) = \prod_{i=1}^n p(X_i; \theta) \quad (\text{i.i.d. 情况})
$$
在实际操作中，最大化对数似然 $\ell(\theta) = \log L(\theta)$ 往往更方便。通常可以通过解似然方程得到：
$$
\frac{\partial \ell(\theta)}{\partial \theta_j} = 0, \quad j=1, \dots, k
$$

**例 3** (二项分布)
$L(p) = p^S (1-p)^{n-S}$，其中 $S = \sum X_i$。
对数似然为 $\ell(p) = S \log p + (n-S) \log(1-p)$。求导置零解得 $\hat{p} = \bar{X}_n$。

**例 4** (正态分布)
对于 $N(\mu, 1)$，$L(\mu) \propto e^{-\sum (X_i - \mu)^2/2} \propto e^{-n(\bar{X}_n - \mu)^2/2}$，解得 $\hat{\mu} = \bar{X}_n$。
对于 $N(\mu, \sigma^2)$，对数似然为：
$$
\ell(\mu, \sigma^2) = -n \log \sigma - \frac{1}{2\sigma^2} \sum_{i=1}^n (X_i - \mu)^2
$$
分别对 $\mu$ 和 $\sigma^2$ 求导并令其为 0，解得：
$$
\hat{\mu} = \frac{1}{n} \sum_{i=1}^n X_i, \quad \hat{\sigma}^2 = \frac{1}{n} \sum_{i=1}^n (X_i - \bar{X}_n)^2
$$

**例 5** ($\text{Uniform}(0, \theta)$)
似然函数为 $L(\theta) = \frac{1}{\theta^n} I(\theta \ge X_{(n)})$。为使 $L(\theta)$ 最大，$\theta$ 应尽可能小，但受限于 $\theta \ge X_{(n)}$。
因此 $\hat{\theta} = X_{(n)}$（即样本最大值）。
*注：该分布的矩估计量为 $2\bar{X}_n$，你可以思考一下这两个估计量的优劣对比。*

### 2.1 指数族分布的 MLE 与矩估计

在指数族分布中，对数似然是凹的，表达式如下：
$$
\ell(\theta; x_1, \dots, x_n) \propto \sum_{i=1}^s \theta_i \left( \sum_{j=1}^n T_i(x_j) \right) - nA(\theta)
$$
其$A(\theta)$是归一化系数，可以求出。对 $\theta$ 求导并利用 $A(\theta)$ 的性质，等价于解如下系统：
$$
E_{p(X;\theta)}[T_i(X)] = \frac{1}{n} \sum_{j=1}^n T_i(x_j), \quad i \in \{1, \dots, s\}
$$
这意味着 MLE 本质上是选择参数 $\theta$，使得充分统计量的**理论期望**等于其**样本均值**。
虽然通常没有闭式解而需要迭代算法（如梯度上升），但由于指数族的似然函数是凹的，这类计算通常是可处理的。此外，如果矩估计选取的正是对应的充分统计量，则**矩估计与 MLE 在指数族中是一致的**。

**轮廓似然 (Profile Likelihood)**：
设 $\theta = (\eta, \xi)$，其中 $\eta$ 为感兴趣的参数。定义 $\eta$ 的轮廓似然为：
$$
L(\eta) = \sup_{\xi} L(\eta, \xi)
$$
求解 $\eta$ 的 MLE 有两种等价方式：一是直接求解全局 MLE $\hat{\theta}=(\hat{\eta}, \hat{\xi})$，取其第一坐标；二是最大化轮廓似然。

### 2.2 不变性 (Equivariance)

MLE 具有不变性：若 $\eta = g(\theta)$，则 $\hat{\eta} = g(\hat{\theta})$。

*证明（可逆情况）*：
设 $\eta = g(\theta)$ 且 $g$ 可逆，即 $\theta = g^{-1}(\eta)$。定义 $L^*(\eta) = L(g^{-1}(\eta))$。
对于任意 $\eta$，有：
$$
L^*(\hat{\eta}) = L(\hat{\theta}) \ge L(\theta) = L^*(\eta)
$$
因此 $\hat{\eta} = g(\hat{\theta})$ 确实最大化了 $L^*(\eta)$。即使 $g$ 不可逆，基于轮廓似然的定义，这一结论依然成立。

**例 6** (二项分布)
MLE 为 $\hat{p} = \bar{X}_n$。若定义几率 (odds) 的对数为 $\psi = \log(p/(1-p))$，则其估计量直接为 $\hat{\psi} = \log(\hat{p}/(1-\hat{p}))$。
---

## 3. 贝叶斯估计 (Bayes Estimator)

要定义贝叶斯估计量，我们首先将参数 $\theta$ 视为一个随机变量。这一点需要很多讨论（我们将在后面讨论）。就目前而言，我们暂时将 $\theta$ 看作是随机的。我们从 $\theta$ 的一个先验分布 $p(\theta)$ 开始。注意：
$$
p(x_1, \dots, x_n | \theta) p(\theta) = p(x_1, \dots, x_n, \theta)
$$
现在通过贝叶斯定理计算后验分布：
$$
p(\theta | x_1, \dots, x_n) = \frac{p(x_1, \dots, x_n | \theta) p(\theta)}{p(x_1, \dots, x_n)}
$$
其中
$$
p(x_1, \dots, x_n) = \int p(x_1, \dots, x_n | \theta) p(\theta) d\theta
$$
这可以写成：
$$
p(\theta | x_1, \dots, x_n) \propto L(\theta)p(\theta) = \text{似然} \times \text{先验}
$$
现在我们从后验分布中计算一个点估计量。例如，后验均值：
$$
\hat{\theta} = E(\theta | x_1, \dots, x_n) = \int \theta p(\theta | x_1, \dots, x_n) d\theta = \frac{\int \theta p(x_1, \dots, x_n | \theta) p(\theta) d\theta}{\int p(x_1, \dots, x_n | \theta) p(\theta) d\theta}
$$

**例** (伯努利分布)
设 $X_1, \dots, X_n \sim \text{Bernoulli}(\theta)$。设先验为 $\theta \sim \text{Beta}(\alpha, \beta)$。因此
$$
p(\theta) = \frac{\Gamma(\alpha+\beta)}{\Gamma(\alpha)\Gamma(\beta)} \theta^{\alpha-1}(1-\theta)^{\beta-1}
$$
其中 Gamma 函数定义为：
$$
\Gamma(\alpha) = \int_0^\infty t^{\alpha-1}e^{-t}dt
$$
令 $Y = \sum_i X_i$。那么，后验分布为：
$$
\begin{aligned}
p(\theta | X) &\propto \theta^Y(1-\theta)^{n-Y} && (\text{似然}) \\
&\quad \times \theta^{\alpha-1}(1-\theta)^{\beta-1} && (\text{先验}) \\
&\propto \theta^{Y+\alpha-1}(1-\theta)^{n-Y+\beta-1}
\end{aligned}
$$
因此，后验分布 $\theta | X \sim \text{Beta}(Y+\alpha, n-Y+\beta)$。贝叶斯估计量（后验均值）为：
$$
\hat{\theta} = \frac{Y+\alpha}{(Y+\alpha) + (n-Y+\beta)} = \frac{Y+\alpha}{\alpha+\beta+n}
$$
这个估计量可以被看作是极大似然估计 (MLE) 与先验均值的加权平均：
$$
\hat{\theta} = (1-\lambda)\hat{\theta}_{\text{mle}} + \lambda\theta_{\text{prior}}
$$
其中，$\hat{\theta}_{\text{mle}} = Y/n$，先验均值 $\theta_{\text{prior}} = \frac{\alpha}{\alpha+\beta}$，权重 $\lambda = \frac{\alpha+\beta}{\alpha+\beta+n}$。

这是一个共轭先验的例子。
---

## 4. 均方误差 (Mean Squared Error, MSE)

现在我们讨论估计量的评估方法。均方误差 (MSE) 定义为：
$$
\text{MSE} = E_\theta[(\hat{\theta}-\theta)^2] = \int \dots \int (\hat{\theta}(x_1,\dots,x_n)-\theta)^2 p(x_1;\theta)\dots p(x_n;\theta)dx_1\dots dx_n
$$
估计量的**偏差 (Bias)** 定义为：
$$
B = E_\theta(\hat{\theta}) - \theta
$$
**方差 (Variance)** 定义为：
$$
V = \text{Var}_\theta(\hat{\theta})
$$

均方误差可以分解为偏差的平方与方差之和：
$$
\text{MSE} = B^2 + V
$$

*证明：* 令 $m = E_\theta(\hat{\theta})$。那么
$$
\begin{aligned}
\text{MSE} &= E_\theta[(\hat{\theta}-\theta)^2] \\
&= E_\theta[(\hat{\theta}-m+m-\theta)^2] \\
&= E_\theta[(\hat{\theta}-m)^2 + (m-\theta)^2 + 2(\hat{\theta}-m)(m-\theta)] \\
&= E_\theta[(\hat{\theta}-m)^2] + (m-\theta)^2 + 2(m-\theta)E_\theta[\hat{\theta}-m] \\
&= V + B^2
\end{aligned}
$$
其中 $E_\theta[\hat{\theta}-m] = E_\theta[\hat{\theta}] - m = m - m = 0$。

如果一个估计量的偏差为 0，则称其为**无偏估计量**。在这种情况下，均方误差就等于方差。在偏差和方差之间通常存在一种权衡关系：低偏差可能意味着高方差，反之亦然。

**例** 设 $X_1, \dots, X_n \sim N(\mu, \sigma^2)$。
我们知道样本均值 $\bar{X} = \frac{1}{n}\sum X_i$ 和（无偏）样本方差 $S^2 = \frac{1}{n-1}\sum (X_i - \bar{X})^2$ 都是无偏的，即：
$$
E(\bar{X}) = \mu, \quad E(S^2) = \sigma^2
$$
它们的均方误差（此时等于方差）分别为：
$$
\text{MSE}(\bar{X}) = E[(\bar{X} - \mu)^2] = \frac{\sigma^2}{n}
$$
$$
\text{MSE}(S^2) = E[(S^2 - \sigma^2)^2] = \frac{2\sigma^4}{n-1}
$$

*值得思考的是，当参数 $\theta$ 是多变量时（如上例中的 $(\mu, \sigma^2)$），我们应如何定义 MSE，以及相应的偏差-方差分解是什么形式。*
---

## 5. Fisher 信息和 Cramér-Rao 下界

### 5.1 Fisher 信息 (Fisher Information)

对数似然函数为：
$$
\ell(\theta) = \sum_{i=1}^n \log p(X_i; \theta)
$$
我们可以定义这个函数的梯度，称为**得分函数 (score function)**：
$$
s(\theta) = s(\theta; X_1, \dots, X_n) = \nabla_\theta \ell(\theta) = \sum_{i=1}^n \nabla_\theta \log p(X_i; \theta)
$$
这个梯度是一个 $d$ 维向量（其中 $d$ 是参数 $\theta$ 的维度）。**Fisher 信息矩阵**是得分函数的外积的期望，即：
$$
I(\theta) = E[s(\theta)s(\theta)^T]
$$
Fisher 信息矩阵是一个 $d \times d$ 的矩阵。让我们看几个例子：

**例** (伯努利分布)
假设 $X \sim \text{Ber}(p)$，其对数似然为：
$$
\ell(p) = X\log(p) + (1-X)\log(1-p)
$$
得分为：
$$
s(p) = \frac{X}{p} - \frac{1-X}{1-p} = \frac{X-p}{p(1-p)}
$$
我们可以计算出 Fisher 信息：
$$
I(p) = \frac{1}{p^2(1-p)^2} E[(X-p)^2] = \frac{p(1-p)}{p^2(1-p)^2} = \frac{1}{p(1-p)}
$$

**例** (正态分布)
假设 $X \sim N(\mu, \sigma^2)$ 其中 $\sigma$ 已知，其对数似然为：
$$
\ell(\mu) = -\frac{1}{2\sigma^2}(X-\mu)^2
$$
得分为：
$$
s(\mu) = \frac{X-\mu}{\sigma^2}
$$
Fisher 信息为：
$$
I(\mu) = \frac{E[(X-\mu)^2]}{\sigma^4} = \frac{\sigma^2}{\sigma^4} = \frac{1}{\sigma^2}
$$

一个我们将用到的重要性质是，得分函数的期望为零，即 $E_\theta[s(\theta)] = 0$。

*证明：*
$$
\begin{aligned}
E_\theta[s(\theta)] &= \int \dots \int \left( \sum_{i=1}^n \nabla_\theta \log p(x_i; \theta) \right) p(x_1, \dots, x_n; \theta) dx_1 \dots dx_n \\
&= \sum_{i=1}^n \int \nabla_\theta \log p(x_i; \theta) p(x_i; \theta) dx_i \quad (\text{利用 i.i.d. 性质}) \\
&= n \int \nabla_\theta \log p(x_1; \theta) p(x_1; \theta) dx_1 \\
&= n \int \frac{\nabla_\theta p(x_1; \theta)}{p(x_1; \theta)} p(x_1; \theta) dx_1 \\
&= n \nabla_\theta \int p(x_1; \theta) dx_1 \quad (\text{在适当正则条件下交换积分和微分}) \\
&= n \nabla_\theta (1) = 0
\end{aligned}
$$

这个性质的一个推论是，我们可以将 Fisher 信息矩阵解释为得分函数的协方差矩阵：
$$
I(\theta) = \text{Cov}(s(\theta)) = E[(s(\theta) - E[s(\theta)])(s(\theta) - E[s(\theta)])^T]
$$
你应该可以验证，对于 $n$ 个独立同分布的样本，总的 Fisher 信息是单个样本 Fisher 信息的 $n$ 倍：
$$
I_n(\theta) = n I_1(\theta)
$$
其中 $I_1(\theta)$ 是基于单个观测的 Fisher 信息。

Fisher 信息还有一个等价定义，它等于对数似然函数的海森矩阵（Hessian Matrix）期望的负值：
$$
I_1(\theta) = -E[\nabla_\theta^2 \log p(X;\theta)]
$$

从直观上看，Fisher 信息衡量了对数似然函数在真实参数 $\theta$ 点周围的“曲率”或“陡峭程度”。如果对数似然函数更陡峭（即 $I(\theta)$ 更“大”），那么参数 $\theta$ 就更容易被估计。

**例** (指数族)
对于指数族，我们知道对数似然为：
$$
\ell(\theta; X_1, \dots, X_n) = \sum_{i=1}^s \theta_i \left( \sum_{j=1}^n T_i(X_j) \right) - nA(\theta)
$$
其海森矩阵（二阶导）为：
$$
\nabla_\theta^2 \ell(\theta) = -n \nabla_\theta^2 A(\theta)
$$
因此，Fisher 信息矩阵是：
$$
I_n(\theta) = n \nabla_\theta^2 A(\theta) = n \cdot \text{Cov}(T(X))
$$
这说明，在指数族中，Fisher 信息矩阵是 $n$ 乘以对数配分函数 $A(\theta)$ 的海森矩阵，也等于充分统计量向量 $T(X)$ 的协方差矩阵的 $n$ 倍。

### 5.2 Cramér-Rao 下界 (Cramér-Rao Bound)

让我们再简单看一下伯努利分布的例子。我们观测到 $X_1, \dots, X_n \sim \text{Ber}(p)$，并使用 $\hat{p} = \frac{1}{n} \sum X_i$ 来估计 $p$。这个估计量是无偏的，其方差为 $\frac{p(1-p)}{n}$，这恰好是 Fisher 信息 $I_n(p) = \frac{n}{p(1-p)}$ 的倒数。这其实是一个相当普遍的现象。事实上，Cramér-Rao 下界告诉我们，这个估计量在某种意义上是不可改进的（最优的）。

**Cramér-Rao 下界 (单变量)**：假设 $X_1, \dots, X_n \sim p(X;\theta)$，且 $\hat{\theta}$ 是 $\theta$ 的一个无偏估计量。那么：
$$
\text{Var}(\hat{\theta}) \ge \frac{1}{I_n(\theta)} = \frac{1}{nI_1(\theta)}
$$

*证明：*
考虑协方差 $\text{cov}(\hat{\theta}, s(\theta))$。因为 $E[s(\theta)]=0$，我们有：
$$
\text{cov}(\hat{\theta}, s(\theta)) = E[(\hat{\theta} - \theta)s(\theta)] = E[\hat{\theta}s(\theta)]
$$
进一步计算：
$$
\begin{aligned}
E[\hat{\theta}s(\theta)] &= \int \hat{\theta}(x) \nabla_\theta \log p(x;\theta) p(x;\theta) dx \\
&= \int \hat{\theta}(x) \nabla_\theta p(x;\theta) dx \\
&= \nabla_\theta \int \hat{\theta}(x) p(x;\theta) dx \quad (\text{交换积分和微分}) \\
&= \nabla_\theta E[\hat{\theta}] = \nabla_\theta \theta \quad (\text{因为 } \hat{\theta} \text{ 无偏}) \\
&= 1
\end{aligned}
$$
由柯西-施瓦茨不等式，$(\text{cov}(U,V))^2 \le \text{Var}(U)\text{Var}(V)$，我们得到：
$$
1 = (\text{cov}(\hat{\theta}, s(\theta)))^2 \le \text{Var}(\hat{\theta}) \text{Var}(s(\theta))
$$
因为 $\text{Var}(s(\theta)) = E[s(\theta)^2] - (E[s(\theta)])^2 = E[s(\theta)^2] = I_n(\theta)$，所以：
$$
1 \le \text{Var}(\hat{\theta}) I_n(\theta) \implies \text{Var}(\hat{\theta}) \ge \frac{1}{I_n(\theta)}
$$

**多变量推广**：Cramér-Rao 下界可以类似地推广到多变量参数 $\theta$ 的情况。对于任意两个半正定矩阵 $A$ 和 $B$，记 $A \succeq B$ 表示 $A-B$ 是半正定的。多变量的 Cramér-Rao 下界是：
$$
\text{Var}(\hat{\theta}) \succeq I_n(\theta)^{-1} = \frac{1}{n}I_1(\theta)^{-1}
$$
其中 $\text{Var}(\hat{\theta})$ 是估计量向量 $\hat{\theta}$ 的协方差矩阵。

**结论**：在正态分布和伯努利分布模型中，极大似然估计量 (MLE) 的方差都达到了 Cramér-Rao 下界。因此，我们可以得出结论，在这些情况下，MLE 是**最优无偏估计量** (Best Unbiased Estimator)。
---

## 6. 超越无偏估计：决策理论 (Beyond unbiased estimators: Decision theory)

决策理论的核心思想是最小化我们的**期望损失 (expected loss)**。设 $X_1, \dots, X_n \sim p(X;\theta)$，其中 $\theta \in \Theta$。我们选择一个损失函数 $L(a, \theta)$，它衡量一个点 $a$ 离真实参数 $\theta$ 有多远。一些常见的损失函数包括：

1.  **平方损失 (Squared loss)**: $L(a, \theta) = (a-\theta)^2$
2.  **绝对损失 (Absolute loss)**: $L(a, \theta) = |a-\theta|$

当然，还存在许多其他的损失函数。例如，我们有时会考虑如下形式的损失：
$$
L(a, \theta) = \frac{(a-\theta)^2}{|\theta|+1}
$$
这个损失函数对于较小的 $\theta$ 值，其估计误差的惩罚会比对较大的 $\theta$ 值更重。类似地，我们也可以设计一个损失函数，对较大的 $\theta$ 值的误差惩罚更强。

另一个重点是，在某些情况下，我们关心的不是精确地估计参数本身，而是估计由参数决定的整个分布 $p(x;\theta)$。当我们在回归问题中关心预测，或者在密度估计问题中，情况就是如此。在这种情况下，我们可以用分布 $p(x;\theta)$ 和 $p(x;a)$ 之间的差异来定义损失。一个典型的例子是：

**Kullback-Leibler (KL) 散度损失**:
$$
L(a, \theta) = \text{KL}(p(x;\theta), p(x;a)) = \int p(x;\theta) \log \frac{p(x;\theta)}{p(x;a)} dx
$$

一旦我们确定了损失函数和一个估计量 $\hat{\theta}$，我们就可以通过其期望损失来评估这个估计量。这个期望损失被称为估计量的**风险 (risk)**。假设我们考虑一个估计量 $\hat{\theta} = \hat{\theta}(X_1, \dots, X_n)$，其风险定义为：
$$
R(\theta, \hat{\theta}) = E_\theta[L(\hat{\theta}, \theta)]
$$

理想情况下，我们希望找到一个估计量 $\hat{\theta}^*$ ，使得对于任何其他的估计量 $\hat{\theta}$，都满足：
$$
R(\theta, \hat{\theta}^*) \le R(\theta, \hat{\theta})
$$
对于所有的 $\theta$ 值都成立。然而，这样的“一致最优”估计量通常是不存在的。为什么呢？因为一个估计量可能对某些 $\theta$ 值表现很好，但对另一些 $\theta$ 值表现很差。因此，我们需要寻找其他方式来定义一个最优的估计量。
