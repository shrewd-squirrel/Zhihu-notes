---
zhihu-title: 接受拒绝采样算法
zhihu-topics: 蒙特卡洛方法
zhihu-link: https://zhuanlan.zhihu.com/p/2007354658985890441
zhihu-updated-at: 2026-02-17 23:31
---
对于分布密度函数 $p(x)$ 难以直接采样的情况，我们引入一个易于采样的辅助分布（比较函数）$f(x)$，通过随机筛选机制来修正样本偏差。

#### **1. 算法流程**

设定目标分布为 $p(x)$。首先构造一个**比较函数 (Comparison Function)** $f(x)$，使其满足**包络性**（即 $\forall x, f(x) \ge p(x)$）和**可积性**（$\int f(x)dx = Z < \infty$）。

采样步骤如下：

1. **生成建议样本**：从正比于 $f(x)$ 的分布中生成一个候选样本 $X$。通常利用逆变换法实现：
    
    $$X = F^{-1}(Z \cdot W), \quad W \sim \mathcal{U}[0, 1]$$
    
    其中 $F(x) = \int_{-\infty}^x f(t)dt$ 为累积函数。
    
2. **生成判别变量**：在 $X$ 处的包络线下方生成均匀分布的纵坐标 $Y$：
    
    $$Y \sim \mathcal{U}[0, f(X)]$$
    
3. **判别准则**：
    
    - 若 $Y \le p(X)$（点 $(X, Y)$ 位于目标曲线下方），则**接受** $X$。
        
    - 否则，**拒绝**该样本，返回第 1 步重试。
        

> **注**：对于定义在有限区间 $[a, b]$ 且有上界 $M$ 的特例（Algorithm 5），比较函数可简化为常数 $f(x) = M$。此时建议分布即为均匀分布 $X \sim \mathcal{U}[a, b]$，判别变量为 $Y \sim \mathcal{U}[0, M]$。

#### **2. 有效性证明**

我们需要证明：被接受的样本 $X$ 服从目标分布 $p(x)$。

记事件 $A$ 为“样本被接受”，即 $A = \{ Y \le p(X) \}$。我们的目标是推导在条件 $A$ 下，$X$ 的边缘分布密度。

首先，计算接受事件 $A$ 发生的总概率（即算法效率）：

$$P(A) = \int_{-\infty}^{\infty} P(Y \le p(x) \mid X=x) \cdot \frac{f(x)}{Z} dx$$

由于 $Y$ 在 $[0, f(x)]$ 上均匀分布，故条件概率 $P(Y \le p(x) \mid X=x) = \frac{p(x)}{f(x)}$。代入上式得：

$$P(A) = \int_{-\infty}^{\infty} \frac{p(x)}{f(x)} \cdot \frac{f(x)}{Z} dx = \frac{1}{Z} \int_{-\infty}^{\infty} p(x) dx = \frac{1}{Z}$$

接着，计算联合概率 $P(X \le x, A)$：

$$\begin{aligned} P(X \le x, A) &= \int_{-\infty}^{x} P(Y \le p(t) \mid X=t) \cdot \frac{f(t)}{Z} dt \\ &= \int_{-\infty}^{x} \frac{p(t)}{f(t)} \cdot \frac{f(t)}{Z} dt \\ &= \frac{1}{Z} \int_{-\infty}^{x} p(t) dt \end{aligned}$$

最后，利用贝叶斯公式求得条件累积分布函数：

$$P(X \le x \mid A) = \frac{P(X \le x, A)}{P(A)} = \frac{\frac{1}{Z} \int_{-\infty}^{x} p(t) dt}{\frac{1}{Z}} = \int_{-\infty}^{x} p(t) dt$$

该式表明，筛选后的样本 $X$ 的累积分布函数正是 $P(x)$，即其概率密度为 $p(x)$。证毕。