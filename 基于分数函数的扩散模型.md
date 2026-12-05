---
zhihu-title: 基于分数函数的扩散模型
zhihu-topics: 机器学习, 生成模型
zhihu-link: https://zhuanlan.zhihu.com/p/your-link-here
zhihu-created-at: 2026-03-01 00:01
---

# 生成式建模新范式：通过估计数据分布的梯度

## 引言

现有的生成式建模技术，根据其表示概率分布的方式，大致可分为两大类：

1.  **基于似然的模型 (Likelihood-based models)**：这类模型通过（近似）最大化似然函数来直接学习分布的概率密度函数（或质量函数）。常见的例子包括自回归模型、归一化流 (Normalizing Flows)、变分自编码器 (VAEs) 和能量模型 (EBMs)。
2.  **隐式生成模型 (Implicit generative models)**：这类模型的概率分布由其采样过程隐式地定义，最典型的例子就是生成对抗网络 (GANs)。

这两类方法都有其局限性。基于似然的模型为了保证归一化常数（或其梯度）的易解性，往往需要对模型架构施加较强的约束，或者使用代理目标函数。而隐式模型（尤其是 GANs）则常常面临训练不稳定和模式坍塌 (mode collapse) 的问题。

本文介绍一种不同的思路：直接对**对数概率密度函数的梯度**进行建模。这个梯度向量场，即 $\nabla_x \log p(x)$，通常被称为 **(Stein) 分数函数 (score function)**。基于分数的模型 (Score-based models) 无需处理难以计算的归一化常数，并且可以通过一种名为**分数匹配 (score matching)** 的技术进行高效训练。

## 分数函数、基于分数的模型与分数匹配

对于一个给定的数据分布 $p(x)$，其**分数函数**被定义为 $\nabla_x \log p(x)$。一个**基于分数的模型**，我们记作 $s_\theta(x)$，其训练目标就是去逼近这个真实的分数函数，即 $s_\theta(x) \approx \nabla_x \log p(x)$。

这种方法的一个关键优势在于，分数的定义与概率密度函数中的归一化常数无关。例如，对于一个能量模型 $p(x) = \frac{\tilde{p}(x)}{Z}$（其中 $Z = \int \tilde{p}(x) dx$），其对数似然的梯度为：
$$
\nabla_x \log p(x) = \nabla_x (\log \tilde{p}(x) - \log Z) = \nabla_x \log \tilde{p}(x)
$$
由于归一化常数 $Z$ 被消除，我们可以用一个神经网络来灵活地建模 $\nabla_x \log \tilde{p}(x)$，而无需担心 $Z$ 的计算问题。

训练这类模型的目标是最小化模型分数 $s_\theta(x)$ 与真实分数 $\nabla_x \log p(x)$ 之间的 L2 距离，即最小化 **Fisher 散度**：
$$
\mathbb{E}_{p(x)}[\| s_\theta(x) - \nabla_x \log p(x) \|_2^2]
$$
虽然这个目标函数本身还依赖于未知的 $\nabla_x \log p(x)$，但可以通过**分数匹配**技术（如去噪分数匹配或切片分数匹配）转化为一个易于处理的目标，从而直接在数据上进行训练。

## 通过朗之万动力学 (Langevin Dynamics) 进行采样

一旦我们训练好了一个分数模型 $s_\theta(x)$，就可以利用它来指导采样过程。一种经典的算法是**朗之万动力学**，它通过一个迭代过程从分布中生成样本：
$$
\mathbf{x}_{i+1} \leftarrow \mathbf{x}_i + \epsilon s_\theta(\mathbf{x}_i) + \sqrt{2\epsilon} \mathbf{z}_i
$$
其中，$\mathbf{z}_i \sim \mathcal{N}(0, I)$ 是标准高斯噪声，$\epsilon$ 是一个很小的步长。这个更新规则直观上可以理解为：在当前点 $\mathbf{x}_i$ 处，沿着分数（即概率密度上升最快的方向）走一小步，同时加入一些随机噪声以探索整个分布空间。

理论上，当步长 $\epsilon \to 0$，迭代次数 $K \to \infty$ 时，$\mathbf{x}_K$ 的分布会收敛到真实的数据分布 $p(x)$。

## 核心挑战与解决方案：多尺度噪声扰动

**挑战**：在数据密度低的区域，由于缺乏训练样本，分数模型的估计通常非常不准确。这会导致朗之万动力学采样过程不稳定或效果不佳。如果采样器进入一个模型从未见过数据的区域，错误的分数估计可能会使其“迷路”，无法返回到高密度区域。

**解决方案**：对原始数据施加不同强度的噪声扰动。我们不再只对单一的数据分布 $p(\mathbf{x})$ 建模，而是对一个被噪声扰动过的分布族进行建模。具体来说，我们选择一个正态噪声的尺度序列，$\sigma_1 < \sigma_2 < \dots < \sigma_L$。对于每个 $\sigma_i$，我们定义一个扰动后的数据分布：
$$
p_{\sigma_i}(\mathbf{x}) := \int p_{data}(\mathbf{y}) \mathcal{N}(\mathbf{x} | \mathbf{y}, \sigma_i^2 I) d\mathbf{y}
$$
这本质上是原始数据分布与一个高斯核的卷积。

-   当噪声强度 $\sigma_i$ 很大时，数据点被“推开”，有效填补了低密度区域，使得模型能在这些区域学到更可靠的分数。
-   当噪声强度 $\sigma_i$ 很小时，扰动后的数据接近原始数据，模型可以学习到数据的精细结构。

基于这个思想，我们训练一个**噪声条件分数网络 (Noise Conditional Score Network, NCSN)**，记为 $s_\theta(\mathbf{x}, \sigma)$。该网络同时将数据点 $\mathbf{x}$ 和噪声水平 $\sigma$ 作为输入，其目标是估计对应噪声水平下的分数 $\nabla_\mathbf{x} \log p_\sigma(\mathbf{x})$。

**加权目标函数**
为了让模型在所有噪声尺度上都能表现良好，我们使用一个加权的目标函数，它是所有噪声尺度下分数匹配损失的总和：
$$
\mathcal{L}(\theta; \{\sigma_i\}_{i=1}^L) = \frac{1}{L}\sum_{i=1}^L \lambda(\sigma_i) \mathbb{E}_{p_{data}(\mathbf{x})} \mathbb{E}_{\tilde{\mathbf{x}} \sim \mathcal{N}(\mathbf{x}, \sigma_i^2 I)} \left[ \| s_\theta(\tilde{\mathbf{x}}, \sigma_i) - \nabla_{\tilde{\mathbf{x}}} \log p_{\sigma_i}(\tilde{\mathbf{x}}) \|_2^2 \right]
$$
这里的 $\lambda(\sigma_i)$ 是一个与噪声尺度相关的权重。一个关键的洞见是，为了让模型对不同尺度的分数估计给予同等的重视，我们通常选择 $\lambda(\sigma_i) = \sigma_i^2$。这个选择可以被证明是近似于让模型在每个噪声尺度上执行去噪分数匹配，即从扰动后的样本 $\tilde{\mathbf{x}}$ 中恢复出原始样本 $\mathbf{x}$。通过这种加权方式，可以有效平衡不同噪声尺度下的学习难度，防止模型过于关注噪声小（细节多）或噪声大（结构简单）的特定尺度。

**退火朗之万动力学 (Annealed Langevin Dynamics) 详解**
相应的采样过程也必须适应多尺度分数的设定，这就是**退火朗之万动力学**。这个算法的精髓在于“退火”思想：

1.  **从高噪声开始**：采样过程从最大的噪声尺度 $\sigma_L$ 开始。此时的扰动分布 $p_{\sigma_L}$ 非常平滑，几乎抹平了原始数据分布的所有复杂细节，其分数场也相对简单。在这个平滑的“能量景观”上运行朗之万动力学，可以让采样点快速收敛到数据的宏观结构区域，而不会陷入无关紧要的局部模式中。

2.  **逐步降低噪声**：在 $\sigma_L$ 尺度下运行若干步后，将当前得到的样本作为下一阶段的初始点，切换到次大的噪声尺度 $\sigma_{L-1}$ 继续运行朗之万动力学。随着噪声尺度 $\sigma_i$ 的逐步降低，扰动分布 $p_{\sigma_i}$ 越来越接近真实的 $p_{data}$，其分数场也越来越精细。

3.  **精化样本细节**：最后，在最小的噪声尺度 $\sigma_1$ 下运行朗之万动力学，此时模型利用的是最接近真实数据分数场的估计，从而对样本进行最终的精化，雕琢出高质量的细节。

这个从粗到精的过程，确保了样本首先探索全局结构（高噪声水平），然后逐步关注局部细节（低噪声水平），从而显著提升了生成样本的质量和稳定性。

**算法伪代码**

1.  从一个固定的先验分布（如均匀分布）中初始化 $\mathbf{x}_0$。
2.  **For** $i = L, L-1, \dots, 1$ **do**:
3.      选择一个步长 $\alpha_i > 0$。（通常使 $\alpha_i / \sigma_i^2$ 保持一个小的常数）
4.      **For** $t = 1, \dots, T$ **do**:
5.          从 $\mathcal{N}(0, I)$ 中抽取噪声 $\mathbf{z}_t$。
6.          使用当前噪声尺度 $\sigma_i$ 对应的分数模型进行更新：
            $$
            \mathbf{x}_t \leftarrow \mathbf{x}_{t-1} + \frac{\alpha_i}{2} s_\theta(\mathbf{x}_{t-1}, \sigma_i) + \sqrt{\alpha_i} \mathbf{z}_t
            $$
7.      $\mathbf{x}_0 \leftarrow \mathbf{x}_T$ (将当前阶段的最终样本作为下一阶段的起点)
8.  **Return** $\mathbf{x}_0$

## 随机微分方程 (SDEs) 的视角

将离散的噪声尺度推广到连续的无限尺度，数据的扰动过程就可以被描述为一个连续时间的随机过程，这个过程由一个**随机微分方程 (Stochastic Differential Equation, SDE)** 定义：
$$
d\mathbf{x} = \mathbf{f}(\mathbf{x}, t)dt + g(t)d\mathbf{w}
$$
其中，$\mathbf{w}$ 是一个标准的维纳过程（布朗运动），$\mathbf{f}(\mathbf{x}, t)$ 是漂移系数， $g(t)$ 是扩散系数。这个方程描述了数据样本 $\mathbf{x}(0)$ 如何随着时间 $t$ 的演化逐渐变为纯噪声 $\mathbf{x}(T)$。

神奇的是，这个“加噪”过程的**逆过程**也存在，并且同样由一个 SDE 描述：
$$
d\mathbf{x} = [\mathbf{f}(\mathbf{x}, t) - g^2(t)\nabla_x\log p_t(\mathbf{x})]dt + g(t)d\bar{\mathbf{w}}
$$
其中 $d\bar{\mathbf{w}}$ 是一个时间倒流的维纳过程。这个逆向 SDE 的关键在于它依赖于随时间变化的数据分布的对数梯度，即**时变分数函数** $\nabla_x\log p_t(\mathbf{x})$。

通过训练一个时变分数模型 $s_\theta(\mathbf{x}, t)$ 来逼近 $\nabla_x\log p_t(\mathbf{x})$，我们就可以从一个简单的先验分布（如高斯分布）$\mathbf{x}(T)$ 开始，通过数值求解这个逆向 SDE，最终在 $t=0$ 时刻生成一个服从数据分布的样本 $\mathbf{x}(0)$。

## 概率流常微分方程 (Probability Flow ODE)

每个 SDE 都对应一个**常微分方程 (Ordinary Differential Equation, ODE)**，它被称为**概率流 (Probability Flow) ODE**。这个 ODE 描述了在相同边缘概率分布 $p_t(\mathbf{x})$ 下，样本轨迹的确定性演化路径：
$$
d\mathbf{x} = [\mathbf{f}(\mathbf{x}, t) - \frac{1}{2}g^2(t)\nabla_x\log p_t(\mathbf{x})]dt
$$
与 SDE 相比，这个 ODE 的演化路径是确定性的，不含随机项。这为我们带来了几大好处：

1.  **精确的对数似然计算**：可以通过变量变换公式，将数据点到先验噪声的确定性路径进行积分，从而计算出原始数据点的精确对数似然值。
2.  **确定性采样**：提供了一种完全确定性的生成方式，消除了采样过程中的随机性。
3.  **可控生成与逆问题求解**：由于存在从数据到隐空间的唯一映射，使得解决各类逆问题（如图像修复、上色、医学图像重建等）变得非常方便。

## 与扩散模型的联系

基于分数的模型与**去噪扩散概率模型 (Denoising Diffusion Probabilistic Models, DDPMs)** 实际上是同一类模型的两种不同视角。DDPMs 通常从变分推断和证据下界 (ELBO) 的角度出发，而基于分数的模型则从分数匹配和随机微分方程的角度出发。SDE 和 ODE 的框架将两者统一了起来，揭示了它们内在的深刻联系。

## 总结

基于分数的生成模型是一个强大且灵活的框架。它不仅能生成高质量的样本（在许多基准上超越了 GANs），还能实现精确的似然计算和强大的可控生成能力。尽管在采样速度等方面仍存在挑战，但这个领域的研究正在飞速发展，预示着生成式 AI 的又一个新浪潮。
