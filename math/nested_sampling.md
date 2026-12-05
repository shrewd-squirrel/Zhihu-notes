---
zhihu-title: 一篇带你搞懂Nested Sampling嵌套采样
zhihu-topics: 采样
zhihu-link: https://zhuanlan.zhihu.com/p/2010411842028204345
zhihu-created-at: 2026-02-26 23:54
zhihu-updated-at: 2026-02-27 00:03
---
我最近对采样方法也有十足的兴趣，正好写一下。继我的第一篇[[rejection_sampling|接受采样]]，我打算写一下最近超级火的嵌套采样方法，并结合THEMC（全焓哈密顿蒙特卡罗）和贝叶斯优化提出一些适合的建模场景。当然我后面有空也会把大家后台私信我最关心的MCMC（马尔可夫链蒙特卡罗）和LMC（朗之万蒙特卡洛）也跟近一下，这几个非常明星的采样算法背后的原理也很有意思大家未必能讲明白。

# 嵌套采样 (Nested Sampling) 讲义

## 1. 核心思想
嵌套采样 (Nested Sampling) 由 John Skilling 提出，旨在通过将多维积分转化为对“先验体积”的一维积分，来高效估计贝叶斯证据 (Bayesian Evidence)。

与传统的 MCMC 不同，嵌套采样：
*   **同时获取证据值 $\mathcal{Z}$ 和后验分布**。
*   **天然支持并行化**。
*   **能灵活处理复杂、多峰分布**。
*   **具有明确的终止判据**。

## 2. 数学原理

### 贝叶斯框架
根据贝叶斯定理：
$$P(\Theta | D, M) = \frac{\mathcal{L}(\Theta) \pi(\Theta)}{\mathcal{Z}}$$
其中 $\mathcal{L}(\Theta)$ 为似然函数，$\pi(\Theta)$ 为先验。证据值 $\mathcal{Z}$ 是归一化常数，定义为：
$$\mathcal{Z} = \int \mathcal{L}(\Theta) \pi(\Theta) d\Theta$$

### 先验体积 (Prior Volume)
定义先验体积 $X(\lambda)$ 为似然值大于 $\lambda$ 的先验概率质量：
$$X(\lambda) = \int_{\mathcal{L}(\Theta) > \lambda} \pi(\Theta) d\Theta$$
随 $\lambda$ 增大，$X$ 从 1（整个先验空间）减少到 0。由此，证据值可以改写为一维积分：
$$\mathcal{Z} = \int_0^1 \mathcal{L}(X) dX$$

## 3. 基本算法流程
1.  **初始化**：从先验 $\pi(\Theta)$ 中抽取 $K$ 个“活性点” (Live Points)。
2.  **迭代**：在第 $i$ 次迭代中：
    *   找到活性点中似然值最低的点 $\mathcal{L}_i$（称为“死点”）。
    *   估计当前剩余的先验体积：$\ln X_i \approx -\frac{i}{K}$。
    *   从先验中抽取一个新点替换它，要求新点的似然 $\mathcal{L} > \mathcal{L}_i$。
3.  **终止**：当剩余体积对总证据值的贡献低于设定阈值时停止。

## 4. 统计估计

### 证据值估计
利用死点序列，通过数值积分（如梯形法则）近似 $\mathcal{Z}$：
$$\hat{\mathcal{Z}} = \sum_{i} \hat{w}_i, \quad \hat{w}_i = \mathcal{L}_i \Delta X_i$$

### 后验分布估计
利用死点的权重，可以“免费”获得后验样本：
$$p_i = \frac{\hat{w}_i}{\hat{\mathcal{Z}}}$$

### 终止准则
剩余证据值大致可以表示为：
$$\Delta \mathcal{Z}_{rem} \approx \mathcal{L}_{max} X_i$$
当 $\ln \frac{\mathcal{Z}_{current} + \Delta \mathcal{Z}_{rem}}{\mathcal{Z}_{current}} < \text{tol}$ 时，即可停止采样。

## 5. 典型集 (Typical Set) 与“拔河”效应
在贝叶斯推断中，对后验贡献最大的区域并非只有最高似然的点（众数），而是由以下两者的竞争决定的：
1.  **后验密度 $\mathcal{L}(\Theta)$**：在众数处最高。
2.  **微分体积 $dV$**：在高维空间中，远离众数的体积呈指数级增长。

这种“拔河”导致对积分贡献最大的区域是一个环绕众数的“壳层”，即**典型集**。嵌套采样通过权重 $w_i = \mathcal{L}_i \Delta X_i$ 自然地捕捉到了这种体积与密度的权衡。

## 6. 信息增益与收敛
从先验到后验的更新过程可以用 Kullback-Leibler (KL) 散度衡量：
$$H = \int P(\Theta) \ln \frac{P(\Theta)}{\pi(\Theta)} d\Theta$$
所需的总迭代步数大约正比于 $K \times H$。这意味着先验越宽（信息越少），达到收敛所需的步数就越多。

## 7. 动态嵌套采样 (Dynamic Nested Sampling)

动态嵌套采样 (Dynamic Nested Sampling, DNS) 旨在克服标准嵌套采样的主要限制：即在整个先验体积上固定分配活性点。
标准方法在证据值估计方面表现良好，但在后验估计效率上往往不如人意。DNS 通过允许在不同区域使用可变的活性点数量 $K_i$，实现了对后验的高效采样。

### 核心差异：可变活性点分配
*   **标准嵌套采样**：活性点数量 $K$ 固定。这意味着每一步的先验体积收缩率 $\Delta \ln X_i \approx 1/K$ 是恒定的，无论该区域是否重要。
*   **动态嵌套采样**：有效活性点数量 $K_i$ 随迭代变化。这允许算法：
    *   在后验重要性高的区域（典型集）**增加分辨率**（更多活性点）。
    *   在对后验或证据贡献小的区域**降低分辨率**（更少活性点）。

### 算法流程
DNS 通过在初始基线运行的基础上添加“批次” (batches) 样本来工作：
1.  **基线运行 (Baseline Run)**：使用固定的 $K_0$ 个活性点进行初始采样。
2.  **停止判断**：评估当前样本是否满足精度要求。
3.  **定义边界**：如果继续采样，确定需要补充样本的对数似然范围 $[L_{\text{low}}, L_{\text{high}})$。
4.  **批次采样**：在确定的范围内使用 $K_b$ 个活性点生成新的一批样本。
5.  **合并与更新**：将新批次样本与已有样本合并，并更新权重，返回步骤 2。

### 重要性权重 (Importance Weights)
新批次样本的分配由权重函数 $I_i(f_p)$ 决定，该函数平衡了后验估计和证据估计的需求（默认 $f_p=0.8$）：
$$I_i(f_p) = f_p I_i^p + (1 - f_p) I_i^Z$$
其中：
*   **后验重要性** $I_i^p = \hat{p}_i$：正比于样本对后验的贡献。
*   **证据重要性** $I_i^Z = \frac{1}{N} \left(1 - \frac{\hat{Z}_i}{\hat{Z}_{\text{upper}}}\right)$：正比于该点内部未探索的证据量。

### 活性点分配范围 (Allocation Ranges)
新样本的分配范围由满足以下条件的最小和最大（有效）迭代次数 $i_{min}, i_{max}$ 确定：
$$I_i(f_p) \geq f_{\max} \times \max_j (I_j(f_p))$$
其中 $f_{max}$ 是用户定义的阈值（默认 0.8）。这确保了新样本集中在权重最大的区域。

### 停止函数 (Stopping Functions)
停止函数 $S$ 决定何时终止采样，默认定义为：
$$S(f_p, s_p, s_Z, n) \equiv f_p \times \frac{S_p(n)}{s_p} + (1 - f_p) \times \frac{S_Z(n)}{s_Z} < 1$$
其中 $S_p$ 和 $S_Z$ 分别是后验和证据的停止度量，$s_p, s_Z$ 是设定的误差阈值。

### 样本量判据 (How many samples are enough?)
算法通过模拟 $n$ 次实现（realizations）来量化当前的采样误差，从而判断样本量是否充足。这涉及到对证据值和后验分布两种不同目标的评估：

1.  **证据停止度量 ($S_Z$)：基于证据值的不确定性**
    该指标衡量的是对数证据值 $\ln \mathcal{Z}$ 的估计误差。通过从当前样本集中重采样（resampling）生成 $n$ 个模拟实现的对数证据值 $\{\ln \hat{Z}_1', \dots, \ln \hat{Z}_n'\}$，计算其标准差：
    $$S_Z(n) = \sigma(\{ \ln \hat{Z}_1', \dots, \ln \hat{Z}_n' \})$$
    如果 $S_Z$ 小于设定的阈值 $s_Z$（通常为 0.1），则认为证据值的估计已经足够精确。

2.  **后验停止度量 ($S_p$)：基于后验分布的质量**
    该指标衡量后验分布估计的稳定性或有效性。目前 `dynesty` 提供了两种主要的计算方式：

    *   **基于有效样本数 ($N_{eff}$)**（默认推荐）：
        直接比较当前的有效样本数 $N_{effective}$ 与用户设定的目标值 $N_{target}$。有效样本数反映了加权样本中包含的等效独立样本数量，计算公式为 $N_{eff} = \exp(-\sum p_i \ln p_i)$（即指数熵）。停止指标定义为：
        $$S_p = \frac{N_{target}}{N_{effective}}$$
        当 $S_p < 1$（即 $N_{effective} > N_{target}$）时，认为后验采样已满足要求。

    *   **基于 KL 散度 ($S_p(n)$)**（经典方法）：
        该方法衡量后验近似的稳定性。由于真实后验 $P$ 未知，我们计算当前最佳估计 $\hat{P}$ 与重采样模拟出的实现 $\hat{P}'$ 之间的 KL 散度 $H(\hat{P}' | \hat{P})$：
        $$H(\hat{P}' | \hat{P}) = \sum_i \hat{p}_i' (\ln \hat{p}_i' - \ln \hat{p}_i)$$
        停止指标定义为这些 KL 散度值的“部分误差”（标准差除以均值）：
        $$S_p(n) = \frac{\sigma(\{ H_1, \dots, H_n \})}{E(\{ H_1, \dots, H_n \})}$$
        较小的 $S_p(n)$ 意味着后验估计在统计上已经趋于稳定，不再随更多采样发生剧烈波动。


