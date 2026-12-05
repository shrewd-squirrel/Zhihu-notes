---
zhihu-title: 丘成桐大学生数学竞赛应用方向考试内容说明（最新版2026）
zhihu-topics: 丘赛
zhihu-link: https://zhuanlan.zhihu.com/p/2014783850874688604
zhihu-created-at: 2026-03-10 11:34
---

## 一、分析与微分方程 (Analysis and Differential Equations)

### 1. 实分析 (Real Analysis)
- 积分收敛定理，Borel测度，Riesz表示定理
- $L^p$空间，$L^p$空间的对偶，Jensen不等式
- Lebesgue微分定理，Fubini定理，Hilbert空间
- 有界变差复测度，Radon-Nikodym定理
- Hahn-Banach定理，开映射定理，一致有界性原理，闭图像定理
- 紧算子的基本性质，Riesz-Fredholm理论，紧算子的谱
- Fourier级数，Fourier变换，卷积
> **参考书目：**
> - Rudin: *Real and Complex Analysis*
> - Stein and Shakarchi: *Real analysis*
> - Stein and Shakarchi: *Fourier Analysis*

### 2. 复分析 (Complex Analysis)
- 全纯函数与亚纯函数
- 共形映射，分式线性变换，Schwarz引理
- 复积分：Cauchy定理，Cauchy积分公式，留数
- 调和函数：平均值性质，反射原理，Dirichlet问题
- 级数与乘积展开：Laurent级数，部分分式展开，典范乘积
- 特殊函数：Gamma函数，Zeta函数，椭圆函数
- Riemann曲面基础
- Riemann映射定理，Picard定理
> **参考书目：**
> - Ahlfors: *Complex Analysis (3rd edition)*

### 3. 微分方程 (Differential Equations)
- 常微分方程(ODE)解的存在唯一性定理；简单方程的显式解；有限区间上的自伴随边值问题；临界点，相空间，稳定性分析
- 一阶偏微分方程(PDE)，线性与拟线性偏微分方程
- 相平面分析，Burgers方程，Hamilton-Jacobi方程
- 位势方程：Green函数与Dirichlet问题解的存在性，调和函数，极大值原理及其应用，Neumann问题解的存在性
- 热传导方程，Dirichlet问题，基本解
- 波动方程：初值条件与边界条件，适定性，Sturm-Liouville特征值问题，能量泛函方法，解的唯一性与稳定性
- 广义函数(Distributions)，Sobolev嵌入定理
> **参考书目：**
> - V. I. Arnold: *Mathematical Methods of Classical Mechanics*
> - Craig Evans: *Partial Differential Equations*

---

## 二、计算与应用数学 (Computational and Applied Mathematics)

### 1. 插值与逼近 (Interpolation and approximation)
- 三角插值与逼近，快速Fourier变换(FFT)；有理函数逼近；多项式与样条插值及逼近；最小二乘逼近。

### 2. 非线性方程求解 (Nonlinear equation solvers)
- 标量方程及方程组迭代法（二分法、Newton法、拟Newton法及不动点法）的收敛性，多项式求根。

### 3. 线性系统与特征值问题 (Linear systems and eigenvalue problems)
- 线性系统与特征值问题的经典及现代迭代法，条件数与奇异值分解(SVD)，大型稀疏线性方程组的迭代法。

### 4. 常微分方程数值解 (Numerical solutions of ordinary differential equations)
- 单步法与多步法，稳定性、精度与收敛性；绝对稳定性，长时间行为；刚性ODE的数值方法。

### 5. 偏微分方程数值解 (Numerical solutions of partial differential equations)
- 有限差分法，有限元法与谱方法：稳定性、精度与收敛性，Lax等价定理。

### 6. 数学建模、仿真与应用分析 (Mathematical modeling, simulation, and applied analysis)
- 标度行为与渐近分析，驻相法分析，边界层分析，数学模型的定性与定量分析，Monte-Carlo方法。

### 7. 线性与非线性规划 (Linear and nonlinear programming)
- 单纯形法，内点法，罚函数法，Newton法，同伦方法与不动点方法，动态规划。

> **参考书目：**
> [1] C. M. Bender and S. A. Orszag, *Advanced Mathematical Methods for Scientists and Engineers*, 1999.
> [2] C. de Boor and S.D. Conte, *Elementary Numerical Analysis, an algorithmic approach*, McGraw-Hill, 2000.
> [3] G.H. Golub and C.F. van Loan, *Matrix Computations, third edition*, Johns Hopkins University Press, 1996.
> [4] E. Hairer, P. Syvert and G. Wanner, *Solving Ordinary Differential Equations*, Springer, 1993.
> [5] B. Gustafsson, H.-O. Kreiss and J. Oliger, *Time Dependent Problems and Difference Methods*, John Wiley Sons, 1995.
> [6] J. Keener, *Principles of Applied Mathematics*, Addison-Wesley, 1988.
> [7] Lloyd N. Trefethen and David Bau, *Numerical linear algebra*, SIAM, 1997.
> [8] Susanne Brenner and Ridgway Scott, *The Mathematical Theory of Finite Element Methods*, Springer, 2010.
> [9] F.Y.M. Wan, *Introduction to Calculus of Variations and Its Applications*, Chapman & Hall, 1995.

---

## 三、概率与统计 (Probability and Statistics)

### 1. 概率论 (Probability)
- 随机变量，期望，独立性
- 方差与协方差，相关性，矩
- 各类分布函数
- 多元分布
- 特征函数，母函数(生成函数)
- 随机变量的各类收敛性
- Bayes公式，条件概率
- 给定$\sigma$-代数的条件期望
- 大数定律
- 中心极限定理
- 鞅 (Martingales)
- Markov链
- Poisson过程的基本性质
- Brown运动的基本性质
> **参考书目：**
> - Rick Durrett: *Probability: Theory and Examples*, Cambridge University Press, 2010
> - Kai-Lai Chung: *A Course in Probability Theory*, New York, 1968.

### 2. 统计学 (Statistics)
- **分布理论与基础统计量**：连续分布族（正态、卡方、t、F、伽马、贝塔）；离散分布族（多项分布、泊松、负二项分布）；基础统计量（样本均值、方差、中位数、分位数）。
- **假设检验**：Neyman-Pearson范式，原假设与备择假设，简单与复合假设，第一类与第二类错误，功效(power)，最大功效检验，似然比检验，Neyman-Pearson定理，广义似然比检验。
- **参数估计**：参数估计，矩估计法，极大似然估计，估计量的评价标准，Fisher信息量及其应用，置信区间。
- **贝叶斯统计**：先验、后验、共轭先验、贝叶斯估计量。
- **大样本性质**：相合性(一致性)，渐近正态性，似然比统计量的卡方逼近。
> **参考书目：**
> - Casella, G. and Berger, R.L. (2002). *Statistical Inference (2nd Ed.)* Duxbury Press.
> - 茆诗松，程依明，濮晓龙，《概率论与数理统计教程（第二版）》，高等教育出版社，2008.
> - 陈家鼎，孙山泽，李东风，刘力平，《数理统计学讲义》，高等教育出版社，2006.
> - 郑明，陈子毅，汪嘉冈，《数理统计讲义》，复旦大学出版社，2006.
> - 陈希孺，倪国熙，《数理统计学教程》，中国科学技术大学出版社，2009.

---

## 四、数学物理 (Mathematical Physics)

### 1. 经典力学 (Classical mechanics)
- **拉格朗日形式**：最小作用量原理，Euler-Lagrange方程，Noether定理，开普勒问题，刚体
- **哈密顿形式**：Hamilton方程，Poisson括号，Liouville定理，正则变换，Hamilton-Jacobi理论
> **参考书目：**
> - Landau and Lifshitz, *Mechanics*
> - Goldestine, *Classical Mechanics*

### 2. 电动力学 (Electrodynamics)
- **静电学与静磁学**：场、电势、电荷、物质中的电磁场
- **电动力学**：库仑定律、洛伦兹力定律、欧姆定律、法拉第定律、高斯定律、麦克斯韦方程组、守恒定律、电磁波、辐射
- **基本方法**：镜像法、分离变量法、多极展开
> **参考书目：**
> - Grifiths, *Introduction to electrodynamics*

### 3. 热力学与统计物理 (Thermodynamics and statistical physics)
- 热力学基本原理、热力学势与过程、相平衡与相变、配分函数、熵
- 概率论、微正则系综、正则系综与巨正则系综
- Boltzmann、Bose与Fermi统计分布
- **示例**：理想气体模型、顺磁体、理想量子气体、简并费米系统；光子与声子；玻色-爱因斯坦凝聚(Bose-Einstein condensation)
> **参考书目：**
> - Mehran Kardar, *Statistical physics of particles*

### 4. 量子力学 (Quantum mechanics)
- **基本概念**：Hilbert空间、态、可观测量、波函数、薛定谔方程、薛定谔与海森堡绘景、正则量子化、密度矩阵
- **示例**：谐振子、氢原子模型、势阱问题
- **对称性**：角动量、自旋、全同粒子与原子结构
- 微扰理论、散射、近似方法
> **参考书目：**
> - J.J. Sakurai, *Modern quantum mechanics*

### 5. 广义相对论 (General relativity)
- **微分几何**：度规、向量、张量、微分形式、流形、联络、曲率、测地线、标架(tetrads)、李导数、等距与Killing向量
- **引力**：等效原理、Einstein方程、Hilbert-Einstein作用量
- **精确解**：Minkowski、de Sitter、anti-de Sitter时空与黑洞解
- 因果结构
> **参考书目：**
> - Sean Carroll: *Spacetime and Geometry: An Introduction to General Relativity*
> - Robert M. Wald: *General relativity*

### 6. 量子场论 (Quantum field theory)
- **经典场论**：拉格朗日与哈密顿形式、Noether定理
- **量子化**：正则量子化与路径积分
- **费米子**：Poincare群的表示、Dirac方程
- **S矩阵**：LSZ约化、Feynman传播子、Feynman规则、正规乘积、Wick定理、光学定理、定域性
- **重整化**：正则化与截断、反项(counter terms)、重整化群
> **参考书目：**
> - Michael E. Peskin and Daniel V. Schroeder: *An Introduction To Quantum Field Theory*
> - S. Weinberg: *The quantum theory of fields, Vol 1, 2*
