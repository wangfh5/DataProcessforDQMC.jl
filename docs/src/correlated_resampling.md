# 相关重抽样、Δ 方法与冻结精度 GLS

`src/resampling.jl` 提供 window-joint bootstrap（见 BSAHelper 的 `WindowJoint`）背后的三类统计工具，与具体的坍塌拟合无关。

## 相关高斯重抽样

每个数据点的 primitive 向量（例如 $S(0)$、$S(\delta k)$ 等）带有 jackknife 协方差。`CorrelatedGaussian(mean, cov)` 描述一个点，`draw_correlated(rng, ds)` 对整张表的每个点各抽一次：

```julia
table = [CorrelatedGaussian(m, C) for (m, C) in zip(means, covs)]
draw  = draw_correlated(rng, table)          # Vector{Vector{Float64}}，按点顺序
```

`covariance_factor(C)` 用特征分解给出 $A A^\top = C$，在 bin 数少、$C$ 秩亏时也成立。

## Δ 方法误差传播

由 primitive $p$ 推导出的量 $f(p)$、$g(p)$ 的协方差 $\nabla f^\top C\, \nabla g$：

```julia
delta_covariance(f, g, p, C)     # 协方差
delta_covariance(f, p, C)        # 方差
delta_gradient(f, p, C)          # 中心差分梯度，第 j 个分量步长 = rel_step·√C[j,j]
```

## 冻结精度矩阵的线性 GLS

`gls_line(x, y, W)` 以闭式解拟合 $y = a + b x$（$W$ 为精度矩阵）。`gls_line_bootstrap(x, samples)` 用 replicate × 观测量 的样本估计协方差、求逆一次后冻结，对均值（plug-in）和每个 replicate 都用同一个 $W$ 拟合；截距的 replicate 分布即外推值的 bootstrap 分布。典型用法是对 window-joint bootstrap 的窗口估计按 $x = 1/L_{\max}$ 外推。
