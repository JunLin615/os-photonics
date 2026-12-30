# Stokes from analyzer powers / 由分析器功率恢复斯托克斯参数

```python
from os_photonics import solve
case = {
    "task":"polarimetry", "source":"generated", "kind":"synthetic",
    "instrument":"ideal", "specimen":"beam",
    "observations":[
        {"id":"x","split":"fit","response":[0.5,0.5,0,0],"power_W":1,"sigma_W":0.1},
        {"id":"y","split":"fit","response":[0.5,-0.5,0,0],"power_W":1,"sigma_W":0.1},
        {"id":"d","split":"fit","response":[0.5,0,0.5,0],"power_W":1,"sigma_W":0.1},
        {"id":"v","split":"fit","response":[0.5,0,0,0.5],"power_W":1.5,"sigma_W":0.1},
        {"id":"check","split":"holdout","response":[0.5,0,0,-0.5],"power_W":0.5,"sigma_W":0.1}
    ]
}
out = solve(case)["result"]
print(out["stokes_W"], out["residuals"][-1])  # [2, 0, 0, 1] W, 0.5 W predicted
```

## Measurement and sign

Use one stationary beam and a common spectral band, spatial aperture, reference
plane and fixed laboratory x,y axes for all readings. Set kind to synthetic or
measured and supply the source, instrument and specimen. Each unique id represents
a separate reading. Assign independent validation readings to holdout before fitting.
Repeated analyzer settings are allowed. The software cannot detect reused data
given new identifiers.

Each dimensionless response is the calibrated first Mueller row a of a passive
analyzer. Predicted power is a·[I,Q,U,V] in watts. For every fully polarized input
the throughput must lie in [0,1]. Thus a₀ ± norm(a₁,a₂,a₃) must lie in that interval.
Use dark-corrected power_W (possibly negative) and independent positive absolute
standard deviations sigma_W. Analyzer calibration errors, common gain drift and
correlated noise are excluded.

As in [stokes](stokes.md), with exp(−iωt) the xy coherency is ⟨Ex Ey*⟩=(U+iV)/2
for power waves. Jones (1,−i) therefore has V=+2 W. The ideal positive-V analyzer
has row [0.5,0,0,0.5]. If a calibration defines V with the opposite sign, negate
its fourth coefficient. In the synthetic example the opposite analyzer measures
(I−V)/2. The separate reading tests the sign.

## Interpretation

Whiten each fit row and power by sigma_W and use one-sided Jacobi SVD.
Singular values at or below rank_rtol (default 1e−12) times the largest are
unresolved. Rank below four returns no Stokes estimate. For full rank the
unconstrained weighted least squares estimate includes the spectral condition
number and covariance (AᵀWA)⁻¹ in W², W=diag(1/σ²), without residual rescaling.
Fit and holdout scores separately sum squared (prediction−reading)/σ.
The latter excludes model covariance and is null without holdout rows.
Four independent readings give zero residual degrees of freedom.

The physical margin I−norm(Q,U,V) must be nonnegative. Boundary status covers
±64 machine epsilons times max(|I|,norm(Q,U,V)). This roundoff band is independent
of measurement uncertainty. Negative margins beyond it flag nonphysical solutions.
Keep the original signed estimate and inspect conditioning and errors. The degree
of polarization may exceed one and is undefined for I≤0.

## 使用与诊断

同一稳定光束的读数须共用波段、孔径、参考面和实验室 x、y 基。标明来源、仪器、样品及
synthetic 或 measured。各次独立读数使用唯一 id，预先划分 fit 和 holdout。分析器设置可以重复，
换 id 重用数据无法自动识别。response 是已标定无源分析器的穆勒矩阵首行，无量纲；
任意完全偏振输入的透过率均须在 [0,1] 内。暗背景扣除后的功率允许为负，标准差须为正，
单位均为 W。假定误差独立，未计标定误差、共模增益漂移与相关噪声。

采用 exp(−iωt)，功率波相干矩阵 xy 项为 (U+iV)/2，故 (1,−i) 对应 V=+2 W。
若校准表的 V 定义相反，将第四列取反。上例为合成数据，独立留出的反向分析器应读出
(I−V)/2=0.5 W。

仅用拟合组，逐行除以标准差后做单侧 Jacobi 奇异值分解。相对最大奇异值不超过 rank_rtol
（默认 1e−12）的方向视为不可辨识。秩不足四时不给估计。满秩输出无约束加权最小二乘结果、
条件数和 W² 协方差，不按残差缩放。两组分别累加标准化残差平方，残差取预测减读数。
留出分数未计模型协方差，无留出时为空。仅四个独立读数时拟合自由度为零。

物理余量为 I 减偏振向量长度。边界带以两者绝对值较大者乘 64 倍机器精度计算，
仅处理数值舍入。超出该带的负余量标为非物理，保留原值以便排查。偏振度可能大于一，
I≤0 时无定义。

For raw simultaneous complementary counts with blocked frames, a
separate calibration and a fixed split plan, see the
[offline acquisition audit](analyzer_records.md). It checks shared
bounded offsets under the stationary-beam model. 原始双路检偏计数、
暗场与独立标定可由该入口审计，不能直接当作已校准的瓦特读数。
