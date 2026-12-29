# Calibrated spectral responses / 标定光谱响应

```python
from os_photonics import solve
q = solve({"task": "examples"})["slitbound"]
print(solve(q)["result"])
q["readings"][0]["response"]["rows"] = [[530, 1], [534, 1]]
print(solve(q)["result"]["mean_T"])
```

Use one specimen, signed incidence, instrument setup and polarization.
Each target or reading response has a source and rows of [vacuum nm,
nonnegative relative weight]. Normalize each by trapezoidal area,
interpolate linearly and set zero outside, including possible endpoint
jumps. Use the **effective** kernel after source spectrum, throughput
and detector weighting. No assumed smoothness of the passive transmission
T. Use hard absolute error bounds on the normalized readings, allowing
for calibration. Unmodeled wings, wavelength errors and stray light
are omitted. Up to 32 readings, 512 points per curve, 1–20 sweeps
(default 5), with knots × readings × sweeps ≤ 100000.

For any real coefficients c and sign σ=±1 an upper bound on the
signed target integral is

    Σ(cᵢ yᵢ + |cᵢ| eᵢ) + ∫ max(0, σ target − Σ cᵢ responseᵢ) dλ.

The first term follows from each observation interval. The second
uses 0≤T≤1 pointwise. Integrate positive linear segments exactly
including interior roots. Coordinate bisection on [−10000,10000]
looks for a smaller certificate. Return coefficients in ids order
in upper and negative. Floating-point cushions are not directed rounding.
An outer_only result can overstate the range and does not establish
joint feasibility. Crossed bounds detect inconsistency. For rectangular
windows prefer [bandwindows](bandwindows.md) for tight extrema.

The synthetic triangular reading is 0.01 across 530–534 nm. In the
first 0.4 nm the normalized weight is x/4 with x in nm from 530.
Putting T=1 up to x=√0.08 and zero elsewhere realizes the maximum:
x²/8=0.01, target mean x/0.4≈0.707107. Treating the same reading
as uniform would incorrectly limit it to 0.10. An intensity measurement
does not supply phase.

每条读数和目标都需给出带来源的有效响应，按真空波长 nm 分段线性
插值、以积分归一化，区间外取零。相对响应应包含光源谱和探测效率。
仅假设功率透射率在 0 至 1 之间。以读数的线性组合逼近目标，剩余权重
的正部面积给出最坏附加量。返回正负目标的系数，便于独立复核。
有限次坐标搜索不保证最优，未发现矛盾不能证明存在可行谱。

三角响应中心 532 nm、底宽 4 nm 时，带边 530–530.4 nm 的平均透射
上界约 0.707107，且上面的阶跃谱可达到。若误用同宽矩形窗只得 0.10。
误差输入为归一化读数的硬界，未覆盖的拖尾、杂散光和波长漂移须另计。
