# Band-average transmission / 宽带平均透射

```python
from os_photonics import solve
request = solve({"task": "examples"})["bandbound"]
result = solve(request)["result"]
print(result["status"], result["mean_T"], result["midpoint_T"])
```

At one angle and polarization, bound the integral of T over vacuum
wavelength divided by the interval width. Use transparent constants
or linear tables, no extrapolation. Split at every material knot.
Between knots each index lies between its endpoints. Bound the
longitudinal wavenumber, admittance and round-trip phase independently,
then apply the [reflection disk](anglebound.md) recursion. A segment
whose index ranges cannot establish propagation gets [0,1]. Exact
sampled cutoffs can still raise a film error. The widest weighted
contributions are bisected until the width of mean_T meets tolerance
or max_intervals is reached. Both mean_T and midpoint_T refer to the
uniform wavelength measure. Midpoint_T is a quadrature estimate,
not a bound on spectral ripple. No directed floating-point rounding.

仅适用于固定角度和偏振，按真空波长等权连续积分。所有材料折点均为
子区间边界。通过各折射率的端点范围保守传播纵向波数、导纳与相位，
再用复圆盘包络反射。误差指标为平均透射率上下界之差。预算不足时
保留未解决状态和区间。不能代替实际光源和探测器的光谱权重。

运行 `python examples/recipe_challenge.py`。重新设计的二向色镜在
标称厚度、45° 和 550–900 nm 下，s 平均透射约为 0.642–0.661，
p 约为 0.866–0.883。等功率非偏振平均可超过 0.70，单独 s 不能满足
同一目标。这一比较固定角度与膜厚，不覆盖整个工艺包络。

## Receiver weighting / 光电子计数

Optional receiver.power_W_nm and receiver.quantum_efficiency each
require a source and rows of [vacuum nm, value]. Give W per nm in
this polarization and electrons per photon (0–1) respectively. Both
curves must cover the band. The union of their knots splits the grid.
Integrate Pλ QE λ/(hc) in each panel with a two-point Gauss rule,
exact for the resulting cubic with linear input tables. Multiply
by transmission extrema to bracket transmitted_e_s. mean_T now
uses this electron weight. An identically dark baseline is rejected.
For different polarizations or directions sum the rates before
dividing by the sum of the unfiltered rates. No noise or saturation.

可选光源谱密度按当前偏振给定，单位 W/nm。量子效率为每个入射光子
产生的平均电子数，限 0–1。两者均需来源和完整波段，不外推。分段
线性插值后，按光电子数积分。脚本中的合成短波偏重光源每偏振
325 pW，两偏振合计约 8.42–8.68 亿电子每秒。相对无膜系的探测率
约 63.4%–65.4%，低于等波长平均所得的 70% 目标。未含噪声与饱和。
