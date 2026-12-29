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
