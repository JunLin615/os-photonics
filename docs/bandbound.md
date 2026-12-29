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

## Finite plate / 有限基底

Both anglebound and bandbound accept a [backside](backside.md) stack
including substrate_thickness_nm, coherence μ and optional back_layers
and exit_n. All media must be transparent and matched attenuation zero.
The common coating thickness scale affects both coatings but leaves
substrate thickness unchanged. Omit rear fields for a semi-infinite exit.

Let F and B be front and rear power reflectances for propagating ports.
Reciprocity and losslessness give the same F seen from either side.
At μ = 0 the transmission (1−F)(1−B)/(1−FB) decreases in each argument.
For the wrapped-Cauchy phase law the ratio to this incoherent value is
a Poisson kernel at radius g = μ√(FB), between (1−g)/(1+g) and its
reciprocal. We use the largest enclosed g and allow **every** phase
in each interval. Direct evaluations still use the actual thickness.
Enclosures may therefore stay unresolved at arbitrarily small steps
for a coherent plate. Expect conservative bounds near high finesse.

前后膜均须透明。基底厚度不随工艺比例改变。给出相干度时，直接样点
使用实际基底相位，包络则允许任意往返相位。即使无限细分也可能无法
判定相干条纹。不能把无法判定当作不合格。

`python examples/detector_redesign.py` 复查 32 层候选。合成厚档前膜、
固定 45°、1 mm 基底、完全非相干往返时，裸背面相对探测率约
0.716–0.735，另加假设的 n=1.25、145 nm 后膜约 0.743–0.759。
后膜是独立的假设材料，不在前膜的制造约束内。脚本另对两种背面处理
复查激发光上限，此时前后膜同比例变动，仍按完全非相干返回计算。

## Process and angular ranges / 工艺和角度范围

Reflection disks also enclose angle_range_deg (signed, including angle_deg),
scale_range (positive common thickness multiplier) and layer_radius_nm
(independent additive half widths in front then rear order). These intervals
may be degenerate. The substrate thickness stays fixed. midpoint_T samples
the given angle, central scale and zero additive errors. Use mean_T for
decisions. Each spectral interval permits different process extremes, so
a shared physical batch may vary less. Refining wavelength alone cannot
eliminate this relaxation. status describes the requested interval width,
not whether a particular threshold has been passed.

示例见 [multiangle.py](../examples/multiangle.py)。在 1.0099–1.01 倍厚度、
每层另有独立 ±0.05 nm 偏差、完全非相干基底、等权 s/p 条件下，
45–45.01° 的探测器加权透射下界高于 0.70。40–40.01° 的区间跨越
0.70，不能判定。两个小区间均不能代表完整光锥或全工艺范围。
