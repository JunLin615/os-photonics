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

## Absorbing layers / 有损膜层

Use `method="transmission"` with constant real incident and substrate indices,
a propagating transmitted wave and no rear face. Keep the default
`"reflection"` for transparent plates. The direct method supports passive
constant, table, Sellmeier and Lorentz layers. See
`python examples/index_witness.py` for a fitted synthetic film with an
independent characteristic-matrix calculation. At 47° for p over 460–710 nm
the index fit with nominal 121 nm gives mean T in [0.83327,0.84885].
The interval covers spectral integration at fixed model parameters. It
does not incorporate their statistical uncertainties.

Represent complex quantities by center and radius. Enclose n between adjacent
table knots, each monotone Sellmeier contribution by its endpoint range,
and each Lorentz denominator by a disk around the real and imaginary
intervals. Bound quotient deviations using the denominator's minimum
modulus. Along a straight segment in the closed upper half-plane the
outgoing square root has derivative magnitude at most 1/(2√d), d the
disk's minimum distance to zero. Forward propagation exp(iδ) uses the
largest decay factor along the segment. Compose complex transmission
and reflection recursively through each interface. Unresolved denominators
or branch points give [0,1] until subdivision. Floating-point padding is
heuristic. Repeated disk operations may overestimate error on thick stacks.

选择 transmission 时直接包络复透射振幅，有损膜层的吸收不计入透射。
两侧必须为常数透明半空间，出射波必须传播。折射率表按原始节点分段，
振子分母用复圆盘包住。靠近零点、截止或强共振时，可能需要加密或返回
未解决状态。数值区间不含拟合参数误差，也未使用定向舍入。
