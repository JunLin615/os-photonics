# Interference in an absorbing crystal / 晶体内相干吸收

```python
from os_photonics import solve
request = solve({"task":"examples"})["crystalheat"]
print(solve(request)["result"]["volume"]["total_W"])
```

Use a transparent incident medium, a transparent substrate and one or
more finite [oblique](oblique.md) layers. A common vacuum wavelength_nm
illuminates the stack in the xz plane with distinct propagating integer
orders m. Each has kx=2πm/period_nm, specified **normal** incident irradiance
normal_W_m2 and a unit power Jones vector [p,s] of complex pairs. Include
relative phases in the vector at x=z=0. The stack is invariant in x and y.
This model assumes the orders are mutually coherent.

Optional excitation.fields=true on oblique exposes the internal E and
loss_field = Im(ε)E in the unit normal flux convention. Physical peak V/m
is E times √(2Z₀ normal_W_m2). For each pair form Eᵢ*·Im(ε)Eⱼ times
the geometric mean of normal irradiances. Sum conjugate pairs with the
phase difference at each cell center and sinc(Δkx Δx/2) for exact lateral
averaging. Multiply by the vacuum wavenumber in inverse meters.
The integral across a full period has no cross-order terms. Compare each
layer's Simpson integral with the independent sum of order flux losses.

Use volume as in [conical](conical.md), including an explicit loss_atol.
The physical domain is one period wide with y length length_y_m.
intervals sets depth panels per layer, divisible by four, default 16.
Excessive integrated disagreement withholds the grid. This test alone
does not resolve local peaks. Refine depth and receiver separately.

[联算](../examples/crystal_heat.py) 采用合成双轴膜，两个正交偏振级次
在膜内耦合。相位增加 π/2 后图案沿 −x 移动周期的 1/8，吸收约
86.18 μW，总功率不变。热学为均质导体、背面定温、横向周期边界，
不含热致光学反馈。横向整格平均保留积分，但可能抹平窄条纹。
禁止把各向异性场的分量独立平方后忽略介电张量交叉项。

## Coherent mirror heating / 镜面反馈热源

Supply optional top-level mirror_gap_nm for an ideal PEC at this
nonnegative distance beyond the last layer in the transparent substrate.
Every order must propagate in the spacer. Omitting the key leaves the
substrate open. Zero spacing puts a field node at the rear interface.
At one-way normal phase δ the load admittance is i Y_exit cot δ.
Compute its reflection after multiplication by sin δ to include zero
gap. Reconstruct the full standing wave before dissipating power.
The mirror and gap generate no heat. [Tests](../tests/crystalheat.cjs)
independently eliminate the mirror ports via [crystalports](crystalports.md),
including non-normal incidence.

Run `python examples/crystal_heat.py` with the two packages installed
as in the [exchange workflow](../.github/workflows/exchange.yml).
The second part fixes absorbed irradiance to 10⁷ W/m² using the external
circuit for unit x input, scaling incident power separately at each gap.
The area is 1.2 μm by 10 μm. The 425 nm film is thermally sunk at its
rear face, with conductivity 1 W/(m K) and an insulated front. The
thermal boundary is held fixed independently of the ideal optical gap.
The grid first moment predicts mean front rise from absorbed power
times mean distance to the sink divided by area and conductivity.
Compare 8, 16 and 32 depth cells. No self-heating feedback on the indices.

合成偏置薄膜的镜距为 75 和 225 nm，600 nm 正入射，每种情形均吸收
约 0.12 mW。以膜中心为原点、+z 指向后表面，热源质心约为
+12.63 和 −26.60 nm，前表面温升约为 2.00 和 2.39 K。功率相同
仍需保留深度分布。总瓦数、层间通量差、网格映射质心偏移与热端
能量平衡分别检查。理想镜面不代表实际散热构件。

### Integrate a single plane wave / 单束积分与热源重心

Set top-level `integral: true` with a single order to use the
[scattering integral](oblique.md) on each optical panel. In addition
to absorbed power H, accumulate the first moment J about the center
in units of the segment length. Combining two halves after transforming
their incoming amplitudes gives J = (J₁+J₂)/2 + (H₂−H₁)/4.
In oblique, `panel_centered_nm` gives these moments multiplied by the
panel length. `centered_nm` refers to the layer midpoint. Both use
incident power normalization. Positive z points into the stack.

The incident normal irradiance times period and y length sets watts.
The optical centroid uses integrated moments. The receiver distributes
each panel uniformly by overlap and uses cell centers. `shift_z_m`
is mapped minus optical centroid. Resolve both grids. The flux tolerance
does not constrain this shift. Multiple coherent orders require mixed
terms and still use the sampled method.

```json
{"task":"crystalheat","stack":{"layers":[{"bias_axis":[1,2,-3],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":1425},{"axis":[1,-3,2],"n_e":1.5,"n_o":[1.6,0.05],"thickness_nm":500}],"substrate_n":1},"source":"synthetic","orders":[{"m":1,"normal_W_m2":100000000,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]}],"volume":{"center_m":[0,0,0],"shape":[2,8],"length_y_m":0.001,"loss_atol":1e-8},"period_nm":879.767511383775,"wavelength_nm":600,"integral":true,"intervals":4}
```

Synthetic input for `python -m os_photonics < request.json`. From 4
to 64 intervals per layer, total power stays near 0.05937719 W and
optical centroid near −163.0465 nm. The shift changes from +8.87 to
+4.84 nm. A separate 256-panel Simpson calculation with loss_atol
1e−5 agrees in optical centroid within 3e−15 m.

单束时开启 integral，按光学小段的吸收和一阶矩计算光学重心。接收网格内
按重叠长度分配小段功率，并用单元中心计算映射后的重心。示例中功率守恒
仍有正向偏移。多束相干叠加保留深度采样，不能单独相加各束吸收。
