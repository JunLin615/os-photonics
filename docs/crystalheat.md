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
By default the orders are mutually coherent. For partial coherence see below.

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
does not constrain this shift. For multiple orders see below.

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
仍有正向偏移。多束相干叠加须保留交叉项。

### Integrate coherent depth cross terms / 多方向相干体吸收

With `integral=true` all rays use a common short step in each layer,
sized for the largest scaled generator. For each order pair i,j take
the weighted product Vᵢ† Vⱼ of their loss channel maps at the same
Gauss nodes. Double with Lᵢ† Hᵢⱼ Lⱼ + Rᵢ† Hᵢⱼ Rⱼ, using each ray's own
port transforms. Apply both actual input vectors and average over x
as for sampled fields. The first moment over a complete period only
needs diagonal terms. The transverse pattern retains every pair.
The product of layer count and squared order count must be ≤256.
Negative integrated stripe powers indicate unresolved cancellation.
As above, a depth boundary cutting a panel assumes uniform deposition
within that panel, so refine the panel grid for local cell powers.

In the JSON above set shape to [8,1] and append
`{"m":0,"normal_W_m2":70000000,"jones":[[1,0],[0,0]]}` to orders.
The 97.461 mW total includes cells from 6.554 to 17.811 mW. Changing
the added p amplitude to −1 translates the pattern by four cells.
The installed test compares the reversed pattern with 256 sampled
panels per layer at loss_atol 1e−5, within 0.3 nW per cell.

同层所有方向使用共同短段，每对方向保留不同的端口变换。完整周期的
总吸收与纵向一阶矩只需要对角项，各横向单元则需要相干交叉项。
反转新增光束相位后图样平移半个周期，总吸收不变。

### Align optical and thermal faces / 光热网格对齐

Use `align_depth: true` together with `integral: true`. Split
homogeneous layers at all thermal z faces before forming scattering
matrices. The fictitious ports cancel. Each optical panel now belongs
to one depth cell. `depth_segments` gives zero-based original layer,
start and end nm from the entrance and watts for each segment.
Layer totals remain in the original order. The panel count applies
per segment and the order-pair budget uses the split layer count.
Unresolved nearly coincident boundaries are rejected.

[Installed exchange](../examples/crystal_heat.py) uses the two orders
above with shape [8,4] and [8,8]. At four panels per material layer,
uniform overlap alone misses one cell by 226 µW despite conserving
total power. After splitting, pairs of fine cells recover each coarse
cell to within 10⁻¹³ W. Concentrating power at cell centers still shifts
the depth centroid by +13.55 and +4.38 nm respectively. Compare the
periodic homogeneous thermal solution (10 W/(m K), 300 K rear, other
external faces insulated) with the mean front rise from total watts
and mapped first moment. The unshifted moment predicts the continuous
mean. This identity does not check the peak temperature.

先沿接收网格边界拆分均匀材料，再解相干光场并恢复原始层功率。
示例中粗细网格的单元功率可相互核对，重心误差仍会影响前表面平均温升。
仅适用于这里的均匀导热、周期侧边与背面恒温条件。

### Partial spatial coherence / 部分空间相干

Supply an optional top-level object, for example
`"coherence":{"source":"synthetic","amplitudes":[[[1,0],[0,0]],[[0,0.6],[0.8,0]]]}`.
Row i gives complex amplitudes aᵢₖ in independent modes k multiplying
the entire Jones field of order i. Use one unit row per order with
1–64 common columns. This leaves normal irradiances unchanged. The
returned degree matrix Γᵢⱼ = Σ conj(aᵢₖ) aⱼₖ multiplies the corresponding
cross term before lateral averaging. Both sampled and integrated
depth paths use it. The factored representation enforces positive
semidefiniteness. Independent modes are averaged in intensity. The
polarization within any one order remains fixed.

For the aligned two-order example above Γ₀₁=+0.6i. This equals an
80:20 mixture of states with the second field multiplied by +i and
−i. Across the first eight cells the power range drops from 6.487 mW
for +i to 3.892 mW. The exchange test checks each cell and each
steady temperature against the mixture. Temperature superposition
assumes linear conduction with unchanged boundary conditions.

独立模式的复系数按入射方向逐行提供，每行平方模之和等于一。
相干度的虚部决定条纹移动方向，不能仅保留模长。用正负四分之一周期
相位的两次独立计算按 8∶2 混合，核对每个热单元与稳态温度。

### Infer coherence from thermometry / 从温度读数约束相干度

`os_photonics.thermal_fringe.infer` takes three temperature arrays
for the same calibrated linear thermal system at Γ₀₁ = 0, 1, i.
At each cell subtract the first response from the other two to
obtain coefficients for Re Γ and Im Γ. Inputs are absolute kelvin.
Use 1–12 readings (flat temperature index, indicated K, error bound K).
All readings share one unrestricted additive thermometer zero.
For a proposed Γ every reading permits an interval for this zero.
Comparing all lower ends with all upper ends eliminates the zero
without assuming independent offsets. Intersect the resulting
half-planes with the physical unit disk. Linear extrema occur at
line intersections, line-circle crossings or unconstrained circle
extrema. Return component ranges and the true temperature range
at one withheld cell, with degree witnesses for both predictions.
The rectangular component ranges need not be jointly attainable.

The final part of [crystal_heat.py](../examples/crystal_heat.py)
uses the aligned 8×4 example and the 16×8 thermal grid. A synthetic
Γ=0.3+0.6i and +75 mK common zero give readings with ±2 mK bounds.
Front cells 0,8 leave Im Γ uncertain over more than 1.6. Adding 4,12
reduces each component range to about 0.04. Cell 2 is withheld.
A contradictory repeat gives no witness. Candidate tests use 10⁻¹²
slack in kelvin and disk radius. Near-parallel constraints may be
ill-conditioned. No statistical confidence, directed rounding or
calibration, mesh and conductivity uncertainties are included.

温度数组按同一热网格展平。三个基准响应要求固定光束功率、材料、
边界条件与线性导热模型。全部读数共享一个未知偏置，用区间交集消去。
预留点输出真实温度范围，不含仪器零偏。只用两个相对测点时，相干度
虚部仍有很大的可行范围。示例只检查合成数据和给定离散模型。

### A plausible fit can exclude the generating degree / 离散误差反例

`os_photonics.strip_temperature.surface` independently solves the periodic
homogeneous heat equation for the *mapped*, piecewise constant source.
The rear is isothermal and the front insulated. Average front temperature
over equal-width probes starting at the low-x grid edge. For frequency
k = 2πm/L integrate sinh(k(H−z))/(k cosh(kH)) against the source in
each cell, divided by conductivity κ. For m=0 use H−z. Both source
and probe widths contribute a sinc. With nonnegative sources the
absolute mode amplitude before sinc factors is bounded by the largest
lateral mean Q times 1/(κ k²). Thus after M harmonics the two-sided
tail is at most 2Q(L/2π)² Nₓ Nprobe / (3κπ² M³).
This covers series truncation for the given boxes only.

Use the same Γ=0.3+0.6i. Keep 16 front probes while refining the source
from 8×4 to 32×16. On the coarsest source the surface solution and
first thermal row differ by up to 1.69 mK. After refinement the
surface difference between probes 0 and 8 changes from −42.67 to
−75.97 mK. If the latter surface data are fitted with the original
coarse thermal row, Re Γ appears near 0.445 and the withheld absolute
temperature misses by over 0.1 K. The common zero can hide the mean
difference during fitting. Neither the refined grid nor its probe
support is experimental truth. Check the observable and the source
discretization separately before using a thermometer tolerance.

同一相干度下，固定探测宽度并加密热源，差分温度也会改变。用粗网格首层
拟合细网格表面值会排除生成数据时的实部 0.3。傅里叶尾项只界定给定
分块热源的截断误差，不能替代热源加密或探测位置核对。

### Surface temperature directly from optical fields / 光场直接积分

For the same homogeneous periodic thermal problem, set
`integral=true` and `surface_kernel=true`. Pass the full crystalheat
result to `os_photonics.strip_temperature.optical_surface` with
`probes`, `k_W_mK` and `bath_K`. The returned optical harmonics use
signed m = order j minus order i and x=0 at the period center.
Each complex coefficient in W/m multiplies exp(i 2πm x/L).
Take the real part once and divide by conductivity. Pair conjugates
are included. The zero order uses the optical first moment.

For k = 2π|m|/L accumulate the depth kernel in the paired scattering
integral. In a segment of length d let B=exp(−k(2d−z)) and
D=(exp(−kz)−B)/k. For the left half in a doubled segment replace
D by D+B(1−exp(−2kd))/k and B by B exp(−2kd). In the right half
both receive exp(−kd). Apply the two different port transforms.
Extend each panel to the actual back face and divide by
1+exp(−2kH). This implements the same insulated-front Green function
without a box source approximation. Only pair differences occur, so
there is no Fourier truncation. Optical solve and quadrature errors
remain. A finite-width probe has the usual sinc factor.

For the previous example the mean is 311.83854 K and the 0–8
difference is −78.51 mK. A separate 32×16 piecewise source differs by
up to 3.91 mK. Repeating the inverse calculation on the latter data
with the direct surface calibration now includes 0.3+0.6i.
This particular agreement does not bound general model error.

光学交叉项的横向频率已知，直接对深度导热核积分后再按探测宽度取平均。
固定网格热源和连续光学热源可以分别回放。相干度范围重新包含生成值仅是
此合成例的结果，不构成通用离散误差界。

### Registration ambiguity / 横向定位与相位混淆

For one pair of orders a lateral sensor displacement δ toward +x
multiplies the apparent degree by exp(i 2π (m₂−m₁) δ/P) relative to
the optical degree. This assumes a periodic translation-invariant
linear thermal system, fixed probe shape and the same displacement
for all probes. A temperature scan alone does not distinguish these
two phases. Use `thermal_fringe.registered` with the same arguments
as infer, plus period_nm, signed order_difference and optional
reference_K readings at known complex degree +1. Each scan may
have a different additive zero. Report displacement modulo one
fringe centered at zero. Calibration half-planes cut the unit circle
into allowed arcs. Rotate the apparent feasible set back over those
arcs. Component extrema occur at angular endpoints, boundary
alignments or a feasible unit direction. The apparent holdout is
for the displaced array.

In the example the second order minus the first is −1. Shift all
16 surface probes by four places. A true 0.3+0.6i looks like
0.6−0.3i. A second scan with known +1 degree and ±0.2 mK reading
errors selects a displacement interval narrower than 0.5 nm around
P/4. This is conditional on exact model calibration and probe pitch.
It does not establish physical positioning precision.

横向平移和两束光的相对相位在单次读数中不可区分。增加已知复相干度
为 +1 的参考扫描，允许两轮有不同零偏。位置只在一个条纹周期内辨识。
示例中的窄区间以固定且准确的光热模型为条件。

### Sub-roundoff control / 低于绝对温度浮点分辨率的对照

Both strip temperature methods return `mean_rise_K`, `rise_K`
and signed `modulation_K` separately from the absolute kelvin values.
For an installed CLI control save the following as input.json.

```json
{"task":"crystalheat","source":"synthetic symmetric orders","wavelength_nm":600,"period_nm":1200,"stack":{"layers":[{"axis":[0,0,1],"n_o":[1,1e-18],"n_e":1,"thickness_nm":600}],"substrate_n":1},"orders":[{"m":-1,"normal_W_m2":100000000,"jones":[[0,0],[1,0]]},{"m":1,"normal_W_m2":100000000,"jones":[[0,0],[1,0]]}],"volume":{"shape":[2,1],"length_y_m":0.001,"center_m":[0,0,0],"loss_atol":1e-10},"integral":true,"surface_kernel":true,"intervals":4}
```

```sh
python -m os_photonics < input.json > result.json
```

```python
import json
from os_photonics.strip_temperature import optical_surface
with open("result.json") as f:
    result = json.load(f)["result"]
print(optical_surface(result, probes=8, bath_K=300., k_W_mK=1.))
```

To first order in extinction the matched TE waves produce
Q(1+cos(kx)), uniform in depth H, with Q = 2I 4π Im(n)/(λ cos θ),
θ = 30°, H = λ = 600 nm, I = 10⁸ W/m² per order, k = 2π/H.
At unit conductivity the front mean rise is QH²/2 and the cosine
amplitude is Q(1−sech(kH))/k². The first two probe averages have
opposite modulation of magnitude 2/π times that amplitude. The two
mapped lateral cells each span a full fringe and lose the modulation.
The absolute temperatures round to 300 K. This is a synthetic
floating-point test with no claim of measurable thermal contrast.

两束对称 s 波在匹配弱吸收介质形成余弦热源。接收网格每格跨过一个完整
条纹，丢失横向调制。直接积分仍可核对带符号温度起伏。绝对温度舍入后
均为 300 K，故单独保存温升和调制量。
