# Coating process sensitivity / 镀膜工艺灵敏度

Run `node tests/tolerance.cjs` from the repository root using Node 18+.
Use one [coherent film](../README.md) input per wavelength, angle and
polarization. Keep inputs, material sources and process assumptions with
the calculation. The example is synthetic.

使用 Node 18+ 在仓库根目录运行 `node tests/tolerance.cjs`。每个波长、
角度和偏振使用一组[相干膜系](../README.md)输入。复算时保留输入、材料
来源和工艺假设。下例为合成算例。

```js
const tolerance = require('./os_photonics/tolerance.cjs')
const input = {
  wavelength_nm:532, polarization:'s', substrate_n:1.5,
  layers:[{n:2, thickness_nm:60, material_id:'H', bounds_nm:[58,62]}],
  allowed_materials:['H'], limits:{R:[0.2,1]},
  scenarios:[{id:'batchA', relative:0.01, delta_nm:[1], points:[
    {x_mm:-5, y_mm:0, weight:3, relative:-0.01},
    {x_mm: 5, y_mm:0, weight:1, relative: 0.01}
  ]}]
}
const result = tolerance(input)
console.log(result.nominal, result.sensitivities, result.scenarios[0])
```

At normal incidence the nominal R is 0.203378. The two thicknesses are
61 and 62.2 nm, giving weighted mean R ≈ 0.204519. Both meet the optical
limit. Only the first meets the process bounds, so pass_fraction is 0.75.

正入射时标称反射率为 0.203378。两处膜厚分别为 61 和 62.2 nm，加权
平均反射率约 0.204519。两处都满足光学指标，仅第一处满足工艺限制，
所以 pass_fraction 为 0.75。

## Local derivatives / 局部导数

Use at least one layer in incident-to-substrate order. R, T and A are
power fractions referenced to incident normal flux. A covers finite
layers only. The film convention is exp(−iωt), +z into the coating,
angle_deg in the xz plane, s along y and p in the incidence plane.
Layer indices start at 0. For each layer the kernel varies only that
thickness, keeping optical constants fixed. It evaluates slopes at
step_nm (default 0.1 nm) and half that step. Results use the smaller
step. slope_change_per_nm is the absolute change between slopes,
a refinement diagnostic without a guaranteed error bound.
The scheme switches from central to second-order forward slopes if the
larger step would reach negative thickness. The forward second difference
estimates curvature with first-order accuracy. Check curvature near a
stationary point and vary step_nm before ranking layers. Derivative
probes can cross manufacturing limits. Scenarios use new film solves.

至少给出一层，按入射侧到基底顺序排列，下标从 0 开始。R、T、A 以入射
法向功率归一化，A 仅含有限膜层。时间约定 exp(−iωt)，+z 指向膜内，
angle_deg 位于 xz 面内，s 沿 y，p 在入射面内。每次仅改变一层厚度，
保持光学常数不变。在 step_nm（默认 0.1 nm）及其一半计算斜率，返回
较小步长的结果。slope_change_per_nm 是两次斜率的绝对差，仅用于
判断步长敏感性。若较大步长会导致负膜厚，则改用二阶前向斜率，此时
曲率为一阶精度。驻点附近检查曲率，比较各层前需改变步长复核。
导数探针允许跨出制造约束。各场景直接重算膜系。

## Batch and spatial offsets / 批次和空间偏差

Each scenario has a unique id. A common relative error describes
correlated deposition drift, while delta_nm supplies a signed vector
with one offset per layer. Point offsets use the same convention.
Both default to zero and add relative to the nominal thickness d.

每个场景有唯一 id。relative 是全层共用的相对漂移，delta_nm 是按层
排列的有符号偏移向量。点位使用相同约定。偏移默认均为零，相对标称
厚度 d 叠加。

```text
d_actual[i] = d[i] × (1 + batch.relative + point.relative)
              + batch.delta_nm[i] + point.delta_nm[i]
```

Optional material_relative works independently on batch and point.
In the expression above replace each relative term by
(1 + relative) × (1 + material_relative[label]) − 1 for that level,
using zero for a missing label. Both deposition faces share labels.
Batch and point increments remain additive about nominal. Earlier
tolerance versions ignored material_relative. Replay affected inputs.

可在批次或点位设置 material_relative。上式各自的相对项替换为
(1 + relative) × (1 + 对应材料相对变化) − 1，未列变化为零，前后膜
共用材料标签。两级仍按相对标称的增量相加。旧版 tolerance 忽略材料
相对变化，相关结果需重新计算。

Each point supplies x_mm and y_mm on the coating plane in a common
user-defined local frame. The default point is the origin. Weights
are positive (default 1), normalized within the scenario, and represent
sampled area or incident power. Mean powers assume independent local
plane stacks and incoherent addition. The solver performs no interpolation
or lateral diffraction. Minimum and maximum cover sampled points only.

各点提供膜面统一局部坐标系下的 x_mm、y_mm，原点由调用者指定。省略
点位列表时取原点。正权重（默认 1）在场景内归一化，可表示面积或
入射功率。平均功率假定各点为独立平面膜系，按非相干方式求和。
未做空间插值或横向衍射。最值只覆盖给出的点。

Optional allowed_materials compares each layer's material_id by exact
string equality. The caller supplies the mapping to optical constants.
Layer bounds_nm and R,T,A limits are inclusive. Only power comparisons
use absolute slack power_atol (default 1e−12, set 0 for strict comparison).
A negative realized thickness is invalid. Other violations retain
predictions and reasons. pass requires all sampled points to pass,
and pass_fraction sums their passing weights. It describes these samples
only. Inferring production yield requires representative process data.

可选的 allowed_materials 按字符串精确比较各层 material_id。材料标识
到光学常数的映射由调用者提供。膜厚 bounds_nm 和 R、T、A 限值均含
端点。仅功率比较使用绝对容差 power_atol（默认 1e−12，严格比较可设为 0）。
负膜厚输入无效。其他超限情况保留预测和原因。pass 要求全部采样点
合格，pass_fraction 是合格点的归一化权重之和。推断生产良率仍需
有代表性的工艺数据。

## Finite plates and correlated spectral changes / 双面板与谱段公差

Set substrate_thickness_nm to use [backside](backside.md) for each
assessment. All layer vectors run from the front coating through back_layers
in deposition list order, excluding the substrate. Old tolerance calculations
ignored rear fields. A sample may override coherence.

Optional samples=[{wavelength_nm,angle_deg,polarization,weight}, …] replaces
the single input condition by a normalized weighted **mean power**. All limits
then apply to the mean for each spatial point. With samples, sensitivities use
analytic thickness derivatives and omit finite-difference curvature. Without
samples, the original step refinement and curvature checks remain available.

layer_radius_nm requests a local challenge about the nominal stack for each
of R,T,A. Form the weighted derivative first. Add or subtract each independent
radius times the sign of the corresponding derivative, then recompute the
actual stack including its process violations. linear_change is the sum of
absolute slope times radius. minus and plus are evaluations, not bounding
extrema. For a zero slope at an extremum the first-order challenge is blind.

Run `python examples/multiangle.py`. In the revised 37-coating plate, both
faces at +1%, 40° incidence and incoherent signal returns, the 2 nm detector
quadrature selects +0.05 nm on all front layers and −0.05 nm on the back
to reduce T. The continuous spectral integral on that one challenged stack
is about 0.70169–0.70658. This check says nothing about the untested offsets,
all incident angles together or production yield.

使用 samples 时先按测量或探测权重平均各波长功率及其厚度导数，再为
每个功率量选择一组所有波长共享的偏差。对正负扰动分别复算实际膜系。
局部梯度只生成试验点，不能证明最坏情况。上述例子只验证单组偏差的
连续波段积分，不能推广为所有角度和各层误差下的保证。

For explicit sites, optional [footprint](deposition.md) bounds the uniformly
illuminated mean and passing area using independent layer slope and error limits.

## Unknown pairing of sites and rays / 测点与光线的未知配对

Run `python examples/robust_dichroic.py`. For a separate mean-leakage
criterion use the D500 stack at two sites with −1% and +1% thickness
scaling and two 532 nm p rays at 40° and 50°. Assign equal incident power
to each site and equal incident power to each direction. Independent
mixing gives T≈0.05251. Pairing thin with 40° gives T≈0.04335, pairing
thin with 50° gives T≈0.06167. The marginals alone cannot confirm T≤0.06.
Blocking thin/50° rules out the second assignment. This is a distinct
question from the pointwise worst-case criterion earlier in the example.

Set `transport={"source":"synthetic marginal powers","quantity":"T"}`
in a tolerance request with explicit points and samples (80 combined at
most). Weights on each side must represent incident power on the same
covered device, normalized separately. Optional allowed is a Boolean
point × sample mask common to the scenarios. Incompatible supports raise
an error. Each sample carries wavelength, angle, polarization and optionally
plate coherence together. No coherent cross terms between samples.
No interpolation between sites or simultaneous footprint assumptions.

The ordinary mean and point pass flags still describe independent mixing,
even if that assignment violates the mask. For the constrained result read
scenarios[i].transport. It contains a response matrix for one of R,T,A.
Minimize and maximize its sum weighted by a nonnegative joint flow having
the supplied row and column sums. Residual paths allow earlier assignments
to be reversed. Each endpoint includes flow, marginal L1 residual and dual
potentials. For a minimum, sites[i]+rays[j] ≤ response[i][j] wherever
allowed. Reverse the inequality for a maximum. Weight these potentials
by the marginals and sum to verify the dual. The range includes 1e−10
numerical padding. Fractions must exceed 1e−12. The solver stops at
1e−13 unassigned mass. These extrema concern a single metric.

测点权重需代表实际入射光功率份额。若只知道光线与测点各自占比，
可用 transport 计算所有允许配对下的功率范围并保留两端方案。
若配对已知，直接使用联合功率。不同指标的最坏配对未必能同时实现。

### One synchronized monitor / 同步参考谱线

In the same example set transport.monitor to
`{"source":"synthetic synchronized line","quantity":"T","wavelength_nm":560,"range":[0.29,0.30]}`.
The hard interval describes a calibrated power fraction. Every sample
keeps its site assignment, incidence angle, polarization, coherence model
and normalized fraction at the monitor line. Independently justify this
shared flow before conditioning. Chromatic walkoff, spectral reweighting
or unsynchronized exposures can invalidate it. In that case keep the
unconditioned range. The synthetic D500 pump range contracts to
[0.0527114,0.0538761]. Monitor [0.39,0.40] contradicts the model.

Read transport.conditioned.status. Incompatible means the monitor misses
its attainable interval. Unresolved reports insufficient numerical separation
or search progress. Only bounded supplies target_range. Each endpoint
records the same flow's monitor x and target y. If a free optimum lies
outside the monitor strip, mix it with a flow on the other side. Optimize
y−multiplier·x using the slope of this chord. The resulting dual plus
the extreme multiplier·x over the measured interval bounds the endpoint.
Refine with the new support point until the mixture attains this bound
within 1e−9. The example independently enumerates all permutation chords
for unequal fractions. Bounds omit optical model and calibration errors
outside the supplied interval.

只有参考谱线与目标谱线共享归一化联合功率分布时才能收紧区间。参考读数
与模型矛盾时应核查标定和配准。不能据此单独判断膜厚错误。

### Uncertain chromatic registration / 两色配准偏差

If both normalized marginals and the permitted pairs are unchanged but
the pairing may drift, supply monitor.max_tv in [0,1]. This is an
independent bound on half the sum of absolute differences of all joint
fractions. It is dimensionless. A beam displacement alone does not supply
this number. The original conditioned result assumes zero drift. With drift
use transport.registration.range. Different site or ray marginals require
a new model.

For any site and ray offsets their contribution to the change is zero.
Subtract these offsets from the target power matrix. Multiply the residual
span over allowed pairs by max_tv to enclose the change from the shared
solution. Bipartite difference constraints search for good offsets, then
the code measures the actual residual span and intersects with the free
range. Status outer allows slack. Verify lower_example and upper_example
directly using their monitor and target flows. They are feasible mixtures,
with no general claim of optimality.

合成 D500 保持两组边际功率不变。若两波长的联合功率分配总变差至多 0.2，
泄漏上界约 5.7541%。放宽到 0.4 后，存在符合参考读数且泄漏约 6.1205%
的配对，超过 6% 限值。示例逐项复算两张分配表及其总变差。

### Calibrated translation / 已知横向色差

Continue the same two-site study. Add to monitor

```json
{"tiles":{"source":"synthetic calibrated translation",
          "size_mm":[[2,2],[2,2]],"shift_mm":[[0.5,0],[0.5,0]]}}
```

Each site is now the center of a nonoverlapping rectangular coating
tile of the given x,y widths, constant thickness throughout that tile.
Each (site,ray) parcel uniformly illuminates its original tile at the
target line. At the monitor wavelength translate that distribution by
the signed surface x,y offset for its ray, preserving direction and
polarization. Recompute all monitor responses by area overlap. Use the
original power **before clipping** as denominator. There is no return
from gaps or uncovered regions. Outputs tiles.local_response,
tiles.response and tiles.outside give the local, shifted and missing
fractions by original site and ray. Flows and masks still index the
original parcels. max_tv, if supplied, concerns additional changes of
their assignments before translation.

For equal powers on adjacent 2 mm squares at x=±1 mm, a +0.5 mm
translation loses 12.5% overall. At a different synthetic 560 nm reading
[0.305,0.310], assuming perfect alignment predicts 532 nm T within
[0.05445,0.05505]. Including the calibrated displacement instead gives
[0.06030,0.06091]. The decision at 6% reverses. An independent four-strip
count in the example checks each monitor witness.

此例额外假设各区膜厚恒定，每个角度在区内均匀照明。参考读数按截光前的
入射功率归一化。仅有孤立测点不能推断上述空间分布，两个方案的差异也不能
作为光斑位移的实测证据。

### Unknown translation / 平面配准区间

Add `offset_x_mm=[low,high]` inside tiles. Likewise offset_y_mm for
the vertical component. These independent intervals form a rectangle of
common translations added to each ray's prescribed shift. Omitted axes
default to [0,0]. Omit max_tv.
The reported target_range spans possible endpoints. Read each endpoint's
offset_x_mm and flow together. Do not assume every intermediate combination
of shift and flow is possible.

The overlap is a product of two piecewise linear lengths. For fixed flow
the monitor is bilinear between grid lines where edges meet. Its extreme
values on each box occur at corners. Traverse all vertices in alternating
row order, a connected path of linear segments spanning the full reading
range for any fixed flow. Solve at all vertices. Also intersect the **unconstrained target
extremizers** with the monitor range along each segment. To see sufficiency,
suppose a feasible optimum does not meet the monitor at any knot. Then two
neighboring knots strictly bracket the reading interval. A small convex
move toward a better flow preserves the bracket, contradicting optimality.
If the optimum already ties a free extremizer, continue toward that chosen
extremizer until a knot becomes feasible or the free flow itself brackets
the measurement. The search caps the number of offsets and returns unresolved
when a required supporting solve is undecided. This does not cover rotation or correlated shift constraints.

在上例将已知平移置零并加入 [0,0.5] mm 配准区间，6% 限值无法判定。
另设参考透射区间 [0.010,0.011] 和 [0,4] mm 平移。0、2、4 mm 处均无解，
但两种自由极值在约 3.078、3.867 mm 均有对应读数。只枚举接触点会误判无解。
