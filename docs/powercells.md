# Passive film power cells / 有损膜系整机功率表

```sh
python examples/oxide_rays.py pump.json
echo '{"rays":[{"angle_deg":50,"wavelength_nm":531.75,"polarization":"p","power_W":0.001}]}' | python -I os_photonics/powercells.py pump.json
```

Run the exporter after installation with a fresh filename. Send the table and
[reader](../os_photonics/powercells.py) to the receiving program. Reading
uses only Python 3.9+ standard libraries. The example uses [published
constants](oxide_transfer.md) and hypothetical geometry and tolerances.

Use `os_photonics.powercells.build(source, stack, bands_nm, angles_deg,
scale_range=[.999,1.001])`. Each axis is a list of closed intervals.
Each Cartesian cell includes separate s and p bounds. Angles in degrees
are measured in the incident medium from the front normal. Wavelengths
are in vacuum. Only the front stack with transparent half spaces is
modeled. The table records the model and common process domain, including
optional layer_radius_nm and index_error from [bandbound](bandbound.md).
Use it only when those assumptions apply. Save the producing commit with
the table.

The Taylor solver supplies pointwise extrema over each panel, including
angle and process errors. Store their hull over each cell. The integral
status concerns the solver's separate average tolerance. It cannot
certify cell width. [0,1] remains possible on an unresolved panel.
No phase, return path, detector weighting or inter-ray coherence is inferred.

Call `read(table,rays,weights=None)` with incoherent powers on the front
surface. Each ray specifies s, p or unknown. Unknown means either or an
arbitrary power mixture. At shared edges take the union conservatively.
Missing domains return uncovered input indices and W and allow any passive
power split. Each covered box is intersected with R+T+A=1. To maximize a
linear merit, start at the three lower limits and allocate remaining power
to the largest dimensionless coefficient first, up to its upper limit.
Reverse for the minimum. Use weights such as {"R":-1,"T":1,"A":0} for
signed contrast. Default merit T+A is power missing from reflection.
Separate rays may realize incompatible extremes, so sums are outer bounds.

样例在 531.75 nm、50° p 光、入射 1 mW 时，分别相加透射和吸收上界
约为 284.65 µW，同时利用反射下界可将两者之和限制到约 283.43 µW。
独立特征矩阵抽查三种厚度。另加一条 540 nm 的 1 mW 域外光线时，
保留其全部不确定性。使用者须确认膜料、入射侧、厚度范围、角度和
半无限基底假设。表内没有实测或相位数据。

## Finite supports / 有限光谱和角度支持

A row can instead supply a rectangle with **total** incident power.
For example, use the following JSON as the reader's standard input.

```json
{"rays":[{"range_nm":[531.75,532.25],"angle_range_deg":[49.95,50.05],"polarization":"unknown","power_W":0.001}]}
```

The distribution inside is arbitrary, including spectral lines or
correlated wavelength, angle and polarization. Partition the requested
band at every intersecting cell edge. For each nonempty strip, test
the union of angular intervals from cells spanning the entire strip.
Closed cells cover seams. A point or line support is also allowed.
Check both polarization states for unknown. The output gaps identifies
the first uncovered polarization and a gap per missing row. Reported
gap coordinates are the closure, so boundary points may be covered.
Without a density bound the entire packet may fall into the gap.

不能由四角或两个坐标轴的完整覆盖推断整个区域有数据。
回放从一组人工矩形中移除中心 p 偏振小块，四角仍有覆盖。
若偏振未知，保留全部 1 mW 不确定性。若明确为 s，仍可使用。
同一包内的功率不会按交叠矩形数重复相加。

## Marginal polarization / 总偏振功率约束

Optional p_fraction=[low,high] bounds the p fraction of **all incident
watts** summed in each ray's local incidence basis. Include known s and p
rays in the denominator. This is an input assertion, not inferred from a
global laboratory analyzer. A detector-weighted fraction is a different
constraint. With no information use [0,1].

After accounting for known p rays, allocate the remaining p budget among
unknown packets. Optimize each endpoint by sorting its p minus s merit,
using a fractional final packet when necessary. Moving p from a more
costly to a less costly packet cannot increase the minimum. lower_p_W
and upper_p_W give the allocations for the requested merit in ray order.
They need not attain each individual R,T,A endpoint. Missing states keep
the entire passive simplex. uncovered_W flags the total packet powers
touching gaps before applying any budget, not an inferred missing fraction.

合成两线算例的入射功率为 0.6 W、0.4 W，s/p 透射率分别为
0.1/0.9、0.8/0.2。无约束时透射功率 0.14–0.86 W。若总 p 光为
0.5 W，可行范围为 0.22–0.78 W。分别在每条谱线上平分 s 和 p
会得到 0.5 W，漏掉两端。极值对应的各线 p 功率为 [0.1,0.4] W
和 [0.5,0] W。已知 p 入射超过预算时拒绝计算。

## Common source polarization / 共用入射偏振态

Optional `shared_stokes` applies to an all-unknown packet list. Example
for two rays in Python or in the standalone reader's request object

```json
{"source":"synthetic source basis transport","degree_max":1,
 "p_axes":[[1,0,0],[0,1,0]]}
```

All packets have the same normalized Stokes vector S=(Q,U,V) in one
source basis. Q is x minus y power, U is +45° minus −45°, V uses
(x−i y)/√2 as positive, all divided by total power. State the basis
and transport provenance in source. Give each packet a unit Stokes
analyzer a for local p pulled back to that basis, constant throughout
the packet. Its p fraction is (1+a·S)/2. A linear p axis at angle β
has a=(cos 2β,sin 2β,0). This assumes known lossless polarization
transport and state-independent ray weights. Common polarization
does not imply coherence. Omit the model when these assumptions fail.

Each endpoint merit is affine in S. Optimize over the ball of radius
degree_max (default 1). If p_fraction cuts off the extremum, project
the gradient onto the active plane and maximize along that disk.
The common constraint concerns total local p power as before.
lower_stokes and upper_stokes correspond to merit and the enclosing
cell endpoints. They do not guarantee one realizable coating at all
wavelengths. Floating-point results have no directed rounding.

Run `python examples/oxide_rays.py`. In the synthetic two-line case
above, T in watts is 0.5+0.24Q−0.12U. A total p fraction 0.5 imposes
0.6Q+0.4U=0. The shared-state interval is 0.267026–0.732974 W.
For identical p axes that interval collapses to 0.5 W. Without the
shared-state assumption the earlier 0.22–0.78 W remains applicable.

共用归一化入射偏振态时，每条光线在局部 p 基上的投影仍可不同。
须提供同一源基下的分析向量和来源，线偏振实际旋角在斯托克斯平面
对应两倍角。合成示例分别核对共用状态、相同分析轴、偏振度上限
和互相矛盾的总功率约束。不得由一条总功率记录推定共用偏振态。

### Bounded analyzer readings / 检偏器读数区间

Inside shared_stokes, optionally provide up to eight monitors, e.g.

```json
{"monitors":[
  {"response":[0.5,0.5,0,0],"fraction":[0.8,0.8]},
  {"response":[0.5,0,0,0.5],"fraction":[0.8,0.8]}
]}
```

Use calibrated passive first Mueller rows with the [polarimetry](polarimetry.md)
sign convention, V=2 Im⟨Ex Ey*⟩/I. The bounded quantity is dark-corrected
monitor power divided by incident power at that monitor. Include
normalization uncertainty when deriving hard intervals. Each row
measures a₀+a·S on the same source state, basis and time window.
Keep source and calibration attribution with the request. Standard
deviations alone do not specify hard limits.

Each interval cuts a slab. For each set of up to three independent
active faces, project the origin onto their common affine space.
Project the objective along the section of the ball in that space,
and retain feasible extrema. Include the unconstrained ball. If
the projected objective is flat, the nearest feasible point is on
this section or a further face. Reject unresolved feasibility and
ill-conditioned intersections. Redundant directions below 1e−14
are treated as dependent. Feasibility permits 1e−13 in normalized
coordinates. Avoid near-degenerate calibration for tight decisions.

In the two-line example these monitor rows give Q=V=0.6 and
|U|≤√0.28. Thus T lies at 0.644 ± 0.12√0.28 W. An additional local
p fraction 0.68 fixes U=0 and gives 0.644 W. Run the same example
for conflicting monitors, an impossible polarization degree and
a circular analyzer check. 监测值是扣暗后相对入射功率的区间。
用相同源基和时窗，保留未观测分量的不确定性。这里没有实测数据。

### From ray directions / 从光线方向建立分析轴

`angle_deg, axis = powercells.transported_p(k, inward)` takes unit
vectors in the [cone](cone.md) laboratory convention, k forward and
inward pointing through the front interface. Use axis as a p_axes
entry. Pull the normal back through the inverse shortest rotation
from +z to k, project it onto x,y and normalize to (a,b). The analyzer
is (a²−b²,2ab,0). Reversing the projection leaves this unchanged.
At normal incidence use transported x for p. This helper omits
retarders, diattenuation and any additional relay rotation.

Run `python examples/transported_pump.py`. The synthetic six-pair stack
has a 1 W line at 532 nm, 45° tilt, 23° azimuth and 8° cone half-angle.
Using independent unknown states for 16 rays gives 5.512–60.328 mW.
One common unknown input gives 5.721–60.119 mW. Both endpoint states
are replayed by the direct cone calculation. This tests transport
and optimization with the same film engine. The point table and
pupil quadrature cannot certify intermediate directions.

合成 16 光线点表以局部 s、p 透射率为输入。共用源偏振态的上下端点
均回代光锥求解器。两条路径共用膜系内核，只交叉核对坐标变换和
极值，不代表实测值或连续光瞳的最坏情况。

### Transmitted power fraction / 透射功率占比

Pass `transmitted_group=[0]` to read for the first packet, or give
other distinct zero-based ray indices. The dimensionless
`transmitted_share.range` concerns their total transmitted watts N
divided by **all** transmitted watts N+D. A nonpositive or numerically
unresolved denominator lower bound returns unresolved_total with
null range. Use calibrated powers at the same reference surface.
No detector responsivity, coherence or stray light is implicit.

For candidate f, the signed objective (1−f)N−fD uses opposite cell
endpoints inside and outside the group, with a single polarization
allocation. The minimum and maximum are decreasing in f when total
transmission stays positive. Bisect each zero on [0,1] for 48 steps.
Keep the outward bracket endpoints subject to floating-point error.
Shared-state witnesses describe the enclosing table. Optical and
manufacturing errors can remain correlated across rows.

In `python examples/oxide_rays.py` the synthetic two-line result is
0.223393–0.814810. Check both roots of
(0.3−0.5f)²=0.24²(1−f)²+0.12²f². In
`python examples/transported_pump.py` add 1 W at 650 nm to 1 W at
532 nm. Assuming a common state at both wavelengths, the 532 nm
fraction is about 2.4755–6.1857%. Replay both endpoints in the cone.

分子和分母须使用同一偏振分配。两条谱线共用入射偏振态是额外条件，
不同光源一般不能直接采用。分母可能为零时不报告比例。这里是进入
基底的光功率占比，不包含探测器量子效率和杂散光。
