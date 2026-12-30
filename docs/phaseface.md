# Triangular phase screen / 三角相位面

Use solve({"task":"examples"})["phaseface"] as a starting input. Supply
source, positive vacuum wavelength_nm, receiver_uv as in [pupilheat](pupilheat.md)
(CCW nonoverlapping triangles on the unit square, 128 faces maximum),
one signed **unwrapped** opd_nm per vertex (up to 10000 wavelengths)
and up to 1024 distinct integer orders [m,n], each index within ±10000.
The origin is the lower left in the supplied u,v chart. No axis flip.
With time factor exp(−iωt), increased optical path gives positive phase.
Convert signed normal displacement to OPD before submission, including any
reflection factor and propagation geometry.

For uniform scalar illumination with full-square power one, amplitude
[real,imag] is the integral over covered area of

    exp(2πi [OPD(u,v)/λ − m u − n v]) du dv.

Interpolate path linearly over each face. The exponential average is twice
the difference of two adjacent segment averages divided by i times the
largest phase span. Near coincidence (span ≤0.25 rad) integrate the
Taylor series through degree 14 about the middle vertex. Independent tests
use separable sinc integrals including a ramp exactly matching a receiver.

power is squared modulus for zero field outside coverage. Parseval gives
covered_area as total over all integer modes. unselected_power is the
remaining power after listed modes, subject to roundoff. If missing field
has modulus at most one, any completion changes each amplitude by at most
the missing area. full_power_interval applies this bound separately.
These scalar orthogonal projections do not model vector diffraction,
propagating-order cutoffs, or flux at any physical port.

合成样例中心光程为半波，其余四角为零。均匀照明下归一光程
t 的密度为 2(1−t)，0≤t≤1。零级复振幅为 4/π²+i 2/π，功率约
0.56954。只保留平均光程会把该功率高估到 1。

双包运行 examples/area_heat.py 可把热网络温升线性映射到另一块
归一化相位面。规定每 K 增加 200 nm 光程，沿用相同的 u,v 节点，
独立探测光均匀照明，波长 633 nm。零级约 0.68749。这个比例来自
规定映射，未求真实材料系数、相位面变形或亚波长传输。

## Rectangular time exposure / 有限曝光

```python
from os_photonics import solve
q = solve({"task":"examples"})["phaseface"]
q["orders"] = [[0,0]]
q["opd_nm"] = [[633*f*(u-.5) for u,v in q["receiver_uv"]["vertices"]]
               for f in [0,2]]
q["exposure"] = dict(times_s=[0,2],window_s=[1,2],clock="synthetic common",
                     interpolation="linear",theta_rad=0,rate_e_s=1000)
print(solve(q)["result"])
```

Supply a row of signed unwrapped OPDs per timestamp on a common calibrated
clock. Linear interpolation explicitly prescribes the motion between samples.
The pupil must cover the square. Missing coverage, unknown motion or excess
work yields unresolved. Use relative seconds close to the shutter and keep
phases well resolved in floating point.

Each order is a separate experiment with unit reference amplitude in that
receiver, equal input arms, fixed phase step θ and a linear detector.
For instantaneous projection A and N = rate_e_s × exposure duration,
expected_e gives N times the averages of (1+|A|² ± 2 Re(exp(iθ) A))/4.
The orthogonal signal contributes rejected_e = N (1−mean_power)/2.
These three channels sum to N. No shot noise, saturation or clock error.

Clip every linear interval to the shutter. D is the range of nodal phase
changes including zero over each clipped interval. Every amplitude term
has phase change bounded by D. Each term of power uses a difference of
two such changes, also bounded by D since both lie in the same range.
Use P subdivisions so D/P ≤ 0.5. The four-point Gauss remainder on each
normalized panel is at most (4!)⁴/(9 (8!)³) (D/P)⁸ by the eighth derivative
bound. time_error_bound sums these by duration for mean complex amplitude
and mean power, excluding roundoff and modeling error.

合成斜坡每秒增加一波，零级瞬时振幅 sin(πt)/(πt)。0 至 2 秒内，
平均振幅约 0.225706，平均功率 0.237485。中点取样会得到零，
平均振幅的模平方也只有约 0.05094。单看 1 至 2 秒，平均振幅
为负，两个端口预期电子数依次约 186.85、324.93，另约 488.22
落在正交模式。tests/phaseface.cjs 用独立 Simpson 积分核对。

## Bilinear cells / 矩形双线性插值

To preserve a rectangular Q1 field, replace receiver_uv.triangles with
receiver_uv.cells. Each cell lists vertex indices from bottom left in
counterclockwise order. Supply up to 64 axis-aligned rectangles subject
to the same area and nonoverlap tests. Both static and moving paths
accept cells. The validation split checks geometry only. OPD within the
cell is the tensor product interpolant, including the mixed u v term.

```python
q = dict(task="phaseface",source="synthetic twist",wavelength_nm=633,
         orders=[[0,0]],opd_nm=[[0,0,0,0],[0,0,12,0]],
         receiver_uv=dict(vertices=[[0,0],[1,0],[1,1],[0,1]],cells=[[0,1,2,3]]),
         exposure=dict(times_s=[0,.001],window_s=[0,.001],clock="synthetic",
                       interpolation="linear",theta_rad=0,rate_e_s=1e6))
print(solve(q)["result"])
```

Integrate the vertical phase ramp by sinc. In the horizontal direction
use four-point Gauss panels with phase variation ≤0.25 rad at both ends
of the vertical coordinate, hence at every intermediate height. The same
remainder formula as for time gives <9e−15 complex amplitude error for
a unit square and <1.8e−14 power error before roundoff. These spatial
terms are additional to time_error_bound. Above two million vertical
segment evaluations per call the spatial solver raises an error.

本例用四角数据保留混合项，平均复振幅约 0.99973733+0.01488466i，
平均功率约 0.99977015。用单条对角线分割并线性插值会改变光程分布。
[独立验证](piston.md)使用合成扭曲的时空矩，不推断未知的节点间运动。

### Matched intensity / 非均匀匹配光强

For complete rectangular coverage, receiver_uv.intensity specifies a
nonnegative relative **intensity** per vertex. Supply a single order.
The launch and receiver have the same magnitude profile. Their product
weights the exponential by bilinearly interpolated intensity divided by
its integral. A phase ramp in the receiver is still allowed. Different
weighted ramps need not be orthogonal, so unselected_power refers only to
the complement of that single normalized mode.

The vertical segment now includes the first moment of the complex
exponential. In the horizontal Gauss rule the panel span D is at most
0.125 rad. The derivative bound gains a linear-weight term. Relative to
maximum corner intensity the eighth derivative is bounded by D⁸+8D⁷.
Cell mean intensity is at least one quarter of the maximum. The normalized
spatial amplitude error from quadrature thus stays below 9e−15.

例如矩形四角按左下、右下、右上、左上的顺序给出 [0,1,1,0]，
归一化光强为 2u。坐标顺序应按输入网格核对。不能直接使用来自
另一程序的逐行四角数组。若强度随时间或模式失配而变化，需要另行建模。

### Base reversal on a support / 支承换向与曝光

Install Photonics 91acaa11263912c3aacb09893f0a392636669f63 and
Physics f4ec15c6d1d70a09b74d7668c99b73c2cf99751b from their checkouts.
Run `OPENBLAS_NUM_THREADS=1 python benchmarks/ramp_face.py /path/to/physics-pin`
from this checkout with both engines installed. The pinned Physics tree
provides benchmarks.base_critical. Run offline after installation.

Use 1% of its synthetic base acceleration ramps and mass-proportional
damping 216.83874299135/s. Take all signed nodal displacements from
the direct P1 tetrahedral trajectory. Independently project back onto its
end gauge as an ordering check. The optical surface is the **top**,
z=0.1 m, u=x/(0.2 m), v=y/(0.1 m). Use the original triangle diagonals.
A source and reference following the clamp look down along −z. In the
uniform scalar phase-screen approximation the reflection OPD is −2u_z,
converted from metres to nm. Ignore in-plane advection and local tilt
effects on irradiance.

For 633 nm and a common rectangular shutter [3.25,14.75] ms, compare
linear motion with 8, 32 and 64 steps per drive segment against independent
space-time Gauss integration of the dense mechanical trajectory. Repeat
with four and sixteen surface triangles. Compare both complex quadratures
and average mode power. The complementary electrons at π/2 plus rejected
electrons sum to 11500. Only conditional integration error is bounded.
Shared mechanical trajectory errors and spatial mesh changes remain separate.

使用合成基座加速度的百分之一，保留直接积分的带符号节点位移与原网格
三角形。光从上向下入射，参考随基座运动。端面弦读数只用来检查自由度
排列，无法还原顶面的瞬态形变。分开报告时间插值、固定历史的光学积分
和空间网格差异。不是实际支承材料或仪器的预测。

#### Mechanical interpolation / 力学时间插值

The replay also diagonalizes the same free mechanical system in the
mass metric. Each piecewise linear generalized force is a sum of ramps
starting at changes of slope. For a mode of angular frequency ω the
second derivative of its unit ramp response is its impulse response h.
The initial unit modal velocity gives energy 1/2. With nonnegative
damping this implies |h| ≤ 1/ω. Sum absolute slope jumps up to each
segment, scaled by 1/ω and absolute vertical mode shapes, to bound
each node's acceleration M.

A linear chord between exact samples l,r then has displacement error
at time t bounded by M(t−l)(r−t)/2. Integrate only the exposed portion,
average the vertex allowances with the actual P1 area weights and
multiply by 4π/λ. amplitude_allowance bounds the magnitude of the mean
complex difference. Twice that bounds the error in average mode power.
The budget assumes exact discrete matrices, ramp times and samples.
modal_opd_gap_nm compares two sampled histories and is a diagnostic.

On sixteen triangles the maximum discrepancy against independent dense
integration fell from 0.00183124 to 0.00002860 for 8 to 64 steps per
ramp. The mean mode power on four and sixteen triangles differed by
0.01360. These temporal checks cannot establish spatial convergence.

另用质量归一模态和各段斜率改变量核对端点光程。脉冲响应的能量界给出
每个节点的加速度上界。对快门与各时间段的交集积分线性插值余项，再按面元
权重平均。振幅界针对给定离散力学系统的精确样本，功率误差最多为其两倍。
原机械积分器、特征分解和网格误差仍须单独评估。

### Common shutter clock / 多窗共享钟差

```python
from os_photonics.phaseclock import balanced_shift

clock_case = dict(task="phaseface",source="synthetic constant phase rate",wavelength_nm=633,
    orders=[[0,0]],receiver_uv=dict(vertices=[[0,0],[1,0],[1,1],[0,1]],
                                  triangles=[[0,1,2],[0,2,3]]),
    opd_nm=[[0]*4,[633]*4],exposure=dict(times_s=[0,1],interpolation="linear",
                 rate_e_s=1000,theta_rad=0.,clock="synthetic exposure"))
params = dict(source="synthetic common shutter",offset_s=[0,.125],pieces=8)
first = balanced_shift(clock_case,[[0,.25,1]],**params)
coupled = balanced_shift(clock_case,[[0,.25,1],[.5,.75,1]],**params)

print(first["balanced_e"], coupled["balanced_e"])
```

Provide an exposure without window_s on a complete P1 triangular pupil
with one order. Each row [a,b,w] contributes w times the difference of
the two expected electron counts for [a+s,b+s] seconds. One unknown s
applies to **all** edges. The offset_s range requires full time coverage.
Only prescribed linear histories are accepted. Use up to four windows
and 64 shift bins. The sample counts and bounds have electron units.

Integrate each subinterval of the union of shifted edges once. The
derivative with respect to s is the weighted sum of instantaneous
endpoint rates. Combine coincident edges. Bound the slope of each rate
by rate_e_s times the largest vertex phase speed in the swept interval.
That bounds the curvature of the total, even for a piecewise linear
continuous phase with rate jumps. Pad the chord by curvature times
squared bin width divided by eight, plus endpoint time quadrature bounds.
This excludes spatial, timing model, shot noise and floating point errors.

单个快门的差分读数从约 159.15 个电子变到零。相隔半个相位周期的两个
快门共用钟差时理论和恒为零。八个偏移分段给出的保守范围约 ±0.767 个
电子。各窗独立取极值会虚增范围。历史不完整或未规定采样间运动时返回未决。

#### Support replay / 支承双窗读数

The pinned ramp_face.py replay uses [2,3] and [3.5,4.5] ms shutters.
Subtract the second balanced count from the first. A common offset lies
in ±0.3 ms. Compare the shared interval to independently variable offsets.
For checks at −216, +51 and +273 µs use the dense mechanical trajectory
directly. Add a separate interpolation allowance by integrating each
segment's maximum chord error over the union of possible times for each
window. The allowance is in electrons and conditional on exact knots.
These are simulated observations. No acquisition jitter law is inferred.

按固定参考相位 π/2 对两个差分通道计数作差，偏移共用。三个未参与分段的钟差
用力学密集输出及独立面积积分复查。另列精确样本条件下的运动插值余量。
不同快门若有独立抖动，不能直接使用共同钟差范围。

#### Nested surface samples / 嵌套面采样

The last JSON record of ramp_face.py keeps the same 3.25–14.75 ms
shutter and piecewise linear time history for the following comparisons.
Use differences in real and imaginary mean amplitude, mean mode power
and positive minus negative expected electrons, in that order.

1. Change the elastic solve from one to two divisions, retaining only
   the common signed OPD samples on the original four triangles.
2. Restore the additional fine samples on all sixteen triangles.
3. As a null control, resample the restricted P1 surface onto the
   refined mesh. Each child lies inside one parent. The integral should
   stay unchanged even though the integration mesh changed.

For step 2, absolute phase residuals at space-time nodes bound the
pointwise phasor error by convex interpolation. Integrate their linear
envelope, using triangle vertex means and trapezoids clipped at shutter
edges. The resulting bound applies to the complex mean change. Double
it for mean power or multiply by incident electrons for balanced counts.
It covers this transfer alone. Time, floating point and continuum
elasticity errors require separate checks. The decomposition depends on
the choice of intermediate samples.

同一快门、同一时间插值下，先保留共有顶点更换力学解，再补回细网格的有符号光程差。
另将粗面原样细分，核对读数变化接近零。节点相位残差绝对值的时空积分给出
后一步的振幅变化上界。该分解依赖中间采样方式，两级网格仍不足以证明连续体收敛。

For [the synthetic run](https://github.com/JunLin615/os-photonics/actions/runs/52642866331),
the changes were −127.141 and +230.432 expected electrons. Reporting
only the net +103.291 would hide the cancellation. The null remesh
changed the count by less than 2e−12 electrons.

### Inverting a common shutter offset / 共同钟差反演

Use `os_photonics.phaseclock.clock_candidates(device, frames, offset_s,
gain=[g0,g1], bias_e=[b0,b1], source=..., pieces=32)`. Supply the same
device as balanced_shift. Give 2–8 records containing window_s, integrated
balanced_e (plus minus negative port, in electrons), absolute error_e
and saturated=false. The readings share one positive gain g and one
additive readout bias b per frame. The bias in electrons is independent
of exposure duration. Subtract duration-dependent dark current first.
The optical history, rate and reference phase are assumed known.

Within each bin let f denote the **common** fractional shift. Replace
each ideal count by its endpoint chord A + D f with symmetric padding d
from the curvature bound and maximum endpoint quadrature allowance.
For observed y ± e, the lower and upper constraints on b become

    y−e−g(A+d)−D u ≤ b ≤ y+e−g(A−d)−D u,    u = g f.

Compare every lower plane with every upper plane, including bias
limits. Clip the polygon in (g,u) starting with 0 ≤ u ≤ g over the
allowed gain interval. Since g > 0, the extrema of u/g on each edge
occur at its endpoints. Return the resulting shift and gain projections
for each surviving bin. Their Cartesian product can include incompatible
pairs. Individual chord errors need not be simultaneously attainable.
Pad each pair by 1e−12 times the largest contributing count magnitude
or one electron as a numerical precaution. This is ordinary floating
point. Recheck candidates with finer bins or an independent shutter.
An empty set contradicts the supplied assumptions. It cannot diagnose
which assumption failed.

For half-period-separated shutters in a constant rate fringe, the ideal
counts cancel exactly. Assigning 62 and 88 ms offsets in a single
[60,90] ms bin puts both observations inside their separate intervals.
The common fractional shift rejects this pair at fixed unit gain and zero
bias, even with 0.01 electron uncertainty on each synthetic observation.

用 tests/smoke.py 中的解析匀速相位对照复算。四个快门相隔四分之一周期，
每窗积分八分之一周期。真实合成偏移 83 ms，增益 1.17，每次读出偏置 −23 个电子。
所有快门共用增益和偏置。输出为可能区间，未得出唯一时标。缺少时间覆盖、
采样间运动未知或饱和状态不明时保留未决。

#### Predicting a later frame / 留出另一帧

In the two-division replay, synthesize four balanced readings from
dense mechanical motion, with 51 µs clock error, gain 1.04 and bias
−6 electrons. Allow ±300 µs, gain 0.9–1.1 and bias ±25 electrons.
Use a 0.1 electron reading tolerance plus the per-window interpolation
allowance multiplied by the maximum gain. For each surviving shift bin,
subtract each training reading from the unknown fifth reading to remove
the common bias. Bound the count differences with the bin's gain range
and both shutters' count limits. Intersect the four ranges, then combine
across bins. Only then compare with the independently generated 13–14 ms
reading. Per-window errors can be correlated. The bounds permit either
sign for each error. These controls assume the same discretized support,
exact mechanical knots and fixed exposure durations.

四窗拟合后单独预测 13–14 ms 窗的差分读数。用读数差消去共同偏置，
保留每个时段的增益范围和各窗运动插值误差。只检验此合成模型内的预测，
未把力学离散、探测器噪声或漂移归因于钟差。

#### Joint readout prediction / 联合预测读数

Pass predict_window_s=[start,end] to clock_candidates. Each surviving
bin then includes prediction_e for a fifth (or otherwise unused) shutter
with the same gain and bias, before additional readout uncertainty.
For each point (g,u) in the clipped region change coordinates to (u/g,1/g).
A lower or upper bias plane a−hg−mu becomes a/g−h−m(u/g) after division
by g. Reuse the [active background constraints](walkoff.md) to bound the
new chord plus bias in these coordinates. This preserves the calibration
correlations. Include the new exposure's own chord error, and keep the
union over bins. A shutter outside the time history is unresolved even
when all the original readings were covered.

将未参与拟合的曝光窗传给 predict_window_s，按每个可行时段保留 prediction_e。
联合投影考虑增益、偏置、钟差之间的约束，预测额外的读出噪声要单独计入。
测试用恒定相位速度解析积分检查留出窗与时间覆盖不足的情况。

The moving-support replay compares both projections on the same
withheld window. Add the 0.1 electron tolerance plus the temporal
interpolation allowance to the joint bounds. Check the dense-trajectory
reading against the union before comparing its hull width to the
independent difference bounds. Neither projection estimates mesh error.

同一条力学轨迹上同时输出逐窗作差的范围和联合投影范围。对留出窗加入相同的读数与
插值余量后检查区间并集是否覆盖独立积分，再比较总包络宽度。
