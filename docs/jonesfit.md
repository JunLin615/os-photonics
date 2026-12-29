# Interferometric Jones estimate / 相移干涉测 Jones 矩阵

```python
from os_photonics import solve
q = solve({"task":"examples"})["jonesfit"]
print(solve(q)["result"]["singular_range"])
q["observations"][1]["scale_W"] = [-2e-12, 0]
print(solve(q)["result"]["holdouts"])
```

One deterministic passive two-polarization port at one wavelength,
with exp(−iωt), fixed illumination direction and aperture. Specify
incident and exit power bases, reference planes and propagation sense
in frame. Require a common calibrated phase origin and stationarity.
Independent intensities or independently reset reference phases cannot
recover this matrix. Use [Mueller measurements](mueller.md) for
depolarization.

For each observation specify a unique id, split, known complex scale_W
as [real,imaginary], and [phasefit](phasefit.md) frames in watts.
The scale is incident amplitude times conjugate reference amplitude
including the known reference phase at step zero. At commanded phase
t the balanced signal is

    b + 2 Re(scale_W · analyzer† J incident · exp(−it)).

Use four fit rows with incident and analyzer indices 0,1 in all
combinations. Each quartet can have a different constant additive
offset. Use normalized complex Jones vectors in holdout rows, up to
28 checks. No unknown gain, spectral averaging or phase drift.
Each scalar projection has magnitude at most one by passivity, so
the magnitude of scale_W bounds the cross term.

Keep real and imaginary intervals even if an individual element
phase is unresolved near zero. Divide complex cross terms by scale_W.
center is the transformed box midpoint. envelope lists real then
imaginary ranges, ordered by output row and input column. For linear
holdout predictions enumerate the 256 original corners, preserving
the rotation of each calibrated complex interval. A convex operator
norm is bounded above by its largest corner value. Bound it below by
the center norm minus the maximum Frobenius perturbation.

passive_cover concerns this port only. An overlap does not prove
joint feasibility. passivity_unresolved means the box crosses the
unit threshold. nonpassive rules out the passive model within the
supplied assumptions. An unresolved held-out measurement does not
modify the fit.

合成例为主轴旋转 45° 的衰减延迟片，两主值为 0.8 和 0.4i。
基底为功率归一的正交偏振，按输入列、输出行排列。四个投影各有
独立的恒定差分零偏，使用同一相位原点和已知复标度。最大奇异值
范围约 [0.79434,0.80402]，包含 0.8。留出输入 (1,i)/√2，
检偏 (1,−i)/√2，复标量为 0.2+0.4i。把一个通道参考反号，
四个元素的强度不变，但留出交叉量虚部至少差 0.788 pW。
各通道分开测功率或各自重置相位时不能使用此反演。误差覆盖仅限
给定相移和差分功率硬界，未包含标度误差或相位漂移。

## Two measured outputs / 两路输出的联合功率

Run `python examples/jones_pair.py` for a synthetic absorbing crystal
and a direct Poynting check at the recovered peak input. Add other_port
with a distinct frame, its own observations and common_reference,
same_input_basis=true and orthogonal_output=true. The incident basis
and its relative phase must match. An overall phase per port cancels
in the energy test. Do not use independent port phases to predict
subsequent coherent recombination.

Vertically stack the two matrices. The nominal peak and trough are
eigenvalues of the 2×2 Gram matrix. Bound both singular values using
the center values plus or minus the joint Frobenius radius, then square.
nominal_peak_input maximizes the center response. It can be nonunique.
Uncollected power may enter other ports or absorption. These ranges
do not establish a unique dissipation model.

For two identical maps with first row [0.6,0.6i] and second row zero,
each separate squared norm is 0.72 and either basis input also gives
0.72 total. Yet (1,−i)/√2 gives 1.44 total and exposes the inconsistency.

两路必须是互相正交且不重复计功率的输出，使用相同入射功率基和
相对相位。各自的整体相位不影响功率判据，不能直接用于相干合束。
合成晶体例从切向电场转换到法向功率波，在入射端和出射端都固定
x、y 顺序。测试另构造两路相同的 [0.6,0.6i] 行，两个基态总功率
均为 0.72，圆偏振入射却达到 1.44，因而与无源假设不相容。

## Complex scale calibration / 复标度的标定误差

Optional per-row calibration supplies source, magnitude=[g₀,g₁] with
0<g₀≤1≤g₁, and phase_rad, the nonnegative bound on a fixed phase
offset. Actual scale is nominal scale_W times g exp(iδ). These errors
are common to all phase steps of the row. Step errors remain separate.
This does not model a drifting oscillator or an unknown polarization
basis. The common_reference declaration is still required.

The passive projection bound gives a cross limit g₁ |scale_W|. After
division by the nominal scale the magnitude of the error is at most

    max over g in {g₀,g₁} of sqrt((g−1)²+4g sin²(min(π,phase_rad)/2)).

This is records[].drift. Add the disk radii to element bounds and their
Euclidean norm to the singular-value budget. In a holdout, weight the
fit disks by absolute input and analyzer components and add the reference
disk for the actual passive projection. Ignore cross-channel correlations
conservatively. The conditional passivity assumption is necessary for
these bounds. A failure challenges the supplied model and calibration
together.

每个通道允许一个固定复增益误差，需保留标定来源，幅度倍率区间含 1。
在例子中将一个参考标度反号，允许 ±1% 幅度和 0.05 rad 相位偏差，
圆偏振留出仍有约 0.737 pW 虚部缺口。把相位限放至 π 后，
该反例不再能被排除。不能据此认定参考正确。

### Joint count budget / 联合计数预算

For a fixed experiment with a common pair of detectors, add top-level
`counting={"model":"poisson","alpha":0.01,"qe":[0.8,0.6],"source":"ideal pair"}`.
Use the raw photoelectron frames in [phasefit](phasefit.md) for every
channel. The wavelength comes from the specimen request. Replace
balanced_W and error_W with seconds, plus_e and minus_e. The simultaneous
failure probability is at most family_alpha under the specified Poisson
marginals and deterministic bounds. Allocate equal shares to all declared
channels including the other port and holdouts, then across each frame,
detector and tail. No independence between channels is used. No allowance
for detector drift, non-Poisson read noise or adaptive stopping.

运行 `python examples/jones_pair.py`。两端口共八个通道，等功率参考，
用理想分光器两臂的期望光电子数取整做合成输入。每帧入射 1000 光子
不能确认被动性，增至一千万可覆盖被动范围。两档分别预设 1% 风险。
此例检验区间宽度和真值覆盖，未模拟重复实验的频率。

### Receiver power / 接收功率

Optional probe_stokes_W is one known incident [I,Q,U,V] in W in the
same power basis, with xy entry (U+iV)/2 as in [stokes](stokes.md).
For a resolved matrix, probe contains the predicted total port power.
Read first.probe and second.probe separately in a paired fit.
Inspect the fit status before use. Inconsistent calibrations or failed
checks invalidate the model even when numbers are returned.

Write P(J) = tr(J C J†) for unit-trace incident coherency C. On the
original calibrated box take the largest corner power. For a lower
bound minimize the tangent P(J) − P(J−center) at those same corners.
Adjust the square roots for the calibration disk budget times the
square root of the largest eigenvalue of C and restore incident power.
This uses one common matrix across polarization components.

固定入射态只用于预测，不改变拟合。上述示例用 [2,0.3,−0.5,1.4] W
与斜入射晶体直接求解对照。在内置合成例中，[2,0,±2,0] W
分别给出 1.28 W 和 0.32 W，非偏振 2 W 给出 0.80 W。
只适用于原测量方向、波长与端口，不外推光谱或空间分布。

## Single-port exchange / 单端口离线交换

```sh
python examples/jones_pair.py probe.json
python -I os_photonics/jonesmodel.py < probe.json
```

The exporter needs the installed package. The receiver script uses only
the standard library. Supply a new filename. For your own jonesfit result,
call os_photonics.jonesmodel.compact(result, evidence=..., port="second").
Omit port for a single fit. Retain a local record linking evidence to the
original request, calibration and implementation revision. The compact
file contains the fitted matrix and provenance labels. Inspect those
labels before sharing. It omits the raw frames.

Schema os-photonics/jones-estimate/1 carries one 2×2 center with an
absolute Frobenius radius. Require passive_cover for export. It need not
have independent holdouts, so check holdout_count. Match wavelength_nm
and the complete frame string including angle, aperture, orientation,
power axes and reference planes. Uncovered input returns [0,I]. No
interpolation, phase between different ports or coherent concatenation.
family_alpha applies to the original family of count frames, not to
a collection of separately fitted models. Null means deterministic inputs.

With unit analyzer a, power is a† J C J† a. Omit analyzer to take
the trace. The predicted square-root power shifts by at most the matrix
radius times sqrt((I+sqrt(Q²+U²+V²))/2). This follows from the triangle
inequality applied to J times the square root of the coherency matrix.
Intersect with [0,I]. Compression may widen bounds. Analyzer settings
and incident Stokes vectors are assumed exact.

上例输出透射端口的合成估计和已知入射态。保留拟合来源、测量基、
联合计数风险与误差半径。不要将不同相位原点的端口相干相加。
接收端可在 probe 中加单位复检偏向量 analyzer。圆检偏器 (1,±i)/√2
对应 (I∓V)/2，示例以晶体正向 Stokes 解独立核验。模型只对原几何
和原波长有效，标签必须准确，程序无法检验实际仪器是否已对准。

### Incomplete source polarimetry / 未完全测定的入射偏振

In the standalone probe replace stokes_W with polarimeter supplying
limit_W, evidence and 1–16 readings. Each reading gives a calibrated
passive analyzer response [I,Q,U,V] coefficient row, interval_W for its
mean and saturated=false. All sample the same incident state and geometry.
The intervals are simultaneous hard bounds. Detector counting risk of
the original Jones fit does not cover these extra measurements.

For incident Stokes vector s divided by limit_W, 0≤s₀≤1 and
‖s₁:₃‖≤s₀. For any multipliers t subtract the weighted analyzer
rows from the desired power row cost to give a residual r. A valid
upper bound is the sum of the signed upper supports of all measurement
intervals divided by limit_W, plus max(0,r₀+‖r₁:₃‖). Apply to both
signs of cost and return the multipliers in reading order. Coordinate
search may be loose. Overlap does not certify feasibility. A negative
gap excludes the input assumptions. Finally widen square roots by the
matrix radius, square and restore watts. No unique source is assumed.

单位矩阵合成例中，1 W 入射上限，水平、垂直、45° 三路均读到
0.5 W。左右圆偏振都符合，圆检偏接收可从 0 到 1 W。加入响应
[0.5,0,0,0.5] 的独立监测，读数区间 [0.89,0.91] W 后，接收范围
相应缩小。只有确定性界已包含仪器误差时才能使用。运行
`python examples/jones_pair.py` 复算。
