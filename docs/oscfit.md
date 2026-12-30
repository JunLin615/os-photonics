# Passive dispersion from index samples / 被动色散拟合

Use `from os_photonics import solve` and `solve({"task":"examples"})["oscfit"]` for the synthetic input. Supply a source, material_id, kind (synthetic or measured), fixed positive epsilon_inf and 1–8 line centers (resonance_nm) with positive gamma_over_omega0. Each distinct vacuum wavelength_nm has real n, nonnegative extinction k, independent positive sigma_n and sigma_k, and split fit or holdout. Keep validation inside the fit interval. At most 512 rows.

For exp(−iωt), each susceptibility is f/(1−x²−iγx), x = resonance_nm/wavelength_nm. Fit f ≥ 0 by enumerating active sets with reorthogonalized QR. Whiten complex permittivity errors through the inverse local derivative 1/[2(n+ik)] and the two index uncertainties. linearized_chi2 is approximate for small errors. A relative pivot ≤ 1e−9 flags an unresolved basis. The pivot is order dependent and does not certify parameter uniqueness.

Evaluate exact index residuals separately on both splits. Only when both largest absolute normalized components stay within max_fit_z and max_holdout_z can material be passed as layer n to film. Zero strengths give a constant index. The supplied rounded synthetic rows recover 0.71999953 and 0.04000021. No extrapolation, correlated uncertainty model or validation against real data.

固定共振位置、阻尼及背景介电常数，以非负强度保证被动性。拟合和留出数据使用不同波长，分别核对折射率和消光系数的标准化偏差。留出值不参与拟合，超过限值或基底退化时不发布材料。样例来自合成数据，不能据此推断真实材料或拟合唯一性。

## From bulk samples to a beam / 从材料到光束

Run `python examples/index_witness.py` after installation. The Python function
`os_photonics.index_csv.read_index(path, source=..., kind=..., material_id=..., instrument=..., wavelength_unit="um")`
takes UTF-8 CSV with columns wavelength,n,k,sigma_n,sigma_k,split and nm or um wavelengths.
It returns input fields for oscfit including raw SHA-256 and line numbers.
Preserve the echoed request with the resulting material to keep these details.

Separate synthetic transmission data from a single-layer characteristic matrix constrain
thickness between 100 and 140 nm. Two independent held transmissions test the result.
A new 1 W beam combines 532 nm s at 47° and 580 nm p at 38°. For each input uncertainty
the script refits both stages at ±0.2σ and ±0.1σ and checks stability of the root sum of
squared sensitivities by source. The combined estimate assumes independent input errors,
one continuous interior optimum and fixed oscillator locations, damping and background.
It excludes model discrepancy, systematic instrument offsets and noise in the new beam.

独立合成见证片用于反演膜厚，材料及透射谱各自有未参与拟合的留出样本。逐项扰动输入后重新反演膜厚，保留材料误差和膜厚补偿的相关性。结果是局部一阶标准不确定度，不是制造公差保证。

## Bounded line search / 共振位置与阻尼搜索

The fixed inputs also serve as initial values for an optional nonlinear
search. Set search.parameters to a list of coordinates. Each needs
a field, a positive increasing range including the initial value and,
except for epsilon_inf, a zero-based line. Supported line fields are
resonance_nm and gamma_over_omega0. max_iterations inside search defaults
to 30. Leave search out to preserve the fixed-basis solve.

Run `python examples/index_witness.py`. Its first output fits the
background and four line parameters. Starting centers 332 and 645 nm
move to 339.99892 and 649.99981 nm. Strengths become 0.720014 and
0.0400003. The subsequent uncertainty calculation still holds centers
and damping fixed at the original nominal model.

At each nonlinear evaluation re-solve nonnegative strengths by QR.
Numerically differentiate the resulting weighted residuals with steps
of 10⁻⁵ of the parameter ranges, taking one-sided differences at a bound.
Solve damped normal equations, clip the proposed coordinates and accept
only strict decreases. search.history lists accepted objective values,
starting at the initial fit. Check the stopping reason, bound_indices
and inactive_lines independently of the two residual gates. An inactive
line contributes no information about its center or width. Changes
in active set can make the projected objective nonsmooth. Require
more real fit components than unknowns and cap the dense search budget.
These conditions do not establish uniqueness. Try alternate starts
before interpreting line parameters. Holdout data do not enter this search.

可选 search 以固定模型参数为初值，内层每次重新求非负振子强度，外层
通过阻尼最小二乘调整给定区间中的参数。留出数据只用于最后校验。
检查终止原因、落在边界的坐标和零强度振子。小步长或拟合通过均不能证明
参数唯一，示例是合成数据。

## Oriented resonances / 定向振子

```sh
python -m os_photonics < examples/directional_fit.json
```

For `observable: "projected_epsilon"` supply a real projection direction u
on each row and a real axis aⱼ for each fixed line. Normalize both.
The datum epsilon is the complex pair uᵀ εᵣ u with independent positive
real and imaginary scales sigma. This requires a directional relative
permittivity already obtained by an appropriate characterization model.
It is **not** in general the square of a measured modal index or an
ellipsometric ratio. All coordinates are laboratory Cartesian vectors.

Fit nonnegative strengths to ε∞ + Σ (aⱼ·u)² χⱼ. Projected errors are
linear in strengths. The same active-set QR solves the two spectral
models. Only fit rows enter the solve and rank test. Fixed positions,
widths and axes are assumptions. Holdout wavelengths stay within the
fit range. The observable does not support line search. A deficient
basis, no active line or a failed residual gate produces no material.
On acceptance use result.material as oriented_lorentz in [oblique](oblique.md)
or [cubewave](cubewave.md). Terms with zero strength are omitted.
The residual test alone cannot establish uniqueness or a noise model.

两项合成共振同在 550 nm，轴为 [1,1,0] 和 [1,−1,0]。只取 x、y
方向，两列完全相同，无法分辨强度。增加沿第一轴的观测后得到
0.08 和 0.02。沿第二轴的 580 nm 留出行只检查结果。人为增加
0.005 的虚部会阻止输出材料，拟合强度不变。安装回放在空气中取
200 nm 均匀板，法向入射，单独计算两个本征偏振的复反射系数，
半差应等于交叉偏振反射振幅，约 −0.059752+0.007503i。

### Two-line ambiguity / 双振子多解

For two lines, component_bounds additionally treats each fit scale times
max_fit_z as a **hard absolute** tolerance, conditional on the supplied
directions, line shapes and background. Positive imaginary response
bounds each visible strength from above. Clip the nonnegative box by
all real and imaginary fit strips. Invisible terms or unsuccessful
numerical clipping can return unresolved. This floating-point check
is not an interval-arithmetic certificate. No probability coverage is
implied. A deficient fit can return useful bounds without a material.

```python
from os_photonics import solve
from pathlib import Path
import json
q = json.loads(Path("examples/directional_fit.json").read_text())
for rows in (q["observations"][:2]+q["observations"][3:], q["observations"]):
    result = solve(dict(q, observations=rows))["result"]
    print(result["status"], result["component_bounds"]["holdout"][0]["components"][1])
```

Output components are real then imaginary. range gives the two extrema
and strengths contains one pair of strengths for each. Different extrema
may need different pairs. Holdout measurements do not constrain the box.
The function evaluates holdout **directions and wavelengths** on its vertices.
It does not bound nonlinear film reflectance from their component limits.

仅 x、y 标定时，第二振子的 580 nm 方向观测虚部可在约
0–0.495497 之间。增加第一轴标定后，留出预测范围缩至
0.098753–0.099347。即使已知最小二乘解，预测区间仍可能比单条观测
误差宽。安装检查将各端点代回复介电常数的实部、虚部。

### Signed cross observations / 带符号交叉观测

Within projected_epsilon, an optional real field_axis v changes a row
to uᵀ εᵣ v, with u from projection. Both lab vectors are normalized.
The background is ε∞ u·v. Each line contributes (u·aⱼ)(v·aⱼ) χⱼ.
An off-diagonal imaginary component may be negative in a passive
material. Nonnegative strength caps are taken only from inequalities
with a nonnegative normal. Without such caps the auxiliary bounds can
be unresolved even when a fit succeeds. Exchanging the two axes is
equivalent here because this model is reciprocal.

用下列行替换 directional_fit.json 的第三条观测，保留原留出行。
对应 −εₓᵧ，虚部 −0.3 等于 −(0.08−0.02)/(2×0.1)。
若忽略方向改成 +0.3，两项强度交换，留出不通过。两个假设的
法向交叉偏振反射功率相同，复振幅符号相反。不能从强度读数
凭空赋予符号。

```json
{"wavelength_nm":550,"projection":[-1,0,0],"epsilon":[0,-0.3],"sigma":[0.0001,0.0001],"split":"fit","field_axis":[0,1,0]}
```

### Power observations on a plate / 直接使用检偏功率

```sh
python -m os_photonics.crystal_analyzer < examples/crystal_analyzer.json
```

Use `os_photonics.crystal_analyzer.compare(case)` to challenge a specified
oblique stack using measured or synthetic **reflected watts**, without
first inferring tensor components. The input unit Jones vector is [p,s].
In the reflected arm p has positive tangential x, s is +y. A linear
analyzer rotates from p toward s at analyzer_deg plus one common unknown
offset within offset_deg. parallel and leak are power transmissions.
Use dark-corrected range_W and unsaturated, synchronized exposures.
All angle values are degrees. incident_W is total power in the input
mode. Source power and input state are assumed known per reading.

Convert the tangential reflection matrix to unit-power amplitudes
with diag(1/cos θ,1) on the left and its inverse on the right.
Each detected power is a constant plus a sinusoid of twice the
analyzer angle. Intersect all calibration arcs, then find the range on
each holdout using endpoints and stationary angles. Test all holdouts
with one offset. The status compatible means at least one modeled
offset fits, not that this stack is unique. Comparisons near tangency
are subject to floating point error. No angular spread, unknown
retardance, depolarization or spectral blur is included.

合成输入为 580 nm、1 mW、法向 p 入射。检偏器零点误差 ±2°，
平行及正交功率透过率 0.90 和 0.01。0° 和 90° 的校准读数不能
区分两种轴镜像。45° 留出预测分别约 15.159–15.347 µW 与
2.963–3.151 µW。仅前者与给定读数相容。即使两次留出功率
分别与校准区间有交集，也可能需要互斥的偏移角。

### Elliptical polarization and finite spectra / 椭圆偏振与多谱线

A reading may specify a known ideal retarder before the analyzer:
`"retarder":{"axis_deg":0,"relative_phase_rad":1.5707963267948966}`.
The first axis is (cos β,sin β) in the reflected power basis.
The perpendicular (−sin β,cos β) receives exp(+iδ). Signed phase
and the actual wavelength dependence must be supplied. No plate loss
or extra reflections are included.

For an incoherent mixture, move wavelength_nm, incidence_deg,
incident_W, jones and any retarder into 1–32 components per reading.
Each incident_W is an absolute modal power. Sum reflected I,Q,U in
watts after the component's retarder and before comparing a single
analyzer reading. The same analyzer and registration apply to all
components. This assumes common transverse axes, coplanar rays and
no intercomponent interference.

以空气至 1.5 玻璃的单界面为例。法向入射 1 mW，反射 40 µW。
两种相反圆偏振通过固定线检偏器均为 18.2 µW。加入上述相位片，
45° 检偏得到 0.4 或 36 µW，±2° 零点误差时暗读数上界
为 0.4 + 35.6 sin²(2°) µW。若两条谱线各占一半功率且旋向
相反，每条线均给定理想 π/2 延迟，总读数又为 18.2 µW。
安装回放使用这些解析值核对相位和非相干求和。

### One gain across the scan / 共用增益标定

Optional `"shared_gain":[0.8,1.2]` permits one positive multiplier on
all reported powers after dark subtraction. The gain multiplies the
optical watts and does not change the stack energy balance. At most
32 rows. Require a strictly positive minimum response for each
sinusoid. A potentially dark channel returns unresolved. A changing
gain or independent unknown gains require a different model.

For powers fᵢ(θ) and intervals [lᵢ,hᵢ], one gain is feasible precisely
when lᵢ fⱼ ≤ hⱼ fᵢ for all i,j, including a unit response with the gain
prior. Each condition remains sinusoidal. A predicted reading at fixed
offset lies between envelopes of scaled ratios of sinusoids. Check
offset endpoints, crossings of gain limits, and all stationary ratios
(their derivative numerator is again a first harmonic). Holdouts are
jointly tested only after the predictions.

给 crystal_analyzer.json 增加上述字段，45° 留出读数范围变为
约 15.0285–15.4792 µW。输出两个端点各自对应的 gains 和
offsets_deg，复算时保持配对。若偏移固定为零、前两次读数
为 12–12.1 和 4–4.05 µW，各自存在可行增益，却没有共同增益。

### Two outputs of a lossless polarizing splitter

Each reading can select `port` equal to `transmitted` (default) or
`complement`. For simultaneous measurements repeat the same illumination,
retarder and command in both rows. If the first arm has intensity fractions
(parallel, leak), the second has (1−parallel, 1−leak) in the **same** axes.
A 90° change of command instead interchanges parallel and leak. Only for
parallel + leak = 1 do the two operations agree. Both arms must be calibrated
to a common power scale before using shared_gain. Unknown port losses,
missed beams or independent drifts invalidate this closure.

For 1 mW equally divided between p and s at the air/glass (n=1.5) Brewster
angle, only s returns, with 25/338 mW total. A 90° analyzer with (0.90,0.01)
routes 90% and 10% to the two outputs. With zero angular error, first-arm
readings from 0.99 to 1.008 times the nominal returned power imply a gain
of 1.10–1.12 and a second-arm interval of 0.110–0.112 times that power.
