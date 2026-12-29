# Cylinder near a dielectric half-space / 介质半空间旁的圆柱

```js
const run = require("./os_photonics/subcylinder.cjs")
const sample = {"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":0,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","diameter_cells":4,"tm_cell":"square"}
const r = run(sample)
console.log(r.status,r.scattering_nm,r.absorption_nm,r.substrate_shift,r.grid.total_bias)
```

A uniform nonmagnetic cylinder along y has radius R and center (0,−R−gap_nm)
in x,z. The substrate occupies z≥0. Use vacuum wavelength and lengths in nm,
passive absolute n or [n,κ], transparent background_n (default 1) and substrate_n.
Light travels toward +z with angle_deg from +z toward +x in (−90°,90°), unit
incident electric amplitude at the interface origin, exp(−iωt). TM (default)
uses impedance-scaled Hy, TE uses Ey. Multiply widths in nm by 10⁻⁹, y length
in m and incident irradiance perpendicular to the beam in W/m² for watts.
The scattered powers exclude the specular background beams.

圆柱沿 y 无限延伸，均匀非磁，半径 R，中心在 (0,−R−gap_nm)，透明基底占 z≥0。
真空波长与所有长度用 nm。输入被动绝对折射率 n 或 [n,κ]，上方介质折射率默认 1。
入射角从 +z 向 +x 计，界面原点处入射电场幅度为 1，时间因子 exp(−iωt)。
默认 TM 使用背景阻抗缩放的 Hy，TE 使用 Ey。截面宽度乘 10⁻⁹、沿 y 长度 m 和垂直入射
光束的辐照度 W/m² 得 W。散射功率不含背景镜面光。

## Reference / 参考解

Use cylindrical waves i^|l| J_|l|(kr) exp(ilθ) about the cylinder center,
with outgoing H^(1) replacing J for scattered waves. k is the host wavenumber,
m the substrate/host index ratio, d=k(R+gap_nm), q=kx/k, w=√(1−q²) and
v=√(m²−q²) on outgoing branches. For signed orders −L…L let a_j denote the
isolated [cylinder](cylinder.md) response of order |j|. Define h_l=(w+iq)^l
for l≥0 and (w−iq)^|l| otherwise. The interface reflects the outgoing
plane-wave spectrum back into the regular basis:

```
r = (w−v)/(w+v) for TE, (m²w−v)/(m²w+v) for TM
K_s = ∫ r h_s exp(2idw) dq/(πw)
c_l = drive_l + (−1)^l Σ_j K_(l+j) a_j c_j
```

The drive includes the incoming and Fresnel-reflected plane waves. Solve the
scaled complex system for repeated feedback. Compute absorption from individual
modal inward fluxes weighted by |c_l|². Independently integrate coherent upper
radiation, ordinary substrate radiation and supercritical substrate radiation
over their respective angle domains. Extinction uses −4 Re Σ_l drive_l* a_l c_l / k.
This solution shares cylinder coefficients and the Gauss rule of
[substrate2d](substrate2d.md). The surface coupling matrix uses no grid fields,
disk self-term or grid material assignments.

以圆心为展开原点，使用带符号阶数的柱波。k 是上方介质波数，m 为折射率比，d 是
无量纲圆心深度。通过上式把出射波的反射谱平移为正则柱波。激励含直达及镜面反射波，
求解缩放线性系统得到全部往返反馈。逐阶向内通量按 |c_l|² 加权求吸收。
另按角度积分上方、下方普通及超临界辐射。参考解复用 cylinder 的孤立圆柱系数和
substrate2d 的高斯积分节点，耦合矩阵不使用格点场、自项或格内材料分配。

Use 0.005 ≤ kR ≤ 3, d ≤ 10, 1 ≤ m ≤ 4 and the internal-size limits of
cylinder. order defaults to 12 (5–20). Base panels defaults to 6 (1–32).
Double panels and separately reduce the order by three. The doubly evanescent
tail ends at 2d (Im w − √(m²−1)) = 6L + 44. Normalize width changes and
balance by max(|extinction|, scattering + |absorption|). Above rtol (default
10⁻⁵) return unresolved. Near contact or resonances inspect higher orders and
individual channels. Neither the metric nor min_pivot certifies accuracy.

尺寸、折射率及数值范围如上。分别将面板数加倍、阶数降低三阶，比较各通道及功率闭合。
归一化误差超过 rtol 时报告 unresolved。贴面和共振情况需另查更高阶及弱通道。
该指标和最小主元不保证误差上界。

## Bias separation / 区分物理变化与网格误差

substrate_shift compares with an isolated cylinder. Optional diameter_cells
(2–11) selects a center-filled square grid and calls substrate2d with the
same gap. Only compare converged results. For the target circle T, numerical
grid G, and equal-grid-area circle A at the same surface gap,

```
total_bias (G−T) = area_shift (A−T) + remainder (G−A)
```

A changes both radius and center height. Its contribution is a sensitivity,
not a unique separation of area error. The remainder includes staircasing,
contact geometry, sampling and numerical error. Omit diameter_cells to skip
all grid work. The reference applies to cylinders only.

substrate_shift 为基底存在与否的物理差值。可选 diameter_cells 生成格心法圆柱截面，
仅在相关计算通过时比较。等面积对照圆 A 保持相同表面间隙，因此半径与圆心高度同时改变。
该项反映面积变化敏感性，剩余项仍含阶梯边界、接触形状、采样和数值误差。
省略直径格数可只计算柱波解。本参考限于圆柱。

## Synthetic checks / 合成检验

Run `node tests/subcylinder.cjs`. A separate electrostatic image series
for touching TM illumination uses η=(ε−1)/(ε+1) with relative ε and
ρ=(m²−1)/(m²+1). The j-th induced dipole is proportional to η(ρη)^j/(j+1)².
At kR=0.0051 the absorption agrees within 0.015%. The weak-loss dynamic limit
integrates the standing-wave intensity over disk chords. The example at
532 nm gives scattering 16.304702 nm, absorption 4.030676 nm, substrate
shifts +2.493818 and +0.276745 nm. Raising L from 12 to 20 changes scattering
by 0.000000604 nm. Vary diameter_cells to reproduce the table.

测试含贴面静电镜像级数、弱损耗驻波弦积分、镜像入射、背景匹配和无损极限。
样例为 532 nm 有损圆柱，散射与吸收分别为 16.304702、4.030676 nm。阶数从 12 增至
20 时散射变化约 0.000000604 nm。改变直径格数可复算下表。网格偏差不单调。

| cells | Δ scattering nm | area shift scattering nm | Δ absorption nm |
|---|---|---|---|
| 3 | +10.02178 | +10.76549 | +1.35038 |
| 4 | −1.03700 | −1.52578 | −0.23896 |
| 5 | +2.50988 | +2.49691 | +0.32424 |
| 6 | +4.57677 | +4.87637 | +0.65624 |


## Angular polarimetry and power / 角分辨偏振与功率

```js
const beam = {"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":0,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","collection":{"na":1.4,"inner_na":1,"angles_deg":[0,30,55],"stokes":[1,0,1,0],"irradiance_W_m2":1000,"length_y_m":0.001}}
console.log(require("./os_photonics/subcylinder.cjs")(beam).collection)
```

Optional collection solves **both** incident channels. Top-level polarization
still controls the original single-channel reference and grid. Supply normalized
incident stokes [1,Q,U,V] (default unpolarized). Use p,s with s=+y and
p=s×k̂ on each ray, Q=|Ep|²−|Es|² and U+iV=2 Ep* Es (star means conjugate).
Time dependence is exp(−iωt). In particular p flips its x component for
upper-side detection. The diagonal far amplitudes Fp,Fs multiply this
coherency matrix with common power factor 1/(8πk), k in host nm⁻¹.
For substrate rays they include exp(idw) and the angular flux factors
2mv/(v+m²w), 2v/(v+w), respectively. Each ray's axes are mapped to the
same analyzer basis before adding Stokes values incoherently.

指定 collection 时同时解两个入射偏振。顶层 polarization 仍用于单通道结果和网格对照。
输入归一化 stokes 默认非偏振。按各方向的局部 p,s 基，s 沿 +y，p=s×传播单位矢量。
上方出射 p 的 x 分量反向，圆偏振符号按上式。远场幅度按通量归一化。
假定理想物镜逐方向将局部基转至共同分析器基，方向间非相干相加。

Use side "substrate" (default, normal +z) or "upper" (normal −z). Angle α
runs from that normal toward +x on either side. The 2D pupil accepts
inner_na ≤ n_side |sin α| ≤ na ≤ n_side with default inner_na=0.
Set inner_na to the host index to isolate supercritical power below.
angles_deg (≤512, strictly inside ±90°) samples the whole side independently
of the pupil. rays report Stokes widths per radian. stokes_nm integrates
over the pupil. width_nm is its first component and fraction divides this
by the polarized total scattering width on both sides (null for zero total).
ordinary_nm includes all accepted rays propagating in the host.
Optional positive irradiance_W_m2 and length_y_m together give power_W
and power_W_per_rad using the incident flux perpendicular to propagation.
The example gives 6.936193 nW, 16.3023% of scattered power. No finite-y
end effects, background beams, coherent imaging or optical losses are included.

side 可选下方 substrate（默认）或上方 upper，角度分别从 +z 或 −z 朝 +x 计。
二维孔径收集满足上式的两段角域，下限默认零。下方把下限设为上方介质折射率，
可单独收集超临界散射。angles_deg 最多 512 项，严格位于 ±90° 内，独立于孔径遮挡。
rays 按弧度给角分布，stokes_nm 为孔径积分，fraction 为所收功率占两侧总散射的比例，
总散射为零时返回 null。同时指定垂直于光束的辐照度和沿 y 长度，另得 W 和 W/rad。
样例收集 6.936193 nW，占总散射 16.3023%。忽略有限长度端部、镜面光、相干成像及光路损耗。

Inspect collection.status separately. Split the angle integral at the
critical angle and use a sin² endpoint map. Compare order reduction,
feedback-panel reduction and aperture-panel reduction separately.
Normalize the largest component change per sector by accepted width
and sampled changes by peak sampled intensity. Both channel solves and
the metric must pass. Weak components or unsampled angular structure
can have larger relative errors. Tests include exact homogeneous Fourier
sectors on both sides, full-side powers and an independent weak contact
line-dipole limit at 60° for both absolute intensity and relative phase.

请单独检查 collection.status。在临界角处分段并用正弦平方变换处理端点。
分别检查降阶、界面求积与孔径求积变化。按收集总宽度及采样峰值分别归一，
同时要求两个偏振解均通过。弱分量和未采样方向的相对误差可能较大。
测试含两侧均匀背景解析扇区积分、全角功率和 60° 贴面弱线偶极的绝对强度与相对相位。

## Coherent line illumination / 相干线束照明

```js
const solve = require("./os_photonics/subcylinder.cjs")
const fan = {"task":"subcylinder","wavelength_nm":532,"radius_nm":60,"gap_nm":20,"n":[1.5,0.02],"substrate_n":1.5,"polarization":"TM","beam":{"illumination_na":0.6,"na":1,"incident_W_per_m":0.001}}
console.log(solve(fan).accepted_W_per_m)
console.log(solve({...fan,beam:{...fan.beam,inner_na:1,na:1.4}}).accepted_W_per_m)
```

The optional beam object selects an open, finite-power angular spectrum
instead of a plane wave. Use pure TM or TE and the normal axis, omit grid
and collection. For unanalysed diagonal polarization average the two
powers at equal incident power. The two output polarizations are orthogonal.
The incident field has constant angular density on [−a,a] in the host
where a=asin(illumination_na/background_n), and zero outside. Use a ratio
from 10⁻⁶ to 0.999. The phase at the interface origin is
−k(focus_x_nm sin θ + focus_z_nm cos θ). Both offsets default to zero
and the focus distance from the origin times host k must not exceed 24.
This is the incident focus extrapolated in the host. The cylinder center
is at z=−radius_nm−gap_nm. Provide positive incident_W_per_m, total
incident power per meter of invariant y length across the whole beam.

指定 beam 时使用开放的有限功率角谱，限正轴纯 TM 或 TE，不与网格或 collection 同用。
无检偏器时，等入射功率两偏振输出取平均可表示对角线偏振。角度区间 [−a,a] 内等幅，
区间外为零。照明 NA 与上方折射率之比取 10⁻⁶ 至 0.999。焦点是按上方介质外推的
坐标，默认位于界面原点，至原点的距离乘上方波数不超过 24。incident_W_per_m 是整个
入射束沿 y 单位长度的功率（W/m）。

The cylindrical drive averages complex plane waves over that interval
before the multiple-reflection solve. With angular span B=2a, this drive
has incident width 2π/(kB) by Parseval. Normalize outgoing amplitudes per
square root of observation radian to unit incident power. For a scattered
amplitude F from the same drive and interface phase origin, the outgoing
Hankel asymptote gives i√B F/(4π). The background is the incident phase
factor divided by √B, times Fresnel r above or the transmitted angular
factor below (2v/(w+v) for TE, 2mv/(m²w+v) for TM). The latter includes
the change of angular variable v/w. Background exists only at transverse
NA ≤ illumination_na. Compute the squared modulus of the sum directly.

先对含相位的激励取角度平均，再解多次反射。角宽 B=2a 时，入射等效宽度为 2π/(kB)。
远场以界面为相位原点，按单位入射功率和观测角弧度归一化。出射柱波和背景复振幅
如上式，下方透射包含角度变换 v/w。背景仅在横向 NA 不超过照明 NA 时存在。
总功率直接对复振幅之和取模平方积分。

Use beam.side ("substrate" by default or "upper"), beam.na and optional
beam.inner_na (default zero) as for collection. accepted, upper and
substrate report fractions of incident power in the pupil and full sides.
accepted_W_per_m gives pupil powers in W/m. background is the blank
reference. scattered is the field-only scattered power. interference is
the signed cross term. Subtracting the blank from total gives net, the
sum of scattered and interference. A negative net is physical.
missed_scattering is the fraction of **incident** power scattered outside
the pupil including the opposite side. absorbed and extinct are fractions
of incident power. Summed interference equals minus extinction.
This model assumes a perfect hard stop, no source tails or leakage, no
finite-y ends and no additional optics.

孔径参数放在 beam 内，沿用 collection 的 side、na、inner_na 约定。accepted、upper、
substrate 表示孔径内及两侧全角功率占入射功率之比，accepted_W_per_m 给出孔径内 W/m。
background 为无圆柱空白，scattered 为纯散射，interference 为有符号交叉项。
总功率减空白得到 net，包含干涉，可为负。missed_scattering 为孔径外（含另一侧）
散射占入射功率之比。两侧干涉之和等于消光的负值。假定理想硬光阑、无照明角谱拖尾
及漏光，忽略有限长度端部和附加光学元件。

In the synthetic example, below NA 1 the scattered power is 21.410035 µW/m
and interference −13.741176 µW/m, leaving 7.668859 µW/m after blank
subtraction. NA 1–1.4 accepts 2.572790 µW/m with zero background. The
plane-wave inversion below uses different illumination. Do not substitute
its readings here.

Numerical errors are absolute fractions of incident power. diagnostics
compares order, joint drive and feedback panels, and aperture quadrature
separately, splitting at the illumination and critical edges. The metric
also checks blank flux, scattering, interference and power balance.
rtol thus controls errors relative to incident power only. Inspect weak
signals separately. Tests use exact homogeneous Fourier sectors with
sinc-weighted modes, empty-interface Fresnel integration, dark-field
exclusion, negative blank subtraction and deliberate under-resolution.

合成样例中 NA 1 以内纯散射 21.410035 µW/m，干涉 −13.741176 µW/m，扣空白后
7.668859 µW/m。NA 1 至 1.4 接收 2.572790 µW/m，背景为零。下节的平面波反演照明不同。
数值误差与物理截光量分别给出。按照明边界及临界角分段，分别检查阶数、联合激励与
反馈求积、孔径求积及功率闭合。rtol 相对于入射功率，弱信号须另行加密。测试包括
均匀介质解析 sinc 谐波积分、空白菲涅耳积分、暗场遮挡、扣空白负值及欠采样。

## Radius, gap and unknown brightness / 半径、间隙与未知照度

Run `python examples/cylinder_channels.py`. The example tests 25 pairs
of radii (50–70 nm, step 5) and gaps (0–40 nm, step 10) at 532 nm. The
cylinder index is 1.5+0.02i above glass of index 1.5. Assume diagonal
linear polarization at normal incidence, 1 mm observed y length and one
unknown irradiance in 400–2500 W/m². Synthetic net scattered powers are
26.68857674 nW below NA 1 and 6.59350707 nW between NA 1 and 1.4. Keep
a p-analyzed reading of 0.62226133 nW in the second sector for validation.
All three readings use ±2% bounds and the same illumination.

At unit irradiance scale the predictions are positive intervals [l,h].
Each reading [a,b] permits scale [a/h,b/l]. Intersect across channels.
The analyzer passes p and between zero and a stated fraction of s power.
The accepted geometry count is 25, then 4, then 1 for ideal analysis.
Allowing 1% s leakage leaves both (55,30) and (60,20) nm. This is a
finite candidate comparison using the same forward physics for generation
and inference. It cannot resolve continuous sizes, index uncertainty,
background subtraction, multiple particles or model discrepancy.

本例把偏振读数留作检验。两段接收功率共同允许四组半径和间隙，理想 p
检偏可在候选表中选出 (60,20) nm。仅允许 1% 的 s 功率串入就重新出现
(55,30) nm。假定各通道照明不变、效率已校准、镜面背景已扣除。输入是
合成散射功率。数值加密检查与人为设定的读数误差分开，不作连续反演保证。

## Prospective analyzer selection / 留出测量前选择检偏方向

The same script uses only the first two sectors to choose a third
measurement. For each candidate let I and z=(Q,U,V) denote integrated
high-sector Stokes powers at nominal illumination. A unit analyzer
Stokes vector a passes (I+a·z)/2. Its rejected power (I−a·z)/2 can
leak through with fraction in [0,L]. For a pointing error cap of 0.5°
on the Poincaré sphere, bound the dot product by moving a towards
and away from z through the allowed angle. This cap is in Stokes space,
not the mechanical rotation of an optic. Apply the surviving illumination
intervals. If a possible physical power lies in [l,h] and the reading y
has absolute error ≤0.02 y + f, possible readings lie between
max(0,(l−f)/1.02) and (h+f)/0.98.

Search Stokes azimuth and elevation in 3° increments for the largest
minimum gap between adjacent predicted reading intervals. Positive gap
guarantees pairwise separation for these four candidates in this model.
It does not guarantee adequate counts, hardware feasibility or exclusion
of other sizes. The grid comparison does not optimize continuous angles.

在 L=0.0005、f=0 时，检偏 Stokes 方位 354°、仰角 24° 可把四组预测
区间分开，最小间隔约 0.00199 nW。线检偏网格未得到正间隔。若将串漏
上限增加至 0.001，或加上 0.002 nW 绝对误差，则扫描的椭圆检偏网格
也不能保证分开。此处没有使用第三路观测挑选方向，仍待独立数据检验。

## Count budget for the prospective analyzer / 预选检偏通道的曝光预算

The final step reuses the exposure model in examples/read_envelope.py
with the optical power range **before** adding reading uncertainty. It
assumes a single linear detector, 0.6 electrons/photon, 532 nm, no extra
background, 200 dark electrons/s, 3 electrons RMS read noise and a
20,000-electron limit on mean charge. Each light frame has four independent
matching dark frames. All sets are independent with fixed illumination.
For a planning criterion of three standard deviations inside the 2%
reading-relative interval, require SNR ≥ 3(1+0.02)/0.02 = 153. This is
a noise scale comparison. It does not turn statistical noise into a
deterministic error bound or include drift, clipping probability, optical
delivery losses, alignment changes or any uncertainty of the first two
measurements beyond the assumed intervals.

最暗和最亮候选的预测范围约为 0.153–0.311 nW。按上述假设，至少需
三组独立亮暗场，单帧公共曝光时间约 31.78–40.04 µs。用最低功率
核对信噪比、最高功率核对平均电子数。最短总开窗时间含全部 15 帧，
不含读出和切换。若重复共用同一暗场，方差不能按此处的次数直接缩小。

## Off-grid ambiguity / 候选表外的不可辨识反例

Repeat with radius 60 nm and gaps 20 and 21 nm. Keep the same
illumination and the same two angular sectors. Let A and B be their
integrated high-sector Stokes vectors and define
F(A,B)=A₀B₀−A₁B₁−A₂B₂−A₃B₃. For any ideal analyzer unit vector u
the ratio r satisfies B₀−rA₀ = −u·(B⃗−rA⃗). At the limiting ratios the
absolute left side equals the vector norm, hence F(B−rA,B−rA)=0.
For this strictly partially polarized baseline the denominator is
positive for all analyzers. The script checks both extremizing directions.

第二角区所有理想检偏方向上的功率比均在 0.986239–1.008961 左右，
第一角区总功率比也在 1±0.02 内。因此取 20 nm 的精确计算值作为每路
中心读数时，21 nm 同样符合误差假设，即使固定照度且扫描所有检偏方向。
本结论限于先对该角区积分再检偏，不能推广到逐角探测、其他波长或相干
干涉。粗表只剩一个候选不能证明纳米级分辨率。
