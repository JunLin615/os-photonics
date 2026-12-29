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
