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
