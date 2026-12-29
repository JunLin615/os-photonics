# Finite 2D device above a dielectric substrate / 有限二维器件与介质基底

```js
const run = require("./os_photonics/substrate2d.cjs")
const sample = {"task":"substrate2d","wavelength_nm":532,"pitch_nm":20,"indices":[[1.3,[1.45,0.02],1.3]],"substrate_n":1.5,"gap_nm":30,"polarization":"TM","angle_deg":25}
for (const polarization of ["TE","TM"]) {
  const r = run({...sample,polarization})
  console.log(r.status,r.upper_nm,r.ordinary_nm,r.supercritical_nm,r.absorption_nm)
}
```

The structure is invariant along y. The interface is z=0 with transparent substrate
at **positive z**. indices[z][x] runs toward the substrate and increasing x.
gap_nm ≥ 0 is the distance from the final row's **outer face** to the substrate.
Use absolute indices (passive n or [n,κ] in the device), real background_n
(default 1), 1 ≤ substrate_n/background_n ≤ 4 and vacuum wavelength in nm.
A plane wave of unit electric amplitude is referenced to the interface origin.
It travels toward +z at angle_deg from +z toward +x, strictly between ±90°.
Use exp(−iωt), TE (Ey, default) or TM (Ex,Ez). Output fields are total
complex fields at cell centers. The device is finite in x,z. There is no
periodic repetition, substrate back face, roughness, or focused illumination.

结构沿 y 不变。此处基底在 **z 正侧**，界面 z=0。indices[z][x] 按行向基底接近，
列向 +x 增加。gap_nm 为末行外表面到界面的间距，可为零。器件折射率为绝对值 n 或
[n,κ]，透明介质的实折射率比为 1 至 4。真空波长用 nm。入射电场在界面原点取单位复幅度，
angle_deg 从 +z 向 +x 计，严格介于 ±90°。时间因子 exp(−iωt)，输出格心总复场。
器件在 x,z 有限，基底为半空间，未考虑背面、粗糙度或聚焦照明。

## Boundary and radiation / 边界与辐射

The direct Green operator, equal-area disk self term and pivoted solve come
from [finite](finite.md). Its homogeneous task is unchanged. The background
field includes specular reflection. In each matrix block add the reflected
Sommerfeld spectrum for **all** transverse wave numbers, including evanescent
feedback. Let k be the host wavenumber, m the index ratio, q=kx/k,
w=√(1−q²), v=√(m²−q²), with nonnegative imaginary parts. Use physical
coordinates x,z in nm in the following expression.

```
G_ref = i/(4π) ∫ dq/w exp[i k (q(x−x′) − w(z+z′))] R
TE: R = (w−v)/(w+v)
TM: R = (m²w−v)/(m²w+v) e− ⊗ e+ ,  e+ = (w,−q), e− = (−w,−q)
```

The TM dyad is bilinear, without complex conjugation. The corresponding
downward far-field transfer includes the saddle-point Jacobian v/w. It is
2v/(w+v) for TE and 2mv/(m²w+v) for TM. The upward amplitude coherently
sums the direct and reflected radiation. spectrum entries contain complex
amplitudes F referred to z=0. Integrate |F|²/(8πk) with the corresponding
angular weights in radians, which differ between the two media. This
normalization already accounts for the transmitted power. For 1<|q|<m
there is only a lower propagating wave. Its contribution supercritical_nm
is included in lower_nm together with ordinary_nm. Neither output includes
the unperturbed specular beams.

复用 finite 的直接格林算子、等面积圆盘自项与主元消去。背景激励包括镜面反射，
每个矩阵块增加反射平面波谱，含倏逝波反馈。上式 TM 并矢积不取共轭。
spectrum 振幅以界面为参考。按上下介质各自的弧度权重累加 |F|²/(8πk)，已含透射功率
归一化。上方合并直接和反射散射场，下方 lower_nm 合计普通与超临界辐射。
两者均排除无器件时的镜面反射及透射光。

extinction_nm measures work by the entire background field on contrast
sources, divided by k. Compare with scattering_nm + absorption_nm.
Multiply a cross section in nm by 10⁻⁹, incident irradiance perpendicular
to the beam in W/m² and illuminated y length in m for watts. This scaling
ignores end effects. self_reflected gives the reflected tensor at the last
cell in row-major order, or null in a matched host.

extinction_nm 用包含反射的背景场对对比源做功计算，与散射及吸收之和核对。
截面乘 10⁻⁹、垂直入射光束的辐照度 W/m² 及沿 y 照明长度 m 得 W，忽略端部效应。
self_reflected 为末格反射自项，背景匹配时为 null。

## Accuracy / 误差

At most 256 electric unknowns, k times center depth and maximum cell-center
separation each ≤ 12. panels (default 6, range 1–48) doubles for the reported
solve. Eight Gauss nodes per panel, splitting at both light lines. Use
q=sinθ for the host radiation branch. For w=iu use u=√(m²−1) sinθ then
u=√(m²−1) cosh t with four times as many panels on the tail. Truncate after
44 additional exponential decay lengths at the shallowest source pair.
No PML is required for this ideal interface. The change in maximum component
absolute field, width changes relative to total power scale and normalized
balance must meet rtol (default 10⁻⁵). The status does not test mesh error
or bound tail truncation, particularly for wide devices near the boundary.

最多 256 个电场未知量。k 乘器件中心深度或最大格心间距均不超过 12。默认 panels=6，
可设 1 至 48，结果取加倍后的解。按两介质的传播界限分段，每面板八点高斯积分。
双侧均倏逝的尾段用四倍面板，最近源对再衰减 44 个指数长度后截断。理想界面无需 PML。
场分量最大绝对变化、按总功率尺度归一的截面变化及平衡误差均须满足 rtol。
此状态未检验网格误差，也不能保证临近界面宽器件的尾项精度。

```js
// Same physical sample, refined pitch / 固定物理几何并加密
for (const d of [1,2,3,4]) {
  const row = sample.indices[0].flatMap(v=>Array(d).fill(v))
  const r = run({...sample,pitch_nm:20/d,indices:Array(d).fill(row)})
  console.log(d,r.scattering_nm,r.absorption_nm)
}
```

Synthetic 20→5 nm pitch changes scattering from 0.28496 to 0.28128 nm
(TE) and 0.12352 to 0.12235 nm (TM). Run `node tests/substrate2d.cjs` for
matched finite, Fresnel and Brewster limits, independent substrate-angle
integration, a static TM image and an under-resolved touching strip whose
power balance still closes.

合成例格距由 20 nm 减至 5 nm，散射截面 TE 从 0.28496 变为 0.28128 nm，
TM 从 0.12352 变为 0.12235 nm。测试含均匀背景、菲涅耳与布儒斯特极限、
独立基底角积分、TM 静电镜像及功率闭合但积分不足的贴面条纹。
