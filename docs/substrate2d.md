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

## Touching TM cells / TM 贴面方格

```js
const solve = require("./os_photonics/substrate2d.cjs")
const strip = {wavelength_nm:532,pitch_nm:20,indices:[[1.3,[1.45,.02],1.3]],
  gap_nm:0,substrate_n:1.5,angle_deg:25,polarization:"TM",panels:10}
for (const tm_cell of ["point","image","square"]) {
  for (const d of [1,4]) {
    const row=strip.indices[0].flatMap(v=>Array(d).fill(v))
    const r=solve({...strip,tm_cell,indices:Array(d).fill(row),pitch_nm:20/d})
    console.log(tm_cell,d,r.status,r.scattering_nm,r.absorption_nm)
  }
}
```

For TM, use tm_cell in the plane-wave request or in subfocus.device.
The default point preserves the previous operator. Choose image to integrate
the electrostatic image of each uniform source square at the receiving center.
Choose square to also correct the direct electrostatic interaction between
distinct cells. Neither option averages over the receiving cell. The isotropic
static contact term of the direct self interaction is identical for a disk
and a square. Dynamic terms, far-field weights, work and loss keep the
existing discretization. For TE use point.

TM 平面波请求或 subfocus.device 可指定 tm_cell。默认 point 保留原算子。
image 对均匀源方格的静电镜像积分，在接收格心取值。square 还修正不同格之间的直达
静电相互作用。两者均未对接收格体积平均。圆盘与方格中心的直达静电接触项各向同性且相同。
动态项、远场权重、做功和材料损耗沿用原离散方式。TE 使用 point。

With distance and pitch measured in host inverse-wavenumber units, let x be
the horizontal displacement, H the sum of center depths, and ρ=(m²−1)/(m²+1).
The static image term of a point source is

```
K = 1/(H+i x)² = ∫₀^∞ u exp[−u(H+i x)] du
G_image = ρ/(2π) [[Re K, Im K], [−Im K, Re K]]
```

On the imaginary-w branch subtract this real tensor integrand on the same
nodes as the full spectrum. Add back its uniform square average using the
mixed antiderivative i log(H+i x), evaluated at the four corners and divided
by the square area. The subtraction removes the leading high-frequency
singularity from the quadrature. Only real reciprocal matrix terms change,
so the discrete radiation balance should still close. That closure alone
cannot check the new real part.

所有距离乘背景波数后无量纲化。x 为横向位移，H 为两格心深度和，ρ 为静电反射因子。
在 w 为纯虚数的分支上，按原节点扣除上式的实张量被积项，再用混合原函数 i log(H+i x)
的四角差分除以面积加回方格平均。这消去了高空间频率的主奇异项。修正只改变实互易项，
离散功率闭合不能单独验证该实部。

**Static check / 静电检查**. At normal incidence use three adjacent touching
squares, permittivity contrast δ=10⁻⁵ and wavelength 10⁶ nm. The derivative of
center Ex divided by background Ex at zero contrast follows from the two
charged end faces of the rectangle and their images:

```
[−2 atan(1/3) + ρ (atan(1) − atan(1/3))] / π
```

For index ratio 1.5 this gives −0.148069835. The numerical slopes for
point, image and square are −0.120477, −0.124927 and −0.148070. The tests
also integrate a displaced square directly in space to check the z response.

三格并排贴面，介电率相对反差 10⁻⁵，真空波长 10⁶ nm，正入射。由矩形两端的面电荷和镜像
可得格心 Ex 对背景归一后的零反差斜率。折射率比 1.5 时解析值 −0.148069835。
三种规则依次为 −0.120477、−0.124927 和 −0.148070。另用偏轴格的直接空间积分检查 z 分量。

Synthetic strip above / 上方合成条纹，截面单位 nm

| tm_cell | scattering 20 nm pitch | scattering 5 nm | absorption 20 nm | absorption 5 nm |
|---|---|---|---|---|
| point | 0.129957 | 0.128814 | 0.128817 | 0.130760 |
| image | 0.129169 | 0.128602 | 0.127879 | 0.130488 |
| square | 0.127514 | 0.128112 | 0.125552 | 0.129688 |

The static improvement does not guarantee smaller finite-wavelength mesh
changes. Absorption varies more with pitch under square in this example.
Check mesh refinement separately from angular refinement. No independent
continuum value for this finite-wavelength strip has been established.

静电改善不保证有限波长下的网格变化更小。此例 square 的吸收随格距变化反而较大。
需分别核查网格和角积分加密。尚无此有限波长条纹的独立连续解。

For incidence from the substrate including total internal reflection, see
[glass-side illumination](open2d.md#illumination-from-glass--基底侧照明).
基底侧照明时角度由 −z 朝 +x 计，基准为相同入射辐照度。

## Infinite absorbing coatings / 无限有损膜系

~~~python
from os_photonics import solve
case = dict(task="substrate2d", wavelength_nm=532, pitch_nm=20, angle_deg=25,
            gap_nm=30, indices=[[1.3,[1.45,.02],1.3]], substrate_n=1.5,
            layers=[dict(thickness_nm=70, n=[1.6,.1]), dict(thickness_nm=130, n=[1.3,.03])])
for pol in ("TE","TM"):
    out = solve(dict(case, polarization=pol))["result"]
    print(out["status"], out["specular"], out["layer_excess_absorption_nm"])
~~~

Supply layers from z=0 toward +z with film material indices. At least one
layer must absorb to exclude real guided poles of a fully transparent
stack. Keep both half spaces transparent. Use host plane incidence and
point cells only. For each transverse frequency, recursively combine
interfaces and decaying traversals for Ey or host-impedance-scaled Hy.
Use the resulting reflection in both the incident drive and the reflected
Green tensor, including evanescent waves in both exteriors. The lower
spectrum now refers to the last interface. For matched exterior indices
the evanescent integral uses q=cosh t.

* specular reports dimensionless bare-stack R, T and per-layer fractions.
* layer_scattered_absorption_nm integrates normal flux drops from the
  downward scattered spectrum, weighted by |down|² dq/(8π k |w|²).
  Its sum coating_nm enters extinction closure alongside scattering_nm
  and the finite object's absorption_nm.
* interference_nm contains the integrated upper, lower and layer cross
  terms with the bare plane wave. Integration over x selects q=sin θ.
  Adding each layer's cross term gives layer_excess_absorption_nm, the
  signed change from the bare infinite stack. excess_balance_nm adds
  these changes, object absorption and both net outgoing changes.
  Both balances and each layer's scattered and excess changes enter
  the quadrature test. Sharp resonances may require additional sampling.

膜层从 z=0 沿 +z 排列，材料同 film。至少一层有损以避开全透明结构的
实轴导模极点，外侧两个半空间保持透明。仅支持上方平面波和点格。
各横波数分别求 Ey 或按背景阻抗缩放的 Hy 的反射与透射，含两侧均倏逝的
分量。反射同时进入激励和格林张量，透射谱以末界面为参考。
specular 是无散射体时的无量纲镜面功率与逐层吸收比例。散射场单独引起的
逐层损耗宽度合计为 coating_nm，与辐射和散射体自身吸收核对消光。
沿 x 积分的干涉项仅取入射横波数，与逐层散射损耗相加得到相对裸膜的
有符号变化 layer_excess_absorption_nm。该变化、散射体吸收和两个出射
变化之和应为零。两套平衡及逐层变化都参与求积判据。尖锐共振需另查采样。

The synthetic example gives layer changes in nm of [0.470578, 0.218532]
for TE and [0.215989, 0.103214] for TM. Run
`python -I tests/substrate_layers.py` after installation with NumPy.
Independent backward characteristic matrices, 512-point Gauss intervals
and a shorter tail on one cell at substrate indices 1 and 1.5 give
absolute reflected self-term differences below 7.84e−11 and coating loss
differences below 1.38e−11 nm. 上例与单格独立特征矩阵及不同积分区间
对照均为合成计算，未验证空间精度或真实样品。
