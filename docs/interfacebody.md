# Small ellipsoid above a substrate / 基底上方小椭球

```js
const run = require("./os_photonics/interfacebody.cjs")
const sample = {"task":"interfacebody","semiaxes_nm":[12,8,6],"n":[1.55,0.02],"wavelength_nm":800,"substrate_n":1.5,"height_nm":40,"angle_deg":30,"polarization":"p"}
const image = run(sample)
console.log(image.status, image.upper_nm2, image.lower_nm2, image.supercritical_nm2)
```

The interface is z=0. A homogeneous, nonmagnetic ellipsoid with principal axes
xyz and center (0,0,height_nm) lies in a transparent host (background_n defaults
to 1). Vacuum wavelength, semiaxes and height are in nm. Use absolute passive
index n or [n,κ]. The lower half-space has real index substrate_n. The incident
unit field at the center before reflection propagates along (sinθ,0,−cosθ),
θ = angle_deg from downward normal in [0,90). Use s = +y (default) or
p = (cosθ,0,sinθ), time dependence exp(−iωt). The reflected p vector is
(−cosθ,0,sinθ). The drive includes the specular return with phase exp(2ikh cosθ).

界面位于 z=0。均匀非磁椭球主轴沿 xyz，中心位于 (0,0,height_nm)，上方透明介质
background_n 默认 1，下方透明半空间为 substrate_n。真空波长、半轴、中心高度均用 nm。
材料为绝对折射率 n 或 [n,κ]。入射场在中心处取单位幅度，沿 (sinθ,0,−cosθ) 传播，
angle_deg 从向下法线计，默认正入射。s 沿 +y，p 沿 (cosθ,0,sinθ)，反射 p 基取
(−cosθ,0,sinθ)，时间因子 exp(−iωt)。drive 包含镜面反射场。

## Model / 模型

Use the diagonal [ellipsoid](ellipsoid.md) electrostatic polarizability α in nm³.
For host wavenumber k, m = substrate_n/background_n and transverse wave number kq,
let w = √(1−q²), v = √(m²−q²), with nonnegative imaginary parts. The outgoing
reflected Green tensor G (nm⁻³) follows from projecting the plane wave spectrum
of each electric dipole onto s,p, reflecting and integrating over azimuth.

```
rs = (w−v)/(w+v)                 rp = (m²w−v)/(m²w+v)
F = q exp(2ikhw)/w
Gxx = Gyy = i k³/2 ∫₀^∞ F (rs−w² rp) dq
Gzz = i k³ ∫₀^∞ F q² rp dq
exciting = drive / [1 − α (G + i 2k³/3)]
moment = α exciting
```

Operations above are per axis. image_nm3_inv is the static limit
(m²−1)/(m²+1) × (1,1,2)/(2h)³. It is a comparison, not added a second time.
The substrate feedback is retarded within the point dipole model. The body has
no dynamic depolarization, higher multipoles, magnetic response, roughness or
multiple interfaces. Check host_ka, internal_ka and max_axis_over_height are all
small and stay away from resonances. A positive gap alone does not justify a dipole.

按轴取 ellipsoid 静电极化率 α（nm³）。k 为上方介质波数，kq 为横向波数，根号取虚部非负。
对偶极平面波谱按 s、p 分解、反射并积分方位角得上述推迟格林张量 G。静电镜像值
image_nm3_inv 仅作对照。物体只保留电偶极，未计体内动态退极化、高阶多极、磁响应、
粗糙度或多层基底。应确保 host_ka、internal_ka、max_axis_over_height 均远小于 1，
并远离共振。间隙为正不足以保证偶极近似可靠。

## Power and convergence / 功率和收敛

Cross sections refer to incident irradiance perpendicular to the incident beam.
Multiply nm² by 1e−18 and incident W/m² for watts. upper_nm2 integrates direct
and reflected **scattered** fields together. lower_nm2 sums transmitted radiation
from q<1 (lower_propagating_nm2) and 1<q<m (supercritical_nm2). The latter is
evanescent above the interface but propagates below. No incident or specular
background power is counted. For each axis multiply rates by 4π k⁴ |moment|².
Absorption uses the homogeneous material loss times |exciting|². work_nm2 =
4π k Im(drive* · moment). Its difference from absorption plus scattering is
balance_error_nm2. The dimensionless rate_error tests the corresponding identity
against 2/3 + Im(G)/k³ for each orientation.

截面按垂直入射光束的辐照度归一，乘以 1e−18 和入射 W/m² 得 W。上半空间的直接与反射
散射场相干相加，不包含背景平面波。下半空间包含普通透射及超临界分量。后者在上方倏逝、
下方传播，已计入 lower_nm2。每轴无量纲 rates 乘以 4π k⁴ |moment|² 得截面。
材料吸收用均匀体损耗乘激励场模平方。balance_error_nm2 为背景场做功减辐射与吸收。

For 1 ≤ m ≤ 8 and 10⁻⁶ ≤ 2kh ≤ 60, split at both light lines. Integrate in
real w (hyperbolic substitution), imaginary w = i√(m²−1) sin t, then
w = i√(m²−1) cosh t. Stop when the last exponential decays by exp(−48)
relative to the second light line. Use eight Gauss nodes per panel, comparing
panels (1–256, default 16) with twice that count. quadrature_unresolved flags
changes above quadrature_rtol (default 10⁻⁶) in dimensionless rates (absolute),
G/k³ (scaled by 1 + modulus), or total scattered or absorbed power (relative).
These checks do not bound model error.

限制 1 ≤ m ≤ 8，10⁻⁶ ≤ 2kh ≤ 60。在两条光线处分段变换积分变量，末段指数相对起点衰减
exp(−48) 后截断。每段按 panels（1 至 256，默认 16）等分并加倍，每小段用 8 点高斯积分。
以无量纲辐射率绝对差、G/k³ 按 1 加模长归一的差、散射及吸收相对差检验，超过
quadrature_rtol（默认 10⁻⁶）返回 quadrature_unresolved。该检验不约束模型误差。

Run `node tests/interfacebody.cjs`. In the synthetic example upper, ordinary lower
and supercritical cross sections are 0.00028348, 0.00042662 and 0.00070443 nm².
Independent reciprocal illumination uses substrate angles. At 8 mm wavelength
the real feedback matches static images within 10⁻⁸ relative. At h = 3600 nm
and 800 nm wavelength, one panel fails refinement despite power closure.

测试使用独立的基底侧反向入射角积分。合成例的上方、普通下方、超临界截面依次为
0.00028348、0.00042662、0.00070443 nm²。波长 8 mm 时实部反馈与静电镜像相对差小于
10⁻⁸。波长 800 nm、高度 3600 nm 时，单面板结果虽功率闭合，加密检查仍失败。
