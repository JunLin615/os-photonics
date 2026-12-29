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


## Finite sphere check / 有限球体校验

```js
const body = {"task":"interfacebody","semiaxes_nm":[10,10,10],"height_nm":10.5,"n":[2.5,0.05],"substrate_n":2,"wavelength_nm":4000,"angle_deg":45,"polarization":"p","sphere_order":96}
const r = require("./os_photonics/interfacebody.cjs")(body)
console.log(r.sphere_static.status,r.sphere_static.absorption_nm2,
  r.sphere_static.dipole_absorption_nm2,r.absorption_nm2)
```

For equal semiaxes R and positive real part of the relative permittivity
ε=(n/background_n)², optional sphere_order L (4–128) adds sphere_static.
This is a uniform-drive electrostatic check for small microscope specimens.
Use small host kR, internal size and substrate wavenumber times h. Inspect
these scales separately even if the static series converges. The existing
center drive includes the specular phase. Across the sphere it is held
constant. No retardation in the image interaction, radiation or magnetic
moments enter this check. The default retarded dipole solution and
[interfaceimage](interfaceimage.md) pixels stay unchanged.

等半轴球体且相对介电常数实部为正时，指定 sphere_order（4 至 128）可增加独立
静电对照 sphere_static。用于显微镜小样品，应分别检查上方 kR、内部尺寸参数及
基底波数乘中心高度是否远小于 1。保留球心背景激励的镜面相位，视驱动场为空间均匀。
静电对照忽略镜像相互作用的推迟、辐射和磁矩。原推迟偶极解与成像像元不变。

For normal (m=0) and tangential x (m=1) unit drive, take
T_l=P_l(cos θ) or sin θ P′_l(cos θ) cos φ respectively, with θ from +z.
In units of R the exterior potential divided by R and the driving field
is the sum of (−1)^(l−1) [−a_l r^l + b_l r^(−l−1)] T_l.
The interior replaces the bracket by −(a_l−b_l)r^l. Reflect each source
with charge factor −ρ and translate to the center. D=2h/R,
ρ=(substrate_n²−background_n²)/(substrate_n²+background_n²).

```
a_l = δ_l1 + ρ Σ_{j=1..L} binomial(l+j,j−m) b_j / D^(l+j+1)
b_l = (ε−1) a_l / (ε+1+1/l)
C_l = 1 (normal), l(l+1)/2 (tangent)
absorption_l = 4π k R³ Im(ε) l C_l |a_l−b_l|² / (2l+1)
```

Coordinates inside the series are dimensionless. The function iterates
from zero until the maximum coefficient update is ≤10⁻¹⁴ or 512 iterations.
alpha_nm3=R³ b₁. The order-resolved loss follows from orthogonality of
internal field gradients. Its sum should equal 4π k Im(alpha_nm3).
inside_pole and outside_pole give the complex field component along the
unit drive just inside and outside the point (0,0,h−R). The exterior
gradient sums actual outgoing and mirrored terms there, independently
checking normal displacement or tangential field continuity.

法向取 m=0，切向取 m=1，用以球心为原点、半径为长度单位的球谐展开，θ 从 +z 起算。
镜像电荷因子为 −ρ。采用上式迭代，最大系数变化不超过 10⁻¹⁴ 或达到 512 次时停止。
极化率为 R³ b₁。按内部场梯度正交性分阶求吸收，与外场做功核对。
inside_pole 与 outside_pole 为单位驱动下靠近基底一极的内外复场分量。外侧直接
求和出射项及其镜像的梯度，另查法向位移或切向场连续性。

Each channel reports unit-drive results and the L=1 static dipole limit.
Combined moment_nm3 and absorption_nm2 use the original drive, as does
dipole_absorption_nm2. Compare those last two powers to isolate the
static finite-size effect. Comparing dipole_absorption_nm2 to the top-level
absorption_nm2 separately probes dipole retardation and radiation reaction.
Check sphere_static.status independently. Metric includes relative changes
from floor(L/2) in moment, absorption and internal pole field, absolute
boundary mismatch for unit drive and relative work mismatch. Above 10⁻⁶
or on iteration failure the check is unresolved.

每通道给出单位驱动及 L=1 静电偶极极限。合成矩与吸收使用原始 drive。
比较 sphere_static 内两种吸收可看出静电有限尺寸影响。另与顶层推迟偶极结果比较，
可区分偶极反馈推迟与辐射反作用。独立检查 sphere_static.status。阶数减半时的矩、
吸收及内部极点场相对变化，单位驱动边界绝对残差及做功相对残差任一超过 10⁻⁶，
或迭代失败，均标记 unresolved。

Synthetic example at 4 µm wavelength, R=10 nm and 45° p incidence.
Ratios below divide multipole values by their static dipole counterparts.
The pole columns are magnitudes under unit drives. For the 0.5 nm gap
absorption is 0.266968 nm² versus 0.262130 nm² (static dipole) and
0.262166 nm² (retarded dipole). At 0.01 nm gap, L=96, the normal moment
changes by less than 10⁻⁹ but the pole field changes by 0.046% under
order reduction. These ideal continuum stress cases do not establish
validity at atomic separations.

合成算例取真空波长 4 µm、半径 10 nm、45° p 入射。下表均以静电偶极结果为分母，
局域场取单位激励下的幅值。0.01 nm 间隙时，96 阶减半后法向矩相对变化小于 10⁻⁹，
极点场仍变化约 0.046%。极小间隙仅用于连续介质数值压力测试，未验证原子尺度适用性。

| gap nm / 间隙 | absorption / 吸收 | normal / 法向 | tangent / 切向 |
|---|---:|---:|---:|
| 0.5 | 1.018455 | 1.578494 | 1.264446 |
| 1 | 1.011167 | 1.383804 | 1.181124 |
| 10 | 1.000056 | 1.014199 | 1.007088 |

Run `node tests/interfacebody.cjs`. Independent Kelvin inversion for a
neutral conducting sphere uses displaced dipoles and compensating charges
at its center. At D=2.6 and ρ=0.6 both normalized polarizabilities agree
within 4×10⁻⁸ for the synthetic ε=10⁸ electrostatic limit.
测试用中性导体球开尔文镜像法独立复核法向、切向极化率，含球心补偿电荷。
