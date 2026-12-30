# Single-sphere Lorenz–Mie scattering / 单球 Mie 散射

In the checkout with Node 18+, run `node tests/mie.cjs`.
在仓库根目录使用 Node 18+ 运行上述测试。下例使用合成折射率。
The example uses a synthetic refractive index.

```js
const mie = require('./os_photonics/mie.cjs')
const input = {wavelength_nm:532,radius_nm:150,n:1.5}
for (const max_order of [1,3,5,9,13]) {
  const r = mie({...input,max_order,angles_deg:[0,90,180]})
  console.log(max_order,r.Qsca,r.angular[2].S1,r.angular_error_nm2)
}
```

## Model and conventions / 模型与约定

Use a homogeneous, nonmagnetic, isotropic sphere centered at the origin
in an infinite lossless host. Supply radius and vacuum wavelength in nm,
absolute sphere index n or [n,κ] for n + iκ, and real background_n
(default 1). Keep material provenance with inputs. Use k = 2π background_n
/ wavelength_nm, size_parameter x = k radius_nm, and m = complex sphere
index divided by background_n. Incident unit electric amplitude propagates
along +z with exp(−iωt).

球心在原点，球体均匀、非磁、各向同性，背景无限且无损。半径和真空波长
单位为 nm。球体绝对折射率取 n 或 [n,κ]，表示 n + iκ，背景折射率
background_n 为实数，默认 1。保留输入和材料来源。取 k = 2π background_n
/ wavelength_nm，尺寸参量 x = k radius_nm，相对折射率 m 为球体复折射率
除以背景折射率。单位振幅电场沿 +z 入射，时间约定 exp(−iωt)。

Qext, Qsca and Qabs are extinction, scattering and absorption cross
sections divided by π radius_nm². Corresponding areas extinction_nm2,
scattering_nm2 and absorption_nm2 multiply by irradiance in W/m² and
1e−18 to give W. Each terms entry contains the multipole order l,
electric a, magnetic b and unweighted channel loss. The Wronskian form
evaluates loss = Re(a + b) − |a|² − |b|² without subtracting the two large
powers. balance_error_nm2 is extinction minus scattering minus absorption.

Qext、Qsca、Qabs 分别为消光、散射、吸收截面除以 π radius_nm²。对应的
extinction_nm2、scattering_nm2、absorption_nm2 乘辐照度（W/m²）和 1e−18
即得瓦数。terms 各项给出阶数 l、电多极系数 a、磁多极系数 b 和未加权损耗。
利用朗斯基行列式计算 loss = Re(a + b) − |a|² − |b|²，避免大数相减。
balance_error_nm2 为消光减散射再减吸收。

angles_deg samples the scattering angle θ from +z, default [0,90,180].
For the xz scattering plane toward +x, S1 multiplies incident +y into
scattered +y, and S2 multiplies incident +x into the direction
(cos θ, 0, −sin θ). Both dimensionless [real,imag] amplitudes multiply
exp(i k r)/(−i k r) in the far field. Rotate this basis with the
scattering plane for other azimuths. differential_nm2_sr is the
unpolarized differential cross section (|S1|² + |S2|²)/(2 k²).

angles_deg 为相对 +z 的散射角 θ，默认 [0,90,180]。沿 +x 偏转的 xz
散射面中，S1 表示入射 +y 到散射 +y 的复振幅，S2 表示入射 +x 到
(cos θ, 0, −sin θ) 的复振幅。两者均为无量纲 [实部,虚部]，远场乘
exp(i k r)/(−i k r)。其他方位角随散射面旋转偏振基。differential_nm2_sr
为非偏振微分散射截面 (|S1|² + |S2|²)/(2 k²)。

## Numerical evidence / 数值证据

Regular external Riccati–Bessel functions use Miller downward recurrence.
The internal logarithmic derivative uses scaled numerator and denominator
recurrences. The outgoing solution uses first-kind spherical Hankel waves.
For this implementation require 1e−4 ≤ x ≤ 100 and 1e−6 ≤ |mx| ≤ 500.
Set max_order from 1 through estimated_order + 12. The default estimate
ceil(x + 4 x^(1/3) + 2) is a starting point. Increase order to check
complex amplitudes and power separately, particularly near resonances.
The example gives the following values.

外部正则 Riccati–Bessel 函数采用 Miller 向下递推。球内对数导数使用缩放
分子、分母递推。出射解采用第一类球汉克尔波。本实现要求
1e−4 ≤ x ≤ 100、1e−6 ≤ |mx| ≤ 500。max_order 可取 1 至 estimated_order + 12。
默认估计 ceil(x + 4 x^(1/3) + 2) 仅供起步。尤其在共振附近，要增加阶数
分别检查复振幅和功率。上例计算结果如下。

| max_order | Qsca | Im S1(180°) |
| ---: | ---: | ---: |
| 1 | 1.196118292 | −0.036148939 |
| 3 | 1.279865212 | 0.210458702 |
| 5 | 1.279867359 | 0.212836817 |
| 9 | 1.279867359 | 0.212839392 |
| 13 | 1.279867359 | 0.212839392 |

integrated_nm2 uses Gauss–Legendre quadrature over cos θ independent of
angles_deg. polar_nodes ranges from 2 to 192, default max_order + 1.
In exact arithmetic the default integrates the degree-2L intensity of a
series through order L. angular_error_nm2 is this integral minus the
coefficient sum. Even perfect agreement can miss multipoles above L.

integrated_nm2 对 cos θ 使用独立于 angles_deg 的高斯勒让德积分。
polar_nodes 允许 2 至 192，默认 max_order + 1。精确算术下，默认节点数
可积分截至 L 阶的散射强度多项式（次数至多 2L）。angular_error_nm2 为
该积分减系数求和结果。两者完全一致时仍可能遗漏 L 阶以上多极贡献。

At 532 nm with n=1.5 in air, [coupled dipoles](dipoles.md) for one
10 nm radius sphere give 0.01410047 nm² scattering versus Mie's
0.01411407 nm². At radius 150 nm the dipole estimate is 73388.03 nm²
versus 90468.49 nm², about 18.9% low. Tests also check a closed-form
coefficient at x=π and m=2 and the absorbing Rayleigh limit.
Multiple spheres, layered spheres and substrates are outside this model.

空气中 532 nm、n=1.5、半径 10 nm 的单球，[偶极模型](dipoles.md)
散射截面为 0.01410047 nm²，Mie 为 0.01411407 nm²。当半径增至
150 nm，偶极模型为 73388.03 nm²，Mie 为 90468.49 nm²，前者低约 18.9%。
测试还核对 x=π、m=2 的解析系数和有损瑞利极限。此模型不覆盖多球、
分层球和基底。

## Plane-wave force in vacuum / 真空平面波辐射力

```json
{"task":"mie","wavelength_nm":532,"radius_nm":150,"n":1.5,"force_irradiance_W_m2":1000}
```

For an isotropic sphere the net force is parallel to propagation.
Use vacuum k in nm⁻¹. The axial scattered moment in nm² follows from
the complex coefficients. In the following equation a prime denotes
the next order and * denotes conjugation.

    J = 4π/k² Σ Re[ l(l+2)/(l+1) (a a′* + b b′*)
                    + (2l+1)/(l(l+1)) a b* ]

The final next-order term is zero at truncation. momentum.pressure_nm2
is Cabs+Csca−J. Multiply by incident irradiance in W/m² and by
10⁻¹⁸/299792458 to get longitudinal_N. Check angular_difference_nm2,
the independent μ-weighted angular integral minus J. This checks the
truncated series only. Vary max_order separately. As with
[cubewave](cubewave.md), force requires unit background index.
For an electric dipole alone the first moment vanishes by parity.

上例消光截面约 90468.49 nm²，散射向前带走的动量对应 56519.67 nm²，
有效压力截面约 33948.82 nm²，纵向力约 1.13241×10⁻¹⁹ N。只用两个极角
节点时，一阶矩积分误差超过 8000 nm²。系数公式与角积分应分开核对。
这是单个球体的合成结果，未包含支撑反力、背景介质或邻近颗粒。

### Standing wave on a sphere / 球体驻波响应

```json
{"task":"mie","wavelength_nm":532,"radius_nm":150,"n":[1.5,0.01],"force_irradiance_W_m2":1000,"counter":{"amplitude":[0,1]}}
```

Read **standing** for the pair. The original top-level fields remain
the single forward beam. The sphere center is the phase origin.
A second wave at −z has the same lab x polarization and complex field
multiplier z relative to the +z wave. All areas refer to forward
irradiance alone. For pₗ=(−1)^(l+1), multiply electric coefficients
by 1+pₗz and magnetic ones by 1−pₗz. Apply their squared moduli to
the two independent absorption channels. In a common observation basis,
S1 becomes S1(μ)+z S1(−μ), and S2 becomes S2(μ)−z S2(−μ).
differential_nm2_sr is azimuth-averaged for this linear polarization.

With F=S1(1), B=S1(−1) of the original beam, the two signed extinction
areas are 4π/k² times Re(F+zB) and Re[z* (B+zF)]. Their sum tests
power closure. Their difference minus the scattered first moment
gives the axial pressure area. Check angular_difference_nm2 against
direct integration, and vary max_order separately.

Run `python examples/sphere_momentum.py`. At z=i the 80 and 150 nm
radii give +1.12259×10⁻¹⁹ and −7.99650×10⁻²⁰ N. The 32-cell
volume-matched surrogate gives the wrong sign for the larger sphere.
An independent small-particle limit for radius a gives pressure area
8π k a³ Re[(ε−1)/(ε+2)] at this phase.

两束光同时存在时读取 standing。改变相对相位 i 到 −i，吸收相同，
力反号。对比 19 格和 32 格的有限体积近似，较大球体在 32 格时甚至
预测错方向。该差异同时含有阶梯几何和内部场离散误差，不能靠功率
平衡判定可靠。仅球体位于真空、同偏振相干平面波。


## Internal complex fields / 球内复电场

```python
from os_photonics import solve
q = dict(task="mie", wavelength_nm=532, radius_nm=150, n=[1.5,.01],
         interior_nm=[[0,0,0],[30,-60,120]], force_irradiance_W_m2=1000,
         counter=dict(amplitude=[0,1]))
print(solve(q)["result"]["interior"])
```

Use 1–4096 Cartesian points in nm relative to the center. Require
both external and absolute internal size parameters ≤8. Points on
the surface use the material-side limit. The unit incident field is
x polarized, exp(ikz), k the host wavenumber. The optional counter
uses the same x axis and exp(−ikz) times its specified amplitude.
Return E as three complex pairs relative to the forward electric
amplitude. Multiply absorption_per_nm by nm³ to integrate an absorption
cross section in nm² relative to forward irradiance.

Use regular vector spherical harmonics with azimuthal order one.
The magnetic angular factors along θ,φ are (cosφ π_l,−sinφ τ_l)
and the electric ones are (cosφ τ_l,−sinφ π_l). Use i^l and i^(l−1)
respectively and (2l+1)/(l(l+1)). Obtain both internal transmission
coefficients by the Riccati Wronskian, sharing radial functions with
[miefocus](miefocus.md). Reflect z and the z field component for
the opposite wave. Density equals k Im(m²)|E|² for relative index m.
Refine multipole order for the requested points separately.

Run `node tests/mie.cjs` to integrate both extinction contributions and
absorption against the independent boundary sums. With x illumination
the density and x projection have only constant and second azimuthal
harmonics of cosine type, so two orthogonal meridians suffice.
Run `python examples/sphere_momentum.py` for a quadrature check using
the 6-cell-diameter sphere from [voxeliter](voxeliter.md). Sampling
the multipole field at the 184 shifted sites gives absorption 10922.77
vs 10894.28 nm² and signed extinction difference −38732.64 vs
−35380.73 nm². The self-consistent dipoles give −36908.70 nm².
Some field and integration errors cancel in the latter result.
These are synthetic samples, with no claim of an error bound.

球面取材料内侧极限。两束光同用实验室 x 偏振和前向电场归一化。
将多极解代入另一算法的积分点可隔离空间积分偏差。吸收积分接近
并不能说明有符号消光差或力也同样准确。


### Polarized absorption to a thermal grid / 偏振吸收与热网格

Set absorption_nodes to 2–32 with vacuum force_irradiance_W_m2.
Use the same size limits as for interior_nm. The heating object
contains a radial and polar Gauss product, the independently computed
absorbed_W, total_W from quadrature, error_W (total minus reference),
centroid_z_nm and the two power-weighted raw second_xy_nm2 moments.
Centroid and second moments are null for zero total power.

Each ring has radius rho_nm, axial coordinate z_nm, quadrature
volume_nm3, integrated watts and cos2 coefficient β. Local +x defines
zero azimuth. The x-polarized internal field has meridional components
proportional to cosφ and azimuthal component proportional to sinφ.
For meridian densities a,b at 0 and π/2, β=(a−b)/(a+b), set to zero
for a dark ring. The arc density in W/rad is therefore
watts × (1+β cos(2φ))/(2π). Dropping β can preserve total power and
centroid while losing the x,y second moment difference.

Use [map_rings](miefocus.md) with heating.rings, heating.absorbed_W
and explicit bench axes, center, source and grid. Missing cos2 defaults
to zero. The arc integral on an angular span h centered on m is
watts × [h+β cos(2m) sin h]/(2π). Keep optical error separate from
lost coverage and centroid shifts due to receiver discretization.

Run `python examples/focused_volume.py` with the pinned Physics package.
A synthetic 150 nm sphere sees 532 nm waves with relative amplitudes ±i
and 1000 W/m² per wave. Both deposit 10.8943 pW with z centroids
±13.9848 nm and second moments 4187.12 and 3461.52 nm². The thermal
example assumes a uniform cube with k=0.01 W/(m K), rear 300 K bath
and adiabatic sides and front. Compare front mean rise with
P(R+z_mean)/(4R²k) using the mapped centroid. No material transport,
interface resistance or nanoscale experimental inference is implied.

每个环保留二阶方位谐波，局部 x 沿入射电场。按网格面交点裁剪圆弧，
解析积分每段热功率。总热量、热源质心和横向二阶矩分别核对。


### General Jones states and axial torque / 球体任意偏振和轴向力矩

Set incident_xy to a unit complex pair [[Re X,Im X],[Re Y,Im Y]]
(norm tolerance 1e−12). Default x. Both waves use the same lab state.
Use a quarter-turn of the x solution at the inverse-rotated point for
the y solution, then superpose fields. Sphere cross sections and axial
force are independent of this common polarization. S1 and S2 remain
the two angular basis responses. Reported differential power uses
azimuthal averaging.

For normalized Q=|X|²−|Y|² and U=2 Re(X Y*), the ring density factor
is 1+β(Q cos 2φ+U sin 2φ). map_rings integrates both cos2 and sin2
coefficients. A first-quadrant cut receives 1/4+sin2/(2π) of a ring.
The cross_xy_nm2 moment is the heat-weighted mean of x y. For +45°
linear incidence in the preceding example it is 362.800 nm².

With explicit incident_xy and irradiance, momentum.axial_torque_N_m
is the single-beam torque and standing.axial_torque_N_m the pair
torque about the center. Each lab circular component lies in an
azimuthal sector m=±1. Rotational symmetry preserves m under scattering.
The two sectors have equal absorption efficiency by reflection symmetry.
Thus the axial torque is 2 Im(X* Y) P_abs/ω, with ω=2πc/λ in vacuum.
The sign is opposite the convention V=2 Im(X Y*). No division by net
incident flux is involved. The examples give ±3.07687×10⁻²⁷ N m
at identical total heat and spatial density for (x±iy)/√2. The test
integrates the internal dissipative overlap with the field rotated
through π/2 in both position and vector components. On the two allowed
sectors that rotation equals −i times the dimensionless axial generator.

正反两束在同一实验室坐标系指定复偏振。圆偏振反号保持发热分布，
轴向力矩反号。公式仅适用于球心在轴上、球体各向同性且环境均匀的
模型，不能将其直接用作任意物体的局部分布力矩。


### Omitted multipoles in the force / 合力级数截断

With vacuum irradiance, set force_tail=true. Read momentum.truncation
for the forward wave and standing.truncation for the pair. A bounded
result gives absolute errors for the signed extinction difference,
scattered power area, scattered axial first moment and longitudinal
force. sign is unresolved when the force may include zero. A failed
series estimate gives status unresolved. This is a real-arithmetic
tail calculation **conditional on exact retained terms**. Floating-point
error, input tolerances, shape and other modeling errors are excluded.

Let l=L+1 be the first omitted order, x=kR, m the relative index,
s=x²/2, h=s/l, b=1+1/l, t=s/(2l+3), z=t|m|². Use the normalized
Riccati functions of [miefocus](miefocus.md). For any j≥l and p≥1,
p|2j−2p+1|≥j. Thus successive irregular-series terms have absolute
ratio at most h. Require h<1. With D=1/(1−h), the normalized irregular
function is bounded by D and the derivative by D+2hD²/l.
Normalized regular functions at mx have bounds exp(z) and
exp(z)(1+2z/(l+1)). Subtract one from these positive majorants to
bound the remainders from the leading constant. Put w=m² for electric
and 1 for magnetic. Lower-bound the irregular denominator part by

    B = Re(w)+1 − |w|[exp(z)(D+2hD²/l)−1] − b[exp(z)(1+2z/(l+1))D−1].

Upper-bound the regular numerator by

    A = x^(2l+1) b exp(t+z) [|w|(1+2t/(l+1))+1+2z/(l+1)]
        / ((2l+1)!! (2l−1)!!).

Require B>A>0. Take C as the larger A/(B−A) of the two channels.
At order j both coefficient magnitudes are at most C g^(j−l) with
g=x²/((2l+1)(2l+3)), from the ratio of leading factors.
After weighting by 2j+1 the series ratio is bounded by r=x²/(2l+1)².
For complex counter amplitude q (zero if absent), let
F=4π(1+|q|)²(2l+1)/k². The two forward/backward extinction terms
together have error at most F C/(1−r) by triangle inequality.
The omitted scattered area is at most H=F C²/(1−r g) by orthogonality.
Since |cosθ|≤1, the axial moment error is at most
2√(H × retained scattering area)+H by Cauchy–Schwarz.

At the [142 nm sign discrepancy](voxeliter.md), L=4 is unresolved.
L=6 gives +8.03769×10⁻²² N with omitted-force bound 8.70×10⁻²⁵ N.
Order 15 lies inside. This addresses truncation at that one specified
radius. It cannot bound errors from changing the radius or from
replacing the sphere by dipoles.

截断界只针对指定球体和保留项精确的假设。对消光与散射动量分别
估计遗漏项，不能把该结果当作离散几何、浮点计算或材料误差的保证。


### Force over a continuous radius interval / 连续半径公差

```python
from os_photonics import solve
q = dict(task="mie", wavelength_nm=532, radius_nm=142, n=[1.5,.01],
         counter=dict(amplitude=[0,1]), force_irradiance_W_m2=1000,
         max_order=7, force_range=dict(radius_nm=[141.98,142.02], panels=64))
print(solve(q)["result"]["standing"]["radius_bound"])
```

Read radius_bound under standing if the pair is present, otherwise
under momentum. Nominal radius_nm still controls the ordinary output
and default retained order. By default only the radius varies. Require vacuum,
both size parameters ≤4 throughout the requested interval, at most
16 retained orders and 1–256 equal panels. Position and wavelength are fixed. As for force_tail, formulas use
real arithmetic. No directed rounding or bound on platform errors.

In each panel enclose x=kR by a complex disk about its midpoint.
Evaluate normalized regular and irregular Riccati series through
index 32 with disk products. With the notation of the truncation
bound, subsequent term ratios are at most 16/(66×33)<1/64. Pad the
function by the last absolute term bound divided by 63. For the
normalized derivative use twice that term, since the omitted factors
are at most 1+2p and Σ(1+2p)/64^(p−32)<2 over p≥33.
For coefficient A/D at a retained order and midpoint reference c,
bound |A/D−c| by sup|A−cD|/inf|D|. If the denominator disk includes
zero, return unresolved. Recompute the omitted-order estimate at the
largest panel radius.

Use the coefficient errors in the forward and backward amplitude sums
for extinction. By orthogonality the squared scattered error norm is
bounded by summing 2π(2l+1)(1+|q|)²/k² times the two squared coefficient
errors. Use this norm to widen the first moment and the retained norm
entering the tail estimate. Return the hull over panels. max_error_N is
the largest single panel allowance around its own central value.

At 142±0.02 nm one panel cannot resolve the sign. With 64 panels the
enclosure is inside [5.88,10.20] × 10⁻²² N. At ±0.10 nm opposite signs
occur at 142 and 142.1 nm. An interval containing zero alone does not
establish a sign change. Evaluate witnesses separately.

每个区间同时包络保留系数的变化和遗漏项。若界过宽可加密区间，
不能用离散样点替代连续包络。±0.10 nm 情况另有实际异号计算点。


### Joint material uncertainty / 折射率与半径联合变化

Optionally add index_radius to force_range. Cover all passive indices
within that dimensionless complex distance of nominal n. The radius
must be smaller than the real part of n and the earlier size limits
must hold for the full disk. No probability or dispersion is implied.

Track a complex midpoint, one linear term in the normalized real
radius deviation, one in the normalized complex index deviation and
an absolute remainder. For a product keep both linear terms by the
product rule. Bound the new remainder by midpoint magnitudes times
the other remainders plus the product of the two total variation
bounds. Convert to disks by summing coefficient magnitudes with the
remainder only where a modulus bound is needed. This retains common
first-order variations through the coefficient residual A−cD.
For index allowance δ the omitted orders use (|m|+δ)² in place of
|m|² and 2 Re(m)²−(|m|+δ)² as the lower bound for Re(m²), from
|Δ(m²)|≤2|m|δ+δ².

For the same 142±0.02 nm range and 64 panels, δ=0.00005 gives an
enclosure inside [1.20,14.87] × 10⁻²² N. For δ=0.0001 this method
is inconclusive. At δ=0.001 a separate calculation at 142.02 nm
and n=1.501+0.01i gives −5.62×10⁻²³ N, opposite to the nominal sign.
These allowances are synthetic. The 15-order boundary samples test
containment without replacing the interval calculation.

复折射率允许在以给定材料为中心的圆盘内变化，只解释其中无源的
部分。半径与材料变化共同进入系数余量。结论依赖给定误差范围，
没有材料标定或实验置信度含义。

## Correlated coefficient bounds / 相关多极系数界

In a vacuum standing-wave request add
`coefficient_range={"radius_error_nm":.02,"index_radius":.00015}`.
Use a nonnegative radius tolerance and an index disk staying within
the passive positive-real range. Require exterior size ≥1e−4, exterior
and interior sizes ≤4 and at most 16 orders. Inspect
standing.coefficient_range.status before reading its terms. Each
electric a or magnetic b coefficient lies in

    center + radius u + index v + disk(error),

with complex pairs, u real in [−1,1] and v complex with |v|≤1.
Use the **same** u and v in every term, corresponding to the stated
tolerances times u and v. For a quotient A/B use the nominal coefficient
and first variations in a trial affine form q. Bound the remainder by
the upper modulus of A−qB divided by the lower modulus of B. Use the
same normalized radial series and product bounds as for force_range.
A denominator crossing zero in the enclosure gives unresolved.

amplitude_tail bounds either omitted one-beam angular amplitude. Multiply
by 1+|counter amplitude| for a pair. For the first omitted order l use
the common coefficient majorant C from force_tail. On [−1,1],
|π_l|=|P′_l|≤l(l+1)/2 by the expansion in lower Legendre polynomials.
The identity τ_l=l(l+1)P_l−μ π_l gives a combined bound 2l(l+1).
Hence the tail is at most 2(2l+1)C / (1−(x_max/(2l+1))²).
These are exact-arithmetic formulas. They omit floating-point errors.
Run `node tests/mie.cjs` and see [two-line inversion](radialsphere.md).

真空双束计算可返回随半径与复折射率变化的一阶相关形式及余项圆盘。
各阶共用同一无量纲实半径增量和复材料增量。单束振幅尾界需按反向
振幅放大。若分母界含零则未决。未计浮点误差。

### Finite contrast increments / 有限梯度增量

Run `python benchmarks/finite_increment.py` after installation with NumPy
and SciPy. The [registered experiment](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230637949)
uses vacuum, spin +1 in a common lab basis, counter amplitude i at
the center, 1000 W/m² per wave, and the half-core index profile of
[the force study](graded_spatial.md#homogeneous-force-anchor--均匀球力基值).
For each scalar J, compute Mie(0) + voxel(d) − voxel(0). Use a matched
corrected grid for both full solves. This subtracts observable biases,
whereas graded_contrast.py subtracts complex amplitudes. No local
derivative enters this prediction. Only the symmetric sphere references
use absorption divided by angular frequency for axial torque.

The four columns of each JSON array are force (N), torque (Nm), net
inward power (W), and scattered power outside m=1 (W). Keep that last
power at its actual target value in both scores. Refinement compares
orders 12/16 for Mie and the graded ODE, and polar nodes and azimuthal
cutoffs 12/16 for the lattice. The increment score also checks the
two discrete inputs before subtraction.

| group | method | force | torque | net | other | all four |
|---|---|---:|---:|---:|---:|---:|
| 32 cases from the force study | direct | 18 | 1 | 1 | 27 | 1 |
| same | increment | 31 | 13 | 13 | 27 | 11 |
| 8 held cases | direct | 3 | 0 | 0 | 6 | 0 |
| same | increment | 8 | 0 | 0 | 6 | 0 |

新留出取轴 [3,−1,2]，横向 [1,3,0]，七格，半径 136、153 nm，
波长 473、578 nm，梯度 ±0.015。两次全解做标量差后，留出轴向力
全过，净功率和轴向力矩仍全败。原 32 项中，159 nm 半径、594 nm、
−0.025、六格的力误差 −1.2475e−22 N，仍超过 5%。合成结果未检验
任意材料、角分布修正或实测力矩。

### Installed increment study / 安装包增量对照

```sh
python -m os_photonics --python-example graded_increment | python -m os_photonics.graded_increment
python -I tests/graded_increment.py
python benchmarks/matched_increment.py
```

With NumPy, SciPy and Node installed, call
`os_photonics.graded_increment.compare(**case)`. Supply one target pair
per gradient, coarse then fine in the four SI columns above. Save the
request with the result. The example contains the first radial ODE pair
from the benchmark. Targets are caller inputs and are never fitted.
Supply orthogonal axis and transverse triples (normalized internally).
In vacuum at radius R, the material is 1.5+0.01i + d(max(0,2r/R−1)−17/32),
|d| ≤ 0.1. Use the beam convention above with the corrected
match_sixth sphere. Choose point, shell or matched
[radial sampling](voxeliter.md#radial-sampling-at-zero-contrast--均匀基点的径向取样).

Each column has an absolute cap and resolution floor. Test both
reference and prediction refinement, including the individual terms
of the increment. The first three require each magnitude above its
floor, equal signs, and a relative error at most relative as well as
the absolute cap. The last has zero reference and only an absolute cap.
An unresolved column fails. computed indicates execution, not joint
acceptance. A failed moment fit returns unresolved_sampling and no rows.
Changing grid spacing requires a new call. Order refinement alone
cannot bound grid error.

On the [registered matched ramp](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230768436)
the increments pass force in all 32+8+12 cases. In the first 32,
torque, net, other and joint pass 7, 5, 27 and 5. This loses six
joint passes compared with point sampling. Both held groups fail
every torque and net test. The last group uses axis [1,1,1],
transverse [1,−1,0], R=142.08 nm, 532 nm, grids 6/7/8 and
d=±0.004, ±0.012.

接口按梯度接收两档外部参照和四项预算。前三项需分辨、同号且同时
满足绝对与相对误差。非目标功率直接检查绝对上限。单调矩匹配的
轴向力增量估计 52/52，但原 32 项联合仅 5/32，另两组力矩及净功率
均为零项通过。内置首例力矩合格而净功率失败，仍判联合失败。

### Heat error in the matched increment / 匹配增量的吸热误差

After installing, from the checkout with NumPy, SciPy and Node:

```sh
python benchmarks/matched_increment.py > matched.jsonl
python -I benchmarks/heat_increment.py < matched.jsonl
python -I tests/heat_increment.py
```

For each synthetic case above, `os_photonics.heat_increment.split`
decomposes the **signed** net power error in W. Use arrays of N volumes
(nm³), complex absolute indices and N×3 complex peak fields divided by
the forward electric amplitude. All fields share the same origin, phase,
Cartesian axes and site order. For k in inverse nm and forward irradiance
I in W/m², H(n,E) = 1e−18 I k Σ V Im(n²) |E|².

Start with graded ODE power minus homogeneous Mie power. Difference the
successive estimates below. A,B denote the homogeneous and graded
continuum fields sampled at the sites, C,D the corresponding voxel
fields. Indices h,p,f are homogeneous, point sampled and moment matched.

1. H(p,B) − H(h,A) tests sampling, including the site volumes.
2. H(f,B) − H(h,A) changes only the heat weights.
3. H(f,C+B−A) − H(h,C) changes the base field in both terms.
4. H(f,D) − H(h,C) replaces the complex field increment.

This order assigns interaction terms to the later substitution.
The mode contribution is the change in Σ(1−m)Pₘ/ω. Add it to the
summed power errors divided by ω to recover the torque error. The
control supplies exact reference net power while retaining this mode
change, the estimated force and actual target sidebands. It requires
the answer in advance and serves only to locate error.

In [52 frozen comparisons](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231708440)
the largest absolute term is the weight change in 17/32, 6/8 and 8/12,
and the field increment in the remaining 21. The control passes all
four gates in 27/32, 6/8 and 12/12. Two torque failures persist even
with exact net power. Maximum closure errors are 1.26e−22 W and
3.38e−38 Nm.

同点取连续场，逐步替换折射率热权、基场和复场增量。按此顺序，
热权项在 31/52 项中绝对值最大，场增量项占其余 21 项。各项可相消。
借用参照净功率的对照联合 45/52，仍有两项力矩失败。原方法联合
5/52，旧体素绝对力矩 0/24 均保留。以上为合成归因，不能据此
把外部动量通量当作局部吸热分布。

### Angular closure / 按角度复核

Run `python benchmarks/angular_increment.py < matched.jsonl` on the same
file. [Frozen trial](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231749992).
Sum Cartesian dipoles with outgoing phase exp(−ik n·r), then Fourier
transform both tangent components around the beam axis. Use 12/16
Gauss nodes **per hemisphere**, 33/49 azimuths and the same multipole
orders 12/16. The order of hemispheres is backward then forward.
The first moments integrate cos θ times power in W. Extinction is
ordered forward then reverse. At the poles combine both components
before the incident projection. The two raw fields (uniform and
graded) agree with the Fourier–Bessel receiver to 5.78e−34 N,
8.33e−41 Nm, 3.11e−25 W net and 6.88e−30 W outside m=1.

In the hybrid subtract the uniform dipoles from the graded dipoles,
then add a homogeneous single-layer analytic solution to m=1 before
squaring. This repeats the complex subtraction idea of graded_contrast
on matched sites. It changes the sidebands themselves. Its scattered
power cannot be combined with the direct local heat balance.

| Group | Direct angles | Hybrid angles | Hybrid torque | Hybrid net | Hybrid joint |
|---|---:|---:|---:|---:|---:|
| 32 | 8 | 18 | 3 | 2 | 2 |
| 8 | 0 | 4 | 0 | 0 | 0 |
| 12 | 0 | 12 | 0 | 0 | 0 |

For the separate angle test require max |ΔS| ≤1e−4 and refinement
≤1e−7 for the m=1 projection of both dimensionless amplitudes at
0, 17, 45, 83, 90, 129, 164 and 180 degrees. Errors store real and
imaginary parts in S1,S2 order. Force and hybrid sidebands pass all
52, yet every absolute net and torque error grows relative to the
scalar increment. The 488 nm historical comparison remains separate.

两半球分别积分，保留两束消光、各模态功率和一阶矩。复振幅相减再加
均匀解析解，八角双分量过关由 8/52 到 34/52，但相对标量增量法，
52 项净功率和轴向力矩误差全部增大，联合仅 2/52。独立角积分仍共享
同一批偶极矩，不能证明空间离散准确或恢复真实热源。

### Response in signed gradient / 正负梯度响应

[Registered inputs](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231825434).
Use the matched.jsonl file above. The first script adds four checks at
147 nm radius, 499/621 nm, d=±0.03, grid 7 and beam axes [2,−3,1],
[3,2,0]. Save its JSONL to reuse the discrete solves.

```sh
python benchmarks/radial_probes.py < matched.jsonl > probes.jsonl
python -I benchmarks/radial_response.py < probes.jsonl
```

For each of the first three observables F, use the constant F(0),
linear d[F(h)−F(−h)]/(2h) and quadratic d²[F(h)+F(−h)−2F(0)]/(2h²).
Use h=0.0005 then 0.00025, orders 12 then 16. Build radial terms by
midpoint layers in the outer half with 64/128 then 128/256 subdivisions,
extrapolating (4 fine − coarse)/3. No graded reference enters prediction.
The remainder variant adds the actual matched lattice solution minus its
own polynomial, retaining its full non-target power. Pure radial terms
have no such modes by symmetry. Include individual terms in the two-level
resolution check. Changing multiple settings together only tests their
combined shift. Report absolute estimates, target differences and
per-channel decisions with the same budgets as the matched study.

| Cases | Radial linear | With remainder | Radial quadratic | With remainder |
|---|---:|---:|---:|---:|
| 32 | 8 | 21 | 24 | 22 |
| 8 | 0 | 4 | 4 | 3 |
| 12 | 6 | 12 | 12 | 12 |
| 4 | 0 | 0 | 1 | 1 |

Both quadratic estimates pass torque and net power on 56/56. The
force shift exceeds 1e−28 N in 15 pure and 16 remainder cases. The
remainder still fails the non-target power limit in seven cases.

同心分层球正负扰动给出一次、二次响应，另加同阶体素余项检验。
二阶两法力矩和净功率各 56/56，但力未分辨分别有 15 和 16 项。
表内为四量联合数。保留单独体素失败。径向基值及各阶导数依赖球
对称，不能从这里推出非球形散射体的精度。

### Step extrapolation / 步长外推

```sh
python benchmarks/radial_steps.py < probes.jsonl > steps.jsonl
python -I benchmarks/radial_response.py --extrapolate < steps.jsonl
python -I tests/symmetric_response.py
```

[Additional comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231863086).
Use `os_photonics.symmetric_response.terms(value=F(0), inner=[F(-h), F(h)],
outer=[F(-2*h), F(2*h)], step=h, offset=d)` on real scalars or equal
shaped arrays. Sum along axis 0 for the quadratic estimate. Combine
each nonconstant term as (4 inner − outer)/3 to cancel the leading
even step error for smooth responses. Large offsets amplify roundoff
and the higher powers of d remain unbounded.

On the same 56 synthetic cases use h=0.001 then 0.00025. Linear joint
counts are 14 without and 39 with the lattice remainder. Quadratic
joint counts become 56 and 47. Pure radial non-target power vanishes
by construction. With the remainder seven sideband failures persist
and both signs at 153 nm radius, 578 nm wavelength, grid 7 miss the
force resolution threshold (up to 1.31e−28 N). The earlier unextrapolated
scores above stand.

同一组试验另用两对互不重合的步长外推。纯径向二阶联合 56/56，
加体素余项 47/56。七项非目标模态超限，两项力仍未分辨。跨档差
不包含未知高阶项，不能用于承诺其他梯度的误差界。

### Predicting a new gradient / 新梯度预报

```sh
python -m os_photonics --python-example radial_forecast | python -m os_photonics.radial_forecast
python -I tests/radial_forecast.py
python benchmarks/radial_forecast.py
```

Use `os_photonics.radial_forecast.predict(**case)` with NumPy. Only
the last comparison also needs SciPy. Supply a complex mean_index
as [real, imaginary], replacing 1.5+0.01i in the half-core ramp above.
All real gradients share one set of layer solves. Use vacuum wavelength
and radius in nm, 0.5 ≤ kR ≤ 3 and |d| ≤ 0.1. At both profile endpoints
and probe steps require Re n ≥ 1, Im n ≥ 0 and kR |n| ≤ 4.
Use exp(−iωt), forward +z and the same (x+i spin y)/√2 unit vector
for both waves. Set spin to ±1 and counter to the reverse amplitude
[real, imaginary] at the center. Irradiance is forward only in W/m².

Each level returns the three additive terms and their sum in keys
order, together with the separately expanded S1,S2 as [real, imaginary]
at each polar angle in degrees. The from_field array recomputes fluxes
from the quadratic amplitudes on the full quadrature. The closure array
subtracts the quadratic observables from those fluxes. Squaring a
quadratic amplitude introduces third and fourth powers of d. A small
step shift cannot control this discrepancy. computed only records
evaluation. Use separate budgets for each quantity.

[Independent ODE comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231912461)
with the same four flux gates and separate eight-angle gate as above.
Each cell is the number passing out of 16. Closure requires both levels
within 3e−17 W net and 1e−32 Nm torque.

| Mean index | abs(d) | Flux polynomial | From field | Angles | Closure |
|---|---:|---:|---:|---:|---:|
| 1.5+0.01i | .009 | 16 | 16 | 16 | 16 |
| same | .035 | 16 | 8 | 16 | 8 |
| same | .08 | 0 | 0 | 12 | 2 |
| 1.61+0.025i | .009 | 16 | 16 | 16 | 16 |
| same | .035 | 10 | 6 | 16 | 9 |
| same | .08 | 0 | 0 | 12 | 0 |

安装接口只需 NumPy。输入体积平均复折射率和实梯度，返回力、力矩、
净功率和非目标功率的二阶预报，并从复幅另算通量。收敛检查与物理
准确性需分别判断。96 项合成输入中，18 项直接展开力未分辨，37 项
八角通过却未闭合。最大梯度两种通量预测均为 0/32 联合通过。

### Interpolation over gradient / 梯度区间插值

Add `nodes=3`, `5` or `9` to the radial_forecast call to interpolate
on d = 0.1 cos(jπ/(nodes−1)) including both endpoints. The same index
restrictions then apply to the full gradient range. The samples array
lists these gradients. Each terms row is one Chebyshev coefficient
multiplied by its basis function at the requested gradient, starting
at degree zero. The default remains the local quadratic study above.
The two levels test layer and multipole sensitivity at fixed node count.
Change nodes separately to test interpolation sensitivity.

Run `python benchmarks/gradient_nodes.py` for the
[registered transfer](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231959148).
On the earlier 96 inputs the three-node polynomial passes 44 flux
tests, its field reconstruction 19, angles 80 and closure 18.
At 154 nm radius, 459 nm wavelength, mean 1.68+0.003i and
d=±0.023, ±0.067, ±0.097 with both drives, the respective counts are
4, 0, 4 and 0 of 12. Five and nine nodes each pass every test on
both sets. None of these gradients is an interpolation node.

三个节点的二次插值与零点附近二阶展开的误差不同。五、九节点
各在 96 项及另 12 项留出通过，但测试点之间仍缺少误差界。以上
仅适用于给定径向族，不改变体素绝对力矩判定。

### Checking a predicted zero / 核对预测零点

For interpolation, models contains the Chebyshev coefficients for
the fluxes in keys order at both levels. At normalized argument 10d
evaluate each column with numpy.polynomial.chebyshev.chebval.
Coefficients are floating-point estimates.

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232285654).
Run `python -I benchmarks/gradient_zero.py` with NumPy and python-flint.
At 532 nm, reverse amplitude i and spin +1, use radii 142.08, 142.10,
142.12 and held 142.04, 142.16 nm. The rounded polynomials have
one real zero each on [−0.1,0.1] by endpoint signs and exact rational
Bernstein bounds on their derivatives. Round the fine zero to twelve
decimal places. Check both neighboring gradients with the independent
radial ODE and its multipole tail, requiring force above 1e−28 N in
magnitude. Non-target power is zero by spherical symmetry.

| Nodes | Opposite at ±1e−4 | Joint endpoints | Opposite at ±1e−6 | Joint endpoints |
|---|---:|---:|---:|---:|
| 3 | 5/5 | 8/10 | 1/5 | 0/10 |
| 5 | 5/5 | 10/10 | 5/5 | 10/10 |
| 9 | 5/5 | 10/10 | 5/5 | 10/10 |

Torque and net power pass all 60 checks. Opposite signs imply a
continuum zero in the bracket. Monotonicity of the fitted polynomial
alone says nothing about uniqueness in the continuum model.

导出两档力、力矩及功率的切比雪夫系数。插值多项式本身可证单调，
但三节点估计在较窄邻域只有一组真实模型端点反号，且十端的力
都未通过联合判据。此处检查解析模型，不涉及实测弱力。

### Local continuum monotonicity / 连续模型局部单调性

Run `python -I benchmarks/gradient_zero.py > zeros.jsonl` then
`python -I benchmarks/gradient_secant.py < zeros.jsonl`. Use python-flint
in a single thread. The API `os_photonics.force_curvature.bound`
takes decimal strings or integers and returns Arb bounds. It assumes
a passive isotropic sphere in vacuum, nonmagnetic material, a unit
common lab polarization and reverse amplitude i. The force is axial.

Let the complex index be n₀+d g with n₀=a+ib, |g|≤G=17/32 real.
Take a complex d disk of radius r around any real point with |d|≤D.
Write δ=G(D+r). Require a>δ and b>Gr. Then the permittivity has
imaginary part at least η=2(a−δ)(b−Gr) and the susceptibility has
magnitude at most C=(|n₀−1|+δ)(|n₀+1|+δ).

The incident field and the same field with the reverse sign flipped
both have squared L² norm 2V in the sphere of volume V. Their
interference terms are odd along the beam axis. At every complex
parameter in this disk the medium is still passive. With k in inverse
nm and field normalized to unit incident amplitude, the optical
theorem bounds absorption by extinction, hence

    k η ‖E‖² ≤ k C √(2V) ‖E‖.

Both the ordinary and the sign-flipped extinction integrals are
therefore bounded in modulus by A=2kVC²/η in nm², even before
taking the imaginary part. The latter integral gives the difference
of the two extinction contributions. Scattering is at most A too.

The field depends holomorphically on d. Locally the strictly lossy
reference problem has a bounded outgoing inverse for polarization
sources by the same work estimate. A sufficiently small change of
permittivity gives a convergent Neumann series. Uniqueness joins these
neighborhoods throughout the disk. Continue the real-axis imaginary
part of an analytic function f by (f(z)−conj(f(conj(z))))/(2i).
In the scattered first moment replace each squared modulus by
f(z)conj(f(conj(z))). Cauchy–Schwarz and |cos θ|≤1 bound that
continued moment by A. For forward irradiance I in W/m² this gives
an analytic force bound M=2 A I 10⁻¹⁸/c. Cauchy's derivative estimate
on the disk yields |F″|≤2M/r².

For the secant over an interval of half-width h, the derivative
differs from its interval average by at most h sup |F″|. This follows
by averaging distances from any point to the interval. A larger
absolute secant slope proves strict monotonicity. Also require both
endpoint enclosures to exclude the weak range and have opposite
signs for a unique interior zero.

[Five frozen radii](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232327106).
Use D=0.004, r=0.012. Center each bracket on the nine-node prediction
rounded to 12 places. Endpoint radial enclosures at orders 10 and 12
overlap and exclude |F|≤1e−28 N for all 30 endpoints. All brackets
have opposite signs. For h=1e−6 none of the five secants establishes
uniqueness. At h=1e−8 and 1e−9 all five do. These are local results.
Additional zeros outside the certified brackets have not been excluded.

耗散上界约束复梯度圆盘内的散射和两束消光差，再由柯西估计得到
实梯度力的二阶导数界。对五个半径，半宽 1e−6 虽有反号但割线无法
证唯一。缩至 1e−8 和 1e−9 后各五个区间都能判局部唯一。仅对
指定连续球模型成立，不能转为试验精度或一般体素误差界。

### Two nested secants / 双尺度割线

Run `python -I benchmarks/gradient_secant.py --cubic < zeros.jsonl`.
Use D=0.005 and the same disk radius. Pass pairs in increasing
gradient order to `os_photonics.force_curvature.cubic`. The outer
pair spans ±h, the inner pair ±h/2. Bound the cubic Taylor polynomial
at each of the four points by enlarging the force ball by M u⁴/(1−u)
where u is distance from the center divided by r. Solve for the odd
terms using half-differences and for the quadratic term using averages.

Write the polynomial as Σ aⱼ tʲ with t the offset divided by h.
The omitted terms in the t derivative are bounded by
M q⁴(4−3q)/(1−q)² for q=h/r. If |a₁| exceeds this plus
2|a₂|+3|a₃|, the derivative keeps its sign. The reported derivative
bounds divide by h. Use the upper endpoint of variation_N as a cap.

[Registered checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232374084)
require both ODE orders at all four points to overlap and clear
the weak force floor. The output stores outer then inner pairs.

All 60 paired evaluations pass these checks. The five local roots
are unique for h=1e−6 and h=1e−4 by this criterion. At h=0.001 all
five still have opposite endpoint signs but the derivative test is
inconclusive. The original single-secant failures remain recorded.

利用内外两对取值，先以解析余项包住三次多项式值，再控制导数。
半宽 1e−6 和 1e−4 时五组均可证局部唯一。半宽 .001 时五组都
仅证存在，三次界不能排除额外零点。

### Derivative from multiple intervals / 多点区间导数

Run `python -I benchmarks/gradient_derivative.py < zeros.jsonl`.
[Fixed nodes](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232407176)
use the same five centers at h=0.001 with D=0.005 and r=0.012.
For n scaled nodes tⱼ in [−1,1], call
`os_photonics.force_curvature.derivative` with Arb inputs at a fixed
working precision. Add M uⁿ/(1−u) in both directions to the computed
numerical interval at tⱼ, where u=|tⱼ|h/r. Solving the Vandermonde
system encloses the first n Taylor coefficients. The derivative
tail in scaled coordinates is bounded by

    M qⁿ [n − (n−1)q] / (1−q)²,     q=h/r.

Compare the absolute linear coefficient to the sum of this bound
and the absolute higher coefficients multiplied by their degrees.
A derivative interval containing zero is inconclusive. Independent
intervals for node remainders lose correlations and direct interval
elimination can enlarge the enclosure further.

The 50 input points agree across the two ODE orders. Direct interval
elimination fails to establish monotonicity in all five cases for each
degree 4, 7 and 9. The opposite endpoint signs remain valid.

半宽 .001 时取十个位置及其子集。两档径向方程在 50 点均相容，
但四、七、九次直接区间消元均未能证明单调性。不能由导数区间含零
推断存在其他零点。

### Reusing the same endpoint data / 复用同一批取值

```sh
python -I benchmarks/gradient_derivative.py < zeros.jsonl > values.jsonl
python -I benchmarks/gradient_remainders.py < values.jsonl
```

Use only the matching, unchanged synthetic output. The second script
reads back the printed Arb balls and rechecks the endpoint conditions.
Pass method="inverse" to derivative to enclose the inverse matrix W
before multiplying by the enlarged right hand side. The default
method="direct" retains the previous interval solve.

For method="shared" (n≤20), write vⱼ as the column of node powers
tᵢʲ. The contribution from omitted order j to the inferred coefficients
is one scalar times W vⱼ. For n≤j<20, add M qʲ times each absolute
component of W vⱼ to the corresponding coefficient radius. This
combines signed node weights before taking absolute values. At j≥20
use the geometric remainder per node. Keep the full derivative tail
starting at n. Each coefficient interval must overlap the direct one.

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232448217).
All three methods remain inconclusive at degree four. At degrees seven
and nine both alternatives certify a unique continuous-model root on
all five brackets of half-width 0.001. The direct method still certifies
none. No claim is made outside those brackets.

先包住矩阵逆，再乘含余量的取值向量。另一种做法让各取样点共用
同一高阶系数，先按列求和再放宽。两法在七、九次各通过五组，
四次仍未决。原直接消元失败不变。只证明合成模型区间内的唯一性。

### Torque at the force zero / 零轴向力处的力矩

```sh
python -I benchmarks/zero_power.py < zeros.jsonl > power.jsonl
python -I benchmarks/zero_torque.py < power.jsonl
```

Use unchanged inputs from gradient_zero.py. The
[registered trial](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232496621)
checks opposite strong signs at the two endpoints a distance 1e−9
from the rounded prediction. For this spherical spin +1 model all
scattered power has m=1, so the torque at any zero inside is the
net power there divided by angular frequency.

For net power use ordinary extinction minus scattering. The same
analytic modulus estimate applies as for force times c, since the
angular weight now equals one and the incident norm is unchanged.
Enclose the power on the entire bracket by the hull of the endpoint
powers enlarged by half the squared half-width times a second
derivative bound. Use either the disk estimate or the shared Taylor
coefficients from ten points on the wider interval. In the latter
method bound the omitted second derivative by differentiating
M qⁿ/(1−q) twice in q and dividing by r². The derivative function
returns curvature_N in the units of the supplied observable per
squared gradient. In this application that observable is in W.

All five brackets meet the power and torque resolution budgets with
either method. At their fixed centers the 3, 5 and 9 node predictions
meet the absolute and relative power and torque gates against each
whole enclosure. No signed force decision is scored at zero.

球对称模型零轴向力附近仍有吸收力矩。用端点净功率及二阶导数界
覆盖整个根区间，再与中心插值比较。两个包络均在五组通过，力矩
结论仅适用于同一实验室圆偏振和指定连续模型。此处不作力方向判定。

### Voxel comparison near a zero / 零点附近的体素对照

```sh
python -I benchmarks/zero_torque.py < power.jsonl > torque.jsonl
python -I benchmarks/voxel_zero.py < torque.jsonl
```

[Registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232530030)
at the five fixed centers, grids 6/7/8 and +z and [1,1,1] axes.
The reference encloses the entire narrow gradient bracket. Compare
torque, net power and actual non-target power in that order.
The last two methods replace the net term with the five-node radial
prediction. They retain either the full mode correction to torque
or its change from the uniform lattice.

| Method | Torque | Net | Other | Joint first 18 | Joint held 12 |
|---|---:|---:|---:|---:|---:|
| Direct | 0 | 0 | 30 | 0 | 0 |
| Increment | 24 | 23 | 30 | 17 | 6 |
| Direct with radial net | 30 | 30 | 30 | 18 | 12 |
| Increment with radial net | 30 | 30 | 30 | 18 | 12 |

All direct and increment force magnitudes at the rounded centers
exceed 1e−28 N. Direct exceeds 3e−22 N in 15 cases, increment in
none. Neither net substitution changes the force. The actual
continuum root has zero force, so no sign score enters this table.

直接体素净功率与力矩各 0/30。改用径向五节点净功率后，保留全部
模态力矩修正或其增量，两者的三项联合都为 30/30。此替换依赖已知
球对称材料，并未修正体素内场。力只比较中心估计与零的距离，不能
把中心与真实零点混同。保留旧 0/24 和 0/18。
