# Matrix-free cubic dipoles / 无矩阵立方格偶极求解

Run `node tests/voxeliter.cjs` from the checkout with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下示例均为合成计算。
The examples use synthetic indices.

```js
const solve = require('./os_photonics/voxeliter.cjs')
const cells = []
for (let i=-2; i<=2; i++) for (let j=-2; j<=2; j++) for (let k=-2; k<=2; k++) {
  if (i*i+j*j+k*k<=2.5**2) cells.push({ijk:[i,j,k],n:[1.5,0.01]})
}
const input = {
  task:'voxeliter', wavelength_nm:532,
  pitch_nm:50*Math.cbrt(4*Math.PI/(3*cells.length)), cells,
  max_cells:256, max_iterations:80, restart:12, rtol:1e-10, balance_rtol:1e-7
}
const r = solve(input)
console.log(r.status,r.budget,r.history)
if (r.status==='converged') console.log(r.scattering_nm2,r.balance_error_nm2)
```

## Physical model / 物理模型

Use the [voxel](voxel.md) cubic grid convention. Provide one pitch_nm,
unique integer positions ijk and absolute refractive indices n or [n,κ]
at the vacuum wavelength. The default origin_nm is [0,0,0] at ijk zero.
Use right-handed xyz and exp(−iωt). background_n is real positive
(default 1). The default unit electric wave travels along +z polarized
along +x. Optional direction and polarization use [dipole](dipoles.md)
conventions. Preserve inputs and material sources when saving results.

沿用[体素](voxel.md)立方格约定，给定格距 pitch_nm、互异整数坐标
ijk，以及真空波长处的绝对折射率 n 或 [n,κ]。默认 origin_nm 为
[0,0,0]，对应 ijk 为零的格心。采用右手 xyz 坐标和 exp(−iωt)。
背景折射率 background_n 为正实数，默认 1。默认单位电场沿 +x 偏振，
向 +z 传播。direction 与 polarization 沿用[偶极](dipoles.md)约定。
保存结果时附上输入和材料来源。

For pitch d, host wave number k and permittivity ε relative to the host,
the static volume polarizability is α₀ = 3d³(ε−1)/(4π(ε+2)).
Each point uses α = α₀/(1 − 2i k³ α₀/3) directly. The implementation
evaluates the outgoing electric Green tensor G for each distinct pair
during every operator application. It solves (I − G α) E = E_inc
for the exciting fields. Pair blocks are never assembled. The original
64-site direct solver is unchanged. Both approximations omit intra-cell
variation, higher multipoles and material interfaces within a cube.
Require small host_kd and max_internal_kd and independently refine shape.

格距 d、背景波数 k、相对背景介电常数 ε 对应静态体积极化率
α₀ = 3d³(ε−1)/(4π(ε+2))。各点直接使用 α = α₀/(1 − 2i k³ α₀/3)。
每次算子作用时按点对计算出射电场格林张量 G，求解激励场
(I − G α) E = E_inc，不组装点对矩阵。原有 64 格直接求解器保持不变。
两种近似均未解析格内场变化、高阶多极或格内材料界面。
host_kd 和 max_internal_kd 应足够小，几何形状需独立加密。

## Work and stopping / 成本与停止判据

Restarted complex GMRES starts at the incident field. It uses two
orthogonalization passes and unitary plane rotations. The relative
residual is ‖E_inc − (I − G α) E‖₂ / ‖E_inc‖₂. history stores this
explicitly recomputed value initially and after each restart cycle,
including the final partial cycle. matvecs counts checks and Krylov
steps. Only Krylov steps count against max_iterations (default 80,
allowed 0…512). restart defaults to 12 (1…64), rtol to 1e−10.

复数重启 GMRES 以入射场为初值，使用两次正交化和酉平面旋转。
相对残差为 ‖E_inc − (I − G α) E‖₂ / ‖E_inc‖₂。history 记录初值和
每个重启周期后显式重算的残差，含最后未满周期。matvecs 包括残差
核对和 Krylov 步。只有 Krylov 步计入 max_iterations（默认 80，
范围 0…512）。restart 默认 12（1…64），rtol 默认 1e−10。

In pair mode optionally set pair_cache_bytes (nonnegative integer,
default 0). The first application retains as many complete direction
and scalar Green coefficients as fit, in traversal order. Each record
uses seven doubles or 56 bytes. Later applications in this solve reuse
the records, recomputing the remaining pairs. No geometry or frequency
cache crosses solves. Read budget.pair_cache_bytes for the planned
array size, separate from Krylov storage. The sphere momentum example
allows 1 MiB per solve. This changes neither traversal nor tolerances.

点对模式可用 pair_cache_bytes 限定单次求解内的缓存容量，每对缓存
方向和两个复系数，占 56 字节。默认关闭。预算不足的部分仍按原顺序
计算。不同求解之间不复用，缓存开销与迭代基底另计。

For N sites, max_cells defaults to 256 and can range from 1 to 1024.
Each operator call visits N(N−1)/2 pairs with O(N²) work. basis_bytes
estimates the storage for restart + 1 vectors of 3N complex doubles.
Allow additional work vectors, small projected systems, runtime overhead
and angular samples. Time at the upper limits is unverified. Choose
a budget appropriate to the calculation.

N 为格数。max_cells 默认 256，范围 1…1024。每次算子作用访问
N(N−1)/2 个点对，耗时 O(N²)。basis_bytes 估算 restart + 1 个
3N 维复双精度向量的基底存储量，另需工作向量、小型投影系统、
运行时开销和角采样内存。未验证上限规模的耗时，请按实际计算设预算。

| status | Interpretation | 含义 |
| --- | --- | --- |
| over_budget | Cell count exceeds the budget. No solve. | 格数超预算，未求解 |
| iteration_limit | Recomputed residual exceeds rtol. No cross sections. | 残差超限，无截面 |
| breakdown | Projected linear solve failed. No cross sections. | 投影系统失败，无截面 |
| power_unresolved | Linear residual passed, optical balance failed. Inspect diagnostics. | 线性残差通过，功率平衡失败，仅供诊断 |
| converged | Both numerical checks passed for this grid. | 当前网格两项数值检查通过 |

Cross sections are in nm². Extinction uses incident work, absorption
uses material loss, and scattering uses angular integration. fields:true
includes complex far-field samples. balance_error_nm2 equals extinction
minus scattering minus absorption. Its absolute limit is balance_rtol
(default 1e−7) times the larger of absolute extinction and scattering
plus absorption. Refine polar_nodes and azimuth_nodes independently.
An ill-conditioned system can have a small residual and appreciable
field error. Neither check verifies shape accuracy.

截面单位 nm²。消光取入射场做功，吸收取材料耗散，散射采用角积分。
fields:true 返回复远场采样。balance_error_nm2 为消光减散射再减吸收。
其绝对限值为 balance_rtol（默认 1e−7）乘消光绝对值和散射加吸收两者
中的较大值。应独立加密 polar_nodes 和 azimuth_nodes。病态系统即使
残差小也可能有明显场误差，两项判据均无法验证形状精度。

## Sphere comparison / 球体对照

For the example above and nearby grids use the [spherecheck](spherecheck.md)
center masks with matched volume, radius 50 nm. The direct [Mie](mie.md)
reference gives 331.70326, 222.25353 and 109.44973 nm² for extinction,
scattering and absorption. The last three columns are signed relative
errors in percent.

页首算例及相邻网格均按 [spherecheck](spherecheck.md) 格心规则生成，
体积匹配半径 50 nm 的球。[Mie](mie.md) 参考消光、散射与吸收截面
分别为 331.70326、222.25353、109.44973 nm²。表末三列为带符号百分比误差。

| N | Iterations / 迭代 | Residual / 残差 | Extinction / 消光 | Scattering / 散射 | Absorption / 吸收 |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 32 | 11 | 8.12e−11 | +0.068 | +0.327 | −0.459 |
| 81 | 13 | 9.76e−11 | +0.716 | +0.815 | +0.513 |
| 136 | 14 | 3.63e−11 | +0.850 | +0.904 | +0.739 |

The 81-cell grid uses 243 complex unknowns, 16 operator applications
and about 50,544 bytes of basis storage. Its power residual is about
−4.28e−9 nm². Shape errors do not decrease monotonically. Tests also
compare complex fields, moments and powers to the direct three-cell
solve and distinguish iteration exhaustion from angular aliasing.

81 格共有 243 个复未知数、16 次算子作用，基底约占 50,544 字节。
功率残差约为 −4.28e−9 nm²。形状误差未单调下降。测试还与三格直接解
核对复场、偶极矩和功率，并区分迭代耗尽和角采样不足。

## Partial-volume sphere / 球面部分体积离散

```python
from os_photonics import solve
case = dict(task="voxeliter", wavelength_nm=532,
            sphere=dict(radius_nm=50, n=[1.5, 0.01], diameter_cells=4))
r = solve(case)["result"]
if r["status"] == "converged":
    print(r["scattering_nm2"], r["absorption_nm2"], r["sphere"])
    irradiance_W_m2 = 1000
    watts = [irradiance_W_m2 * 1e-18 * m["absorption_nm2"] for m in r["moments"]]
    print(sum(watts))  # about 1.091e-13 W
```

Use sphere in place of cells, pitch_nm and origin_nm for one
nonmagnetic sphere. Specify absolute index n, positive radius_nm and integer
diameter_cells D from 2 to 11. center_nm defaults to [0,0,0]. The host,
illumination, phase reference, GMRES limits and angular controls are unchanged.
The grid spans the diameter with pitch h=2R/D. A site represents each cube
with nonzero material volume. The same max_cells limit applies before GMRES.
For example D=7 needs 275 sites, exceeding the default 256. The extra real
self interaction requires one additional quadratic setup pass.

For each cube integrate exact circular slice areas along each axis with
Gauss–Legendre order 12 by default (sphere.order from 2 to 48). Split the
integration at circle contacts with edges and corners. Average the three
volume estimates and use the first moments for the material centroid.
Each optical quadrature point moves radially outward from that centroid
by a common scale capped halfway to the sphere surface. Bisection matches
the volume-weighted mean squared radius 3R²/5. This matches the second
moment in the weak-scattering form factor. No fit to Mie data is used.

### Interaction and absorption

Let Vᵢ be clipped volume, ε=(n/background_n)², k the host wavenumber and
α₀=3Vᵢ(ε−1)/(4π(ε+2)). Apply radiation reaction to this reduced volume,
α=α₀/(1−2ik³α₀/3). The pair tensor G is evaluated at the shifted points.
Add a real symmetric self block to the interaction at each point,

```text
Dᵢ = [T(rᵢ) − Σⱼ≠ᵢ Re G(rᵢ−rⱼ) Vⱼ] / Vᵢ
T(r) = 4π { [P(j₀(q)−j₁(q)/q)−2/3] I + P j₂(q) û ûᵀ }
q = k|r|,  P = cos(kR) + kR sin(kR)
```

Here r is relative to the sphere center and û is radial. At the center
use j₁(q)/q → 1/3 and j₂(0)=0. T is the real principal-value integral of
the outgoing dyadic over the sphere. The scalar convolution inside is
4π(P j₀(q)−1)/k² for its real part. This follows by matching the regular
interior Helmholtz solution for a unit spherical source to an outgoing
exterior. Apply k²I plus the Hessian and restore the spherical contact term
4πI/3. The correction integrates a uniform polarization density exactly in
the real interaction. Leaving the imaginary part unchanged retains the
discrete radiation balance. Rapid spatial variation remains unresolved.

Each moment records ijk, optical center_nm, material_centroid_nm,
fill_fraction and material_volume_nm3. Use the material centroid when
collapsing the occupied part to one thermal point. Neither point specifies
a fully filled cube. [voxelheat](voxelheat.md) preserves spherical parts with a dedicated
volume contract. Use [volumegrid](volumegrid.md) for receiver overlaps. The local approximation uses

```text
material_field = 3 exciting / [ε+2 − i k³ Vᵢ (ε−1)/(2π)]
absorption_density_per_nm = k Im(ε) |material_field|²
```

Multiply density by material volume in nm³ for nm². Multiply by incident
irradiance in W/m² and 10⁹ for W/m³ inside the occupied part. Integrating
density checks the dipole-loss conversion. sphere.cell_l1_error_nm2 sums
absolute cell discrepancies. Check balance_error_nm2 separately using
incident work and angular radiation. The density check shares the same
exciting fields. It cannot establish local accuracy near a resonance.

### Synthetic comparison / 合成对照

Run `node tests/voxeliter_sphere.cjs --table` to reproduce the comparison
with [Mie](mie.md) for a 50 nm sphere in air at 532 nm, +z incidence and
x polarization, using 8 × 16 angular nodes. Each arrow compares an equal-volume
center mask with the clipped sphere. Percent errors are signed. The two
discretizations differ in pitch and cost. For D=4 the site count doubles
and the number of unordered pairs increases from 496 to 2016.

| n | D | Sites / 点数 | Scattering / 散射 % | Absorption / 吸收 % | Extinction / 消光 % |
|---|---:|---:|---:|---:|---:|
| 1.05 + 0.001i | 4 | 32 → 64 | +.289 → −.018 | −.185 → +.005 | −.106 → +.002 |
| 1.5 + 0.01i | 3 | 19 → 27 | +.796 → −.129 | +.513 → −.579 | +.703 → −.278 |
| 1.5 + 0.01i | 4 | 32 → 64 | +.327 → −.076 | −.459 → −.357 | +.068 → −.168 |
| 1.5 + 0.01i | 5 | 81 → 117 | +.815 → −.054 | +.513 → −.238 | +.716 → −.115 |
| 1.5 + 0.01i | 6 | 136 → 184 | +.904 → −.042 | +.739 → −.173 | +.850 → −.085 |
| 2 + 0.1i | 4 | 32 → 64 | +2.345 → −.277 | −.547 → −2.410 | +.768 → −1.440 |

For the example, clipped-volume scattering and absorption are 222.085 and
109.059 nm². Doubling slice order to 24 changes both by less than 10⁻⁶ nm².
The test also checks every cell against the electrostatic sphere field
3/(ε+2) at 500 µm in a host of index 1.2. Higher contrast gives a clear
counterexample for absorption. Check each channel independently. Numerical
balance, exact second moment and accurate geometry do not guarantee a
resolved internal field or equal-cost improvement.

### 中文说明

用 sphere 代替 cells、pitch_nm 和 origin_nm，限于单个非磁球体。给出绝对折射率 n、
正半径 radius_nm、直径格数 diameter_cells（2 至 11）。球心 center_nm 默认原点。
背景、照明相位原点、角采样与 GMRES 预算不变。格距 h=2R/D，每个与球有非零交叠
体积的立方格占一个点，仍按 max_cells 限制求解规模。D=7 需 275 点，超过默认 256 点。
实自作用修正额外需要一次平方复杂度的预计算。

沿三轴分别积分圆截面与矩形相交的精确面积，在圆接触边或角处拆段，以高斯求积计算
体积与一阶矩，sphere.order 默认 12，允许 2 至 48。取三次体积估计的平均值。
从材料质心沿径向调整光学积分点，以质心到球面距离的一半为位移上限，二分求解统一的
缩放系数，使体积加权均方半径为 3R²/5。这约束了弱散射形状因子的二阶矩，未拟合 Mie 数据。

按上式用实际材料体积 Vᵢ 计算静态极化率及其辐射修正。实对称自作用项 Dᵢ 取解析球内
格林张量主值积分与离散实部求和之差再除以 Vᵢ。球内均匀标量源的解与球外出射解匹配后，
取实部，作用 k²I 加二阶导数矩阵，再加球形接触项 4πI/3，可得上式 T。修正只对均匀极化
密度的实部相互作用精确。保持虚部不变以保留离散辐射平衡。

每个 moment 给出网格编号 ijk、光学积分点 center_nm、材料质心 material_centroid_nm、
填充率和实际材料体积。若将热源压缩为点，应用材料质心。[voxelheat](voxelheat.md) 单独保留球体部分体积，
[volumegrid](volumegrid.md) 可计算接收格交叠。按上式计算材料内场及单位体积吸收截面。密度乘实际材料体积
得到 nm²，乘入射辐照度（W/m²）和 10⁹ 得材料内 W/m³。cell_l1_error_nm2 为逐格换算
绝对误差之和。该检查共用激励场，还须另查入射做功与辐射得到的 balance_error_nm2。

上表用空气中半径 50 nm 的球，532 nm 波长，+z 入射、x 偏振，角网格 8 × 16。
箭头从等体积格心阶梯球指向部分体积球，列出相对 Mie 的带符号百分比误差。D=4 时点数
加倍，点对从 496 增至 2016。示例散射及吸收为 222.085 与 109.059 nm²。切片阶数加倍
至 24 后两者变化均小于 10⁻⁶ nm²。测试还在背景折射率 1.2、波长 500 µm 下逐格对照静电
球内场。高反差例中吸收误差明显增大，应逐通道检查。几何和总功率核对通过仍不能保证
局域场精度或相同计算量下的改进。

## Padded convolution / 零填充卷积

Set `interaction="fft"` on explicit cells. Default `pairs` still handles
sparse shapes and the shifted sites of the partial-volume sphere. For grid
extent n on each axis, choose the smallest power of two ≥2n−1. Place
signed displacement tensors modulo that length and keep the zero displacement
zero. This is free-space linear convolution on occupied sites. The incident
phase uses the original coordinates even when shifting the temporary buffer.

Cache six symmetric complex Green tensor transforms. Each GMRES product
scatters three components of αE onto zeroed buffers, transforms them, applies
the tensor at each frequency and inverse transforms. For padded volume M,
the interaction work scales as M log M. Far-field quadrature and Krylov
orthogonalization are unchanged. budget.fft_bytes is the nine complex-double
grids alone, excluding solver vectors and output. The padded grid is limited
to 262144 points and explicit max_cells to 8192 for FFT (default 256).
Widely separated sites can exhaust the padded budget even with few cells.

Run `node tests/fftgreen.cjs`. Compare complex exciting and outgoing fields
with the original pair operator under oblique circular polarization, including
thin and irregular shapes. [Sphere comparison](spherecheck.md) retains the
physical error separately. This option changes work and storage, not the
underlying dipole approximation.

仅显式立方格可选 FFT。按每轴占用跨度至少补到 2n−1 后向上取二次幂，
避免相对位移折回。格点间仍使用自由空间格林张量，原点自项仍为零。
稀疏且跨度大的结构应检查补零开销。预算只列九个复数网格，不包括
迭代向量及结果存储。部分体积球的移动积分点不适用此卷积。


## Counterpropagating plane waves and force / 对向相干平面波与合力

Add force_irradiance_W_m2 (positive forward irradiance) in vacuum for
at most 512 sites. Optionally set `counter={"amplitude":[0,1]}`. The
complex amplitude at the coordinate origin multiplies the same unit
laboratory polarization for the opposite propagation direction. The
example uses equal irradiances and a relative phase of π/2. A shift
of the object by d along the beam needs the counter amplitude multiplied
by exp(2ikd) to preserve that relative phase at the object. Cross sections
refer to the forward irradiance alone. Only converged results report
momentum. Do not combine this drive with a focused beam.

Project induced moments on each individual incident wave to split
extinction_by_wave_nm2. These signed contributions add to extinction.
Multiply their difference by the forward unit vector, subtract
scattered_first_nm2 and multiply by forward irradiance times 1e−18/c.
Use the dipole-pair spherical Bessel first moment from [voxfocus](voxfocus.md)
and separately integrate the far field for recoil_grid_change_N.
The comparison checks angular integration at fixed moments. It gives
no bound on spatial error or a local force distribution.

Run `python examples/sphere_momentum.py`. At 532 nm in the synthetic
150 nm radius sphere case of [shellgrid](shellgrid.md), second-moment shifted
dipoles with the constant-density correction give −6.875, −8.208,
−8.472 and −8.460 times 10⁻²⁰ N for 3 through 6 cells across. The
multipole reference gives −7.9965 times 10⁻²⁰ N. This model recovers
the sign even at 3 cells. The nonmonotonic magnitude errors and the
differences in both field discretization and geometry preclude a
general sign guarantee or attribution to a single correction.

同一前向辐照度为两个方向消光项的归一化基准。两项按传播方向
带符号相加，并扣除散射动量。解析偶极对与远场角积分使用同一组
偶极矩，二者接近不能排除空间离散误差。


### Linear density control / 线性密度对照

For a sphere with kR≤4 set sphere.linear_correction=true
to additionally match the real principal-value kernel on densities
linear in position. This optional diagnostic is **off** by default.
The sites use the second-moment shifts described above. The imaginary
kernel, radiation reaction and far-field integration are unchanged.
No extra unknowns. The update uses nine real vector columns per site.

In pitch units put K=kR, q=k|r|, P=cos K+K sin K and
Q=P−K² cos K/3. For the real scalar Green function cos(ks)/s,
the convolution over the sphere with density r′_l is

    (4π/k²) r_l [3 Q j1(q)/q − 1].

The particular solution follows from the Helmholtz equation. The
regular l=1 solution is fixed by the gradient at the origin. Integration
by parts gives the constant-density integral at zero minus the sphere
surface term 4πR² cos K/3. Apply k²I+Hessian and subtract r_l times
the constant-density dyadic. The contact terms cancel. This gives
the integral for the difference r′_l−r_l. Independently integrate along
rays to the spherical boundary in `node tests/voxeliter.cjs`.

Let X be the nine moment columns f_i r_il e_n, f_i the fill, and
D the corresponding dual columns r_il e_n / Σ_i f_i r_il².
Cubic symmetry gives DᵀX=I. Let Y be the discrete real pair action
on the differences minus the exact integral. The projected XᵀY is
symmetric by pair reciprocity and cubic symmetry of the spherical
samples. With Z=Y−D XᵀY/2 the real symmetric left-hand update
ZDᵀ+DZᵀ maps X to Y and annihilates constant densities by parity.

In the 150 nm example, at six cells across the absorption cross
section improves from 10615.47 to 10815.89 nm² against 10894.28.
Signed extinction difference improves from −36908.70 to −36550.45
against −35380.73 nm². But the scattered first moment changes from
−11546.54 to −9950.70 against −11407.82 nm². The force error grows
from 5.8% to 11.0%. Exactness for more test densities cannot replace
independent comparisons of the output quantities.

线性修正使用实对称低秩更新，保持辐射与材料耗散核。六格例子里吸收和
消光差更准，散射一阶矩反而偏离，导致合力误差增大。此选项只作对照。


### Sixth-degree spherical cubature / 球内六次多项式积分

For six or more cells across, optionally set sphere.match_sixth=true.
This changes only optical site locations. Retain every material volume
and centroid. Recompute all interactions at the new sites. Do not
transfer material coordinates from center_nm. The default remains the
second-moment rule. The earlier midpoint cap applies before adjustment.
The final points must stay inside their own cubes and the sphere.

In units of sphere radius, write s=x²+y²+z², h=x⁴+y⁴+z⁴. Match
weighted averages of s, s², h, s³, x⁶+y⁶+z⁶ and s h to
3/5, 3/7, 9/35, 1/3, 1/7 and 1/5. Cubic symmetry supplies the other
moments. Use normalized fills w and locally damp near the boundary
with d=min(1,R_cells (1−s)), R_cells the radius in pitches. For the
six-by-three gradient G at each site solve
(Σ w d G Gᵀ) b = target − current, then move each site by d Gᵀb.
Reject singular or unresolved adjustments. Inspect sphere.sixth for
the normalized residuals, iteration count and largest additional
displacement in grid pitches. The rule is independent of optical data.

Run `python examples/sphere_momentum.py`. With six cells and both
optional corrections, at radius 150 nm the sampled analytic field gives
signed extinction difference −35700.57 vs −35380.73 nm². The computed
force is −8.1410 vs −7.9965 times 10⁻²⁰ N. At 142 nm the computed force
is −2.33×10⁻²³ N while the multipole result is +8.04×10⁻²² N.
Retain this sign failure when assessing reliability near a crossing.
The moment conditions constrain polynomial integration, not solutions
of the singular field equation. Check both interaction and spatial
convergence independently.

仅调整光学积分点，单元内材料体积及其质心保持不变。六次矩残差
不能作为电磁场或合力误差上界。142 nm 的反号例子仍未消除。

### Isolating source sampling / 分离辐射源积分误差

Run `python examples/sphere_momentum.py` and inspect Sphere source split.
At the same adjusted sites replace the solved fields by analytic sphere
internal E. In vacuum sum k²/(4π) times (n²−1) E ΔV exp(−ik u·r) and
remove the component along unit observation direction u. Integrate
u_z times squared norm using 8 × 16 and 12 × 24 polar and azimuthal
nodes. An independent two-source test with relative phase i and kΔz=1
gives 2π times the integral of μ(1+μ²)sin μ on [−1,1].

Report the two scattered first moments, multipole reference and solved
(extinction difference, scattered moment) in nm², then the sampled
force, sampled minus multipole force and solved minus sampled force
in N. This last difference includes the field model at fixed sites.
Neither difference is a bound. Angular refinement checks radiation
integration alone. The total error can be small through cancellation.

在同一组光学积分点用球内解析场替换求解场，重新积分散射轴向一阶矩。
前一差值反映固定解析场下的体积分误差，后一差值包含离散场的变化。
两项可能抵消。角度加密不检验源体积分或场方程精度。

### Eighth-degree sites / 八次矩积分点

For a separate geometric control use sphere.match_eighth=true with
at least six cells across and leave match_sixth off. This includes all
six constraints above and adds s⁴, Σx⁸, s Σx⁶ and s² h with means
3/11, 1/11, 9/77 and 9/55. Use damping d^(3/2) on even grids and d
on odd grids, chosen to keep the sites inside on the geometric trials
with 6, 7 and 8 cells. Reject invalid iterates and any final site
outside its own cell. The result reports sphere.eighth. These adjustments
change interactions. The material volumes and centroids stay fixed.

Run `python examples/sphere_momentum.py` for six cells, optionally
append `--eighth-grid` for the two additional sizes. Verify x⁸,
x⁶y², x⁴y⁴ and x⁴y²z² separately. At 142 nm with the linear correction
the axial forces in units of 10⁻²² N are about −29.78, −7.39 and
+8.99 respectively, versus +8.04 from multipoles. The agreement of
sign on the last grid does not establish convergence.

八次约束只改变光学积分点。按独立笛卡尔混合矩检验几何，另算解析场
采样和自洽求解的合力。前两种网格仍然反号，不能据此规则的阶数判定
近零合力。较大两组网格由可选参数启用。

### Which field change matters? / 哪种场误差影响合力？

For the sixth-degree sites, Sphere parity change uses the same origin
and laboratory components. Form the difference D between voxel material
field and sampled internal field. Split each component into
(D(r)+D(−r))/2 and (D(r)−D(−r))/2. Hold the actual incident drive fixed.
Report force changes in N on adding each part separately to the sampled
field, the remaining mixed term and the force with both parts restored.
Only the last must reproduce the discrete solve. Check that via angular
integration against the analytic dipole pair sum. Mixed fields are
algebraic diagnostics without an independent Maxwell solution.

For the 142 nm example the multipole, sampled and solved axial forces
are +8.038, +2.263 and −0.233 in units of 10⁻²² N. For 150 nm the
corresponding values are −7.997, −8.097 and −8.141 in 10⁻²⁰ N.
At 142 nm both spatial sampling and the field change contribute to
the sign error.

保持实际驱动不变，按原点反演配对积分点。在实验室坐标下逐分量
拆开场偏差的偶部和奇部，分别加回解析采样场，再单列二者的交叉项。
这些替换仅用于误差分析。全量恢复时核对两种独立散射动量算法。

### Radial density control / 径向二次密度对照

For a sphere with diameter at least four pitches and
0.05 ≤ K=kR ≤ 4, set sphere.radial_correction=true. This independent
option acts only on the real principal-value interaction. The lower
cutoff avoids cancellation in the scalar convolution. No new field
unknowns. As in the linear correction use pitch units.

For density |r′|² the real scalar convolution is

    4π/k⁴ [ (K²(P+2 cos K)−6P) j₀(q) − q² + 6 ]

where q=k|r| and P=cos K+K sin K. The polynomial term solves the
inhomogeneous Helmholtz equation and integration at the origin fixes
the regular solution. Apply k²I+Hessian, then subtract |r|² times the
constant-density dyadic. Contact terms cancel. The resulting integral
of the density difference is

    4π/k² [ F ((j₀−j₁/q) I + j₂ r̂r̂ᵀ) + 4 I ]
    F = (K²−q²)P + 2K² cos K − 6P.

Form three columns Y of discrete minus continuum differences. Remove
their fill-weighted means to preserve the constant-density correction.
Use the same symmetric low-rank formula as for linear density with
X = fill times the centred squared radius and dual equal to centred
squared radius divided by its fill-weighted squared norm, one per
component. Cubic symmetry makes XᵀY scalar on components. Odd densities
do not couple. Only projected differences are matched, since the
removed constant may be nonzero. The two-shell test checks this
difference directly by radial quadrature and tests zero change on
constant density.

径向校正保留常密度和奇密度作用。对六次矩网格和线性校正同时开启的
合成球，运行 `python examples/sphere_momentum.py` 比较 142 和 150 nm。
前者恢复正号但仍偏低约 31%。该选项不保证一般场或其他网格的精度。

### Trace-free quadratic test / 无迹二次密度

For an independent test of sensitivity to angular density variation
also enable sphere.harmonic_correction with radial_correction. Same
limits as the radial update. The five test functions are x²−y²,
x²+y²−2z², 2xy, 2xz and 2yz. For any of these f the real scalar
convolution inside the sphere is

    (4π/k²) f(r) [ (15P−6K² cos K−K³ sin K) j₂(q)/q² − 1 ].

The polynomial particular solution uses Δf=0. The regular degree-two
term follows from the exterior spherical Neumann function of order
three through the radial integral. Differentiate twice, add k²I and
subtract f(r) times the constant-density interaction. Independent
offset ray integrals test diagonal and mixed densities.

Form 15 residual columns Y (five densities and three components).
Remove the constant and centred radial parts under fill weighting.
Let X contain the fill-weighted densities and R the corresponding
unweighted densities divided by their fill-weighted squared norms.
Cubic symmetry gives RᵀX=I. Set Z=Y−R XᵀY/2 and apply Z Rᵀ+R Zᵀ.
This symmetric update discards the antisymmetric part of XᵀY and
preserves the action on constant, radial and linear densities.
It is a diagnostic. At 142 nm and six cells with sixth-degree sites
the force drops from +5.515 to +3.531 times 10⁻²² N, farther from the
+8.038 reference.

额外校正测试五种无迹二次函数，保持互易性和常数、径向、线性密度
已有作用。直接射线积分另验标量卷积导出的张量。该例中校正后合力
偏差增大，因此保留为默认关闭的敏感性对照。

### Rotation control / 旋转对照

Inspect Grid rotation in the same example. Set radius 142.08 nm.
Keep six cells with sixth-degree sites and linear plus radial correction.
Rotate both incident directions and their common laboratory electric
polarization together, keeping amplitude i for the counter beam at the
sphere centre. Compare +z with x polarization to (1,1,1)/√3 with
(1,−1,0)/√2. A homogeneous sphere has no preferred orientation.
The exact axial force is unchanged, and reflection in the two beam
symmetry planes requires zero transverse force.

In the discrete solve the axial values are about −2.184 and +6.095
in 10⁻²² N, against a multipole value +0.366. Print transverse magnitude
and the order-seven reference tail allowance separately. This synthetic
radius was selected to expose orientation dependence. The observed
spread over two orientations neither bounds all directions nor estimates
physical anisotropy. The multipole tail excludes rounding.

旋转两束光和偏振方向，保持相对相位与球心不变。两个方向在解析球
上等价，立方网格却给出相反符号。此半径专为暴露误差而选。不能将
数值方向依赖解释为材料各向异性或用两个方向的范围包络所有方向。

## Where does the rotation error enter? / 旋转误差分解

After installation with optional NumPy run
`OPENBLAS_NUM_THREADS=1 python benchmarks/rotation_fields.py`.
Rotate both positions and vector fields to a beam frame with z along
the incident wave, x along polarization and y = z × x. Use vacuum,
532 nm, n = 1.5+.01i, 1000 W/m², counter amplitude i at the center.
Keep volumes and optical points fixed. Sample order-12 internal Mie
fields there and write the difference from the solved field as δE
(solved minus sampled). Split it by site, treating volumes below
(1−1e−9) times the maximum as boundary. For each part add its signed
extinction difference and subtract the integrated interference of
its far field with the sampled far field. Finally subtract recoil
from |δF|² of the **combined** far-field difference. This expansion
is exact for the discrete quadratic observable. The separate fields
are diagnostics and need not obey power balance.

The Python angular integrals at 10×20 and 14×28 nodes agree within
1e−29 N per term. The sum reproduces the JS pairwise vector force
within that tolerance. Neither check establishes spatial accuracy.
Selected synthetic longitudinal components in 1e−22 N follow.
Sixth moments use linear and radial correction at R=142.08 nm,
target +0.36592. Eighth moments use linear only at 142 nm, target
+8.03782. Do not infer an effect of integration order across radii.

| moments | diameter cells | beam | sampled | boundary linear | interior linear | quadratic | solved |
|---|---:|---|---:|---:|---:|---:|---:|
|6|6|axis|−5.443|−13.912|17.178|−.0064|−2.184|
|6|6|diagonal|−.493|−27.284|33.889|−.0171|6.095|
|6|8|axis|−1.255|−9.741|11.847|−.0032|.848|
|6|8|diagonal|−.336|−21.240|26.366|−.0074|4.782|
|8|6|axis|8.296|28.547|−66.621|.00003|−29.778|
|8|7|axis|8.198|16.357|−31.944|−.0023|−7.392|
|8|8|axis|8.323|6.887|−6.216|.00038|8.994|

合成球的八次矩六格和七格仍反号，八格同号不足以证明收敛。六次矩六格
等价旋转也反号。体对角照明下横向 y 力从六格的 1.132 降至八格的
.680，球对称要求零。表中边界和内部两项按场差所在位置拆分，包含
与参考场的干涉。不能据此将误差归因于同一位置的离散核，场解在全体
格点间耦合。采样列仍含几何与积分误差。保留
[#903](https://github.com/JunLin615/os-photonics/issues/903)。

## Defect source / 按方程残差来源拆分

Use `OPENBLAS_NUM_THREADS=1 python benchmarks/rotation_fields.py --defect`
for the same nine cases, with rtol 1e−12. Supply optional top-level
defect_probe for a sphere driven by plane waves. Include each occupied
ijk exactly once, a Boolean selected, and E (three complex pairs of
material electric field in lab coordinates, relative to the forward
amplitude). Use the optical point center_nm and the same excitation,
phase reference and geometry as for the probe field.

For trial material field E₀ divide by the local internal factor D
to recover the exciting field x₀. Let A be the same discrete operator
and b the original incident field. Form r=b−Ax₀. Solve separately
for selected rows of r and the complement, zeroing the other rows.
Each converged response delta_E is D A⁻¹ applied to that masked
residual, at **all** sites in moments order. Their sum reconstructs
E_solved−E₀ within solve error. Each report has its own GMRES status,
rhs_norm (Euclidean), history and matvecs. Add one defect_matvecs for
forming r to the primary and two auxiliary counts. Each solve has the
same separate iteration limit. Only use responses if all solves pass.
These diagnostic sources are not new physical illuminations.

For eighth moments, partial versus full residual rows contribute
+33.240/−71.314, +12.435/−28.023 and −9.386/+10.057 to the linear
axial force change for 6, 7 and 8 cells, in 1e−22 N. On the last
grid both signs reverse relative to grouping by output site. A large
force change at the surface cannot be assigned to surface defects
alone. Even a residual on a full cell depends on the entire discretized
object. No unique separation of shape and interaction errors follows.

按选中格点与其余格点分开求解同一个离散方程的残差响应，返回各自在
所有光学点产生的材料场变化。需分别检查主解和两个辅助解的状态。
此处用采样的球内多极场构成试探场。八次矩八格按残差位置分解时两项
均与按响应位置分解时反号。残差涉及所有格点的耦合，不能把它解释成
单个体素形状误差。六、七格仍反号。

## Cubic polarization densities / 三次密度校正

Optional sphere.cubic_correction requires linear_correction and one
of match_sixth or match_eighth, spherical support and 0.25 ≤ kR ≤ 4.
The lower cutoff avoids cancellation in the trace terms. This is a
diagnostic variation of the real interaction. The default remains off.

In pitch units take the seven solid harmonic cubics and three
x_i (r²−s) with s = Σ fill x²r² / Σ fill x². The matched moments
make these mutually orthogonal and orthogonal to all lower degrees.
For a harmonic H of order three, write J_l(q)=j_l(q)/q^l, q=kr and
K=kR. The real scalar convolution divided by 4π/k² is

    H [−K⁵ y₄(K) J₃(q) − 1].

Here y_l is the spherical Neumann function. For the remaining cubics
use the Laplacian of x_i r², which is 10 x_i. The corresponding
scalar function is

    x_i [Q J₁(q) − r² + s + 10/k²]
    Q = −(R²−s−10/k²) K³ y₂(K) − 2 R² K² y₁(K).

These follow by matching a regular homogeneous term plus a polynomial
particular solution to the exterior Neumann solution at R. Apply
k²I plus the Hessian and subtract the constant-density response times
the local polynomial value. Remove the linear projection of the
discrete minus analytic difference, then use the same symmetric update
as for quadratic terms. Reciprocity constrains which residual components
can be corrected. No claim of exact action on all polynomials.

Run `node tests/sphere_cubic.cjs` to compare all tensors with independent
ray integration at K=.25, 1.42 and 4, and check reciprocity and lower
degree action. Run `python benchmarks/rotation_fields.py --cubic --defect`
after installation with NumPy. The 142 nm eighth-moment axial forces
for 6/7/8 cells become −13.742, −2.284, +8.414 in 1e−22 N. The 142.08 nm
sixth-moment axis and diagonal forces at eight cells become −2.031 and
−7.178 against +.366. That case gets worse in both directions.

三次项包括七个实调和多项式和三个扣除线性投影的径向项。只变更实部，
单独检查球内射线积分与互易性。八次矩六、七格反号依旧，八格误差
变小却未证明收敛。六次矩八格轴向和体对角方向均变差，同号仍是错误
方向。保留原选项及其旋转反例。

[Vacuum stress and torque](vacuum_stress.md) checks the full vector
on two enclosing surfaces. 两个包围面独立复算总力和力矩。

## Site indices and polynomial correction / 逐点折射率与多项式校正

The sphere.site_indices array can accompany all four optional
corrections. Supply one {ijk,n} per occupied site, matching the ijk
from moments for the same geometry. Order is arbitrary. The local
indices replace the uniform sphere.n. For example, after installation

```python
from os_photonics import solve
sphere = dict(diameter_cells=6, radius_nm=142.08, n=[1.5,.01], match_sixth=True)
case = dict(task="voxeliter", wavelength_nm=532, sphere=sphere)
sites = solve(case)["result"]["moments"]
sphere.update(linear_correction=True, radial_correction=True,
              harmonic_correction=True, cubic_correction=True,
              site_indices=[dict(ijk=s["ijk"], n=[1.5+s["center_nm"][0]*1e-5,.01])
                            for s in sites])
print(solve(case)["result"]["status"])
```

The projected real Green operator acts on polarization density.
Its basis and symmetric update depend only on the support, quadrature
and host wave number. The local material changes the diagonal inverse
polarizability. Thus transpose symmetry survives nonuniform scalar
indices and the update adds no imaginary work. A jump in the index
can spoil the approximation of the polarization by smooth polynomials.
No subcell interfaces are resolved. Run `node tests/graded_operator.cjs`
for the uniform limit, power balance and non-collinear reciprocity.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/graded_operator.py`
with NumPy and SciPy. The [fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222754602)
uses the twelve [graded circular cases](vacuum_stress.md), with and
without the optional real updates. Volume-weighted relative field
error compares E at the same sites against the continuous solution.

All twelve field errors decrease, reaching 0.28–0.55%. Force,
torque and other-mode power errors also decrease in every paired
comparison. The corrected torque agrees with voxel heat/ω within
1e−32 N m in 12/12. Other-mode power is within 1e−17 W in 12/12.
Against independent continuous torque the count remains **0/12**.
Axial force passes the absolute 3e−22 N limit in 6/12 and has the
correct sign in 7/12. For d=−0.001 and 8 cells the axis and diagonal
give −0.376 and +0.023 versus +2.375 in units of 1e−22 N. Both
pass the absolute test despite disagreeing on direction. The previous
homogeneous sign and spin failures remain separate cases.

逐点指定折射率时也能同时开启四种实部校正。以同一球格点的 ijk 对应
每个折射率，顺序不限。校正作用于极化密度，基函数取决于支撑区域、
积分点和背景波数。局部折射率变化只改变对角逆极化率，互易性保持。
折射率突变可能降低多项式近似的精度。渐变球 12 例的内场相对误差
均下降，自身热功率换算的力矩和非目标功率各 12/12 通过。相对独立
连续球的力矩仍然 0/12。轴向力绝对误差 6/12 通过，方向正确 7/12。
八格时等价旋转仍可反号，即使两者都在指定绝对误差内。

## Reciprocal sensitivity / 互易场灵敏度

Use the installed SciPy functions to separate an observable's local
response to index changes from its absolute value. For example

```python
import numpy as np
from os_photonics.graded_sensitivity import quadrature, kernel
R, n = 142.08, 1.5+.01j
points, weights = quadrature(R, 10, 12, 21)
K = kernel(points_nm=points, wavelength_nm=532, radius_nm=R, core=n, edge=n,
           direction=[1,0,0], analyzer=[0,0,-1], jones=[1,0], counter=1j)
print(K @ (weights*2*n*points[:,0]/R))  # -0.048339+0.160387j
```

The reference is the [continuous half-core sphere](vacuum_stress.md)
with exp(−iωt), vacuum, forward +z and a common lab Jones pair for
both beams. Use a unit observation direction u and a unit complex
Cartesian analyzer c normal to u. For outgoing E = F exp(ikr)/r
the observable S = −ik c†F is dimensionless. A localized variation
of the relative permittivity induces the source δε E. By Lorentz
reciprocity the projection of its radiation in this medium equals
its overlap with the field from a unit plane wave travelling along
−u with polarization conj(c), in the same lossy medium. Thus

    δS = ∫ K δε dV
    K = −i k³ E_forward · E_reverse / (4π).

Do not conjugate either field in this product. K has units nm⁻³.
Multiply by 2n for an index perturbation. The quadrature uses the
requested radial Gauss count in **each** half, a polar cosine Gauss
rule and uniform azimuths. Refine these counts for the actual
perturbation. This derivative assumes fixed support. It gives no
finite-change error bound or interface shape derivative.

Run `python -I tests/graded_sensitivity.py` for vacuum and an imaginary
edge-index perturbation in a lossy shell. Run
`OPENBLAS_NUM_THREADS=1 python benchmarks/graded_slope.py` for the
[fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222818658).
With the illumination above compare S2 slopes at 45°, 90° and 135°
in the xz plane for a radial ramp or a transverse tilt x/R. Changing
quadrature counts gives differences below 4e−15. The radial slope
agrees with an external radial central difference to 8e−10. For
corrected voxel differences at step 0.0001 the absolute slope error
limit 0.01 passes 0/3, 2/3 and 3/3 radial channels at 6, 7 and 8
cells respectively. The tilt passes all nine. Individual errors need
not decrease monotonically. These are synthetic local comparisons.

在固定球形支撑上，入射场与接收方向反向入射的互易场做不取共轭的
点积。复检偏向量应先取共轭作为反向偏振。灵敏度核按相对介电常数
定义，折射率变化需乘 2n。径向节点数指内外两段各自的高斯点数。
合成例中半径斜坡的三路导数在六、七、八格分别通过 0、2、3 路，
横向斜坡共 9 路全过。此比较不限制有限变化的高阶余项，也不能用来
推断力的方向。

### Discrete receiver derivative / 离散接收导数

For the actual voxel equations use NumPy and an installed package.

```python
from os_photonics import solve
from os_photonics.site_sensitivity import receiver
case = dict(task="voxeliter", wavelength_nm=532,
            sphere=dict(radius_nm=142.08, diameter_cells=6, n=[1.5,.01]),
            force_irradiance_W_m2=1000, counter=dict(amplitude=[0,1]))
r = receiver(solve, case, direction=[1,0,0], analyzer=[0,0,-1])
print(r["S"], r["dS_dn"].sum())  # derivative for a common index shift
```

Use a vacuum sphere without a defect probe. The same exp(−iωt)
convention, direction, analyzer and S apply as above. This derivative
is for fixed discrete sites, including the optical volume weight.
It allows nonuniform site_indices, a translated sphere and a complex
unit analyzer. A single receiver needs two converged solves, regardless
of the number of site perturbations. The result gives ijk in solver
order, points_nm, volumes_nm3, forward and reverse material E arrays,
dS_deps per unit relative permittivity and dS_dn per unit complex
index. Contract the latter with a complex change vector using @
without conjugation. For intensity |S|² take 2 Re(conj(S) δS).

For each site the inverse polarizability contains 4π/[V(ε−1)]
plus terms independent of local index. The remaining interaction
is complex symmetric. Differentiation therefore gives the product
of the two material fields times −ik³V/(4π), including by continuity
at zero contrast. The reverse wave has no counter beam. The original
incident polarization normalization and origin are preserved.
Finite solver tolerance still affects the two fields.

Run `python -I tests/site_sensitivity.py` for a translated sphere
with nonradial complex index changes. Run
`OPENBLAS_NUM_THREADS=1 python benchmarks/site_gradient.py` for the
[fixed comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222931986).
All 18 discrete derivatives agree with centered differences within
1.58e−9. Against the continuous reference, replacing both fields by
exact samples at the same sites leaves pass counts unchanged. For
the six-cell radial case at 135° the complex sampling error is
0.00432+0.02252i. Replacing the incident field contributes
−0.00050−0.00056i. Replacing the receiver contributes
−0.00103−0.00045i. The remaining product has magnitude below 3e−6.

固定几何和照明时，以原入射和反向接收两次求解得到逐点复灵敏度。
返回顺序按 ijk 标识，包含每个积分体积，收缩时无需取共轭。采用偏心
有损球和复检偏向量检查。18 路导数与同一离散系统中心差分一致，但
对连续参考，换用精确场取样并未改善通过数。六格 135° 径向导数
在场替换之前已超差。

### Profile moments / 扰动分布矩

If a continuous index perturbation is known between sites, use
os_photonics.profile_projection.project to estimate the sensitivity
integral. The returned effective values are for contracting with
dS_dn. The original dot product with unmodified point samples remains
the derivative of the original discrete model.

Pass sites_nm, volumes_nm3 and samples in ijk order from a receiver.
Provide a separate volume integration rule points_nm, weights_nm3
and its perturbation values. Scale coordinates relative to center_nm
and radius_nm. For degree D (0 to 8), form B with all Cartesian
monomials of total degree ≤ D at the sites. Let W be diagonal site
volumes, g the sampled perturbation and t the vector of independently
integrated moments. Find effective h by

    minimize || sqrt(W) (h−g) ||₂ subject to Bᵀ W h = t.

The minimum-norm solve uses Bᵀ sqrt(W), with a full row rank
requirement. Inspect condition, rms_change, powers, target and
achieved. Accuracy depends on the target integration and smoothness
of the receiver kernel per unit volume. There is no sign or passivity
constraint. Avoid treating h as a measured material profile.

Run `python -I tests/profile_projection.py` for polynomial action,
orthogonality and rank loss. With NumPy and SciPy run
`OPENBLAS_NUM_THREADS=1 python benchmarks/profile_projection.py`
for the [fixed degree-four trial](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222984064).

At 532 nm the radial derivative passes the absolute 0.01 test in 9/9
channels after projection and 5/9 before. Eight errors decrease.
At 8 cells and 45° the error rises from 0.00417 to 0.00430. For x/R
the sixth-moment rule already integrates all required moments, leaving
only roundoff changes. On the withheld 633 nm six-cell comparison
both methods pass 6/6 for a ramp starting at 0.7R and the transverse
quartic. Five errors decrease. For the quartic at 45° the error rises
from 0.000270 to 0.000340. The continuous integral changes by less
than 1.6e−14 on refinement. All results use synthetic perturbations.

已知格点之间的连续扰动时，可在保持体积分矩的约束下最小化格点值
的加权变化。返回的等效值用于估算导数，无符号、范围或无源约束。
原离散模型的导数仍按原始点值收缩。固定四次投影后 532 nm 径向
导数由 5/9 变成 9/9 通过，八格 45° 的误差变大。633 nm 留出
两种方法都通过 6/6，逐路改善 5/6。未改动前向场和力的失败结果。

## Local index expansion / 逐点折射率展开

For a plane wave or standing pair on sphere sites, add a top-level
index_series object with order (1 to 8) and slopes. For each moment
in a baseline solution supply one {"ijk":[i,j,k],"dn":[real,imag]}
entry. Set the physical index at that site to its baseline value
plus d times dn, where d is a real scalar. Check passivity at every
proposed d and keep geometry fixed.

The baseline result is unchanged. Check both its status and
index_series.status. Each completed term contains degree, material_field
and moment_nm3 arrays in baseline site order, plus its own GMRES
history. It is a coefficient of d to that degree. Add the baseline
once and multiply each term by the corresponding power of d. Recompute
quadratic observables only after summing complex amplitudes.

In material field coordinates the exciting field is the material field
times 1+(ε−1)(1−i fill (kd)³/(2π))/3, with ε relative to the host
and kd the host wavenumber times pitch. Form the coefficient of the
polarization from the previous two fields using the linear and quadratic
permittivity changes. Apply both the local factor and the same dipole
interaction to this known source. Each order adds one source matvec
and a solve with the original matrix. This avoids division by the
baseline polarizability, even at zero contrast. The expansion is local.
GMRES convergence gives no guarantee on truncation or spatial error.

Run `node tests/voxel_series.cjs` for a vacuum-start analytic moment
and a nonuniform direct finite difference at a tighter solve tolerance.

在球形格点的平面波或驻波计算中，按基准格点 ijk 提供复折射率方向 dn，
按实参数 d 展开。每阶是幂级数系数，须连同零阶基准复场求和后再求功率。
逐阶核对求解状态。每阶多一次已知源作用和一次原矩阵求解，零反差处
无需除以极化率。线性方程收敛不能证明截断精度、空间精度或被动性。

### 角模分阶核对 / Winding powers by order

`python benchmarks/voxel_signed.py` 按 #1110 登记 8226480954 直接解体素
四阶折射率级数。沿用 [四相循环](graded_spatial.md) 的 36 个合成输入。
体积加权内场相对重建误差最大 5.55e−11，收紧迭代容差后各阶场与功率
相对变化分别低于 7.39e−10 和 2.33e−10。直接取各阶允许模与投影后
逐阶均通过 36、36、18 例。正向第三模全部失败，最差 21.39%。

The direct column uses the isolated voxel coefficient at m=1±q. Projection
retains the uniform carrier, uses a reciprocal first derivative and selects
orders 2–4 from the voxel coefficients. Both aggregate and selection tests
pass 36/36 under projection. At [001] with six cells, negative winding,
the third power now misses by 4.958% versus 5.169% and 5.011% with phase
cycling. Reconstructing the discrete field is an internal consistency check.
The continuum discrepancy remains open.

### First-order material-field residual / 一阶材料场残差

Optionally add first_defect to index_series. Supply one row per
site with ijk, selected (boolean), and E0 and E1, each a Cartesian
triple of [real, imaginary] in the same laboratory coordinates as
material_field. E1 is the coefficient for the supplied slopes.
Read index_series.first_defect. Check status on each of background,
selected and complement before using its delta_E. The three solves
are diagnostic and do not alter the index series.

Let A map first-order exciting fields to their forcing and B map
background material fields to that forcing. With numerical background
U, solve for the changes from B(U−E0), and from each disjoint row
subset of B E0 − A trial(E1). Convert back to material coordinates.
Their sum should recover the solved first coefficient minus E1.
This partitions the residual before inversion. Each part can affect
all output sites.

Run `python benchmarks/first_defect.py` for #1110 comment 8229690082.
Among 20 synthetic +2 rows, four remain weak. In every resolved row
the residual at r ≥ 0.8 R supplies the largest absolute signed power
term after local restoration and Green propagation. It removes
12.38–19.35% of reference power. The inner rows partially cancel it.
All 16 frozen predictions still fail the amplitude and power budgets.

先将一阶方程右侧误差拆为背景场误差和指定区域、其余区域的离散残差，
再分别解方程。选区是残差源的位置，并非最终误差只发生在这些位置。
本例用连续配点一阶场作诊断，不是可直接用于预测的校正。

### Low-order outer correction / 外侧低阶修正

Run `python benchmarks/outer_control.py` for #1110 comment 8229748289.
At fixed radial order six use multipole orders three through five
for the first-order probe. Subtract only the selected response from
the voxel solution before the same local restoration and Green steps.
Also apply the low-order probe directly at Green nodes or after
sampling and reconstructing it at the voxel sites.

On the 16 resolved +2 inputs, frozen passes neither test. The other
three approaches all pass power on 16/16 at each order. Their amplitude
counts are 4, 16 and 16. At order five, worst amplitude errors are
0.162% direct, 0.244% reconstructed and 1.102% corrected, rounded up.
For the 561 nm holdout, all three methods pass on one resolved +2 and
two −2 rows at each order. One new and four old weak inputs stay
unscored. The reported shifts vary the downstream grid while holding
the control order fixed. Check sensitivity across control orders too.

只减去外侧方程残差的响应虽有改善，直接用低阶场也同样达到判据。
不能据此认定体素混合有额外收益。新波长正二只有一项有效，负二两项
原冻结也通过，未验证一般复杂几何、整体力矩或实物精度。

### Index gradient of a real readout / 实读数的折射率导数

For a vacuum sphere in voxeliter, supply index_gradient as one row
per occupied site. Each row has ijk and gradient, a triple of complex
pairs. For real objective J, specify g such that the variation is

    δJ = Re Σ conj(g) · δP,    P = 4π moment_nm3.

Use the laboratory frame and the same incident normalization as the
solver. Check index_gradient.status before reading sites. For each
site the linear prediction is d_real δRe(n) + d_imag δIm(n). This
accounts for interaction changes at all sites. Any direct dependence
of J on the index outside P must be differentiated separately.

The moment equation is complex symmetric by reciprocity. Apply the
same linear solver with incident vector conj(g). If E and A are
the two material fields, the coefficient multiplying δn before taking
the real part is 2 n V E·A, without further conjugation. The formula
extends to zero contrast. Geometry, quadrature, wavelength, drive
and discrete corrections remain fixed. A finite step still needs a
new solve. A negative imaginary perturbation must respect passivity.

用同一个求解器增加一次反向求解，即可得到所有格点的复折射率两分量
导数。传入实验室坐标下对 4π 倍偶极矩的梯度，勿重复乘体积。只适用于
固定网格、照明及校正选项，不能替代连续介质精度检验。运行
`node tests/index_gradient.cjs` 和 `python benchmarks/index_gradient.py`。

On the six synthetic [123] grids and models (#1110 comment 8230113712)
the adjoint derivative agrees with both centered differences and the
forward index series. At real perturbation radius 0.001 the adverse
first-order pattern reverses the three corrected predictions after
a full solve. None reverse at 0.0001. No conclusion about all
admissible perturbations follows from testing one direction.

### Axial force derivative / 轴向力导数

With NumPy, SciPy and Node, use a session for the forward and reciprocal
calculations. The field solve is repeated when the gradient is supplied.

```python
from os_photonics import session
from os_photonics.site_sensitivity import axial
with session() as run:
    out = axial(run, sphere=dict(radius_nm=142.08, diameter_cells=6, n=[1.5,.01]),
                wavelength_nm=532, irradiance_W_m2=1000,
                direction=[0,0,1], transverse=[1,0,0], spin=1, counter=1j)
print(out["axial_N"], out["real_N"].sum(), out["imag_N"].sum())
```

Use two real orthogonal unit axes. Both waves use the laboratory
vector (transverse + i spin direction × transverse)/√2 and counter
is the complex reverse amplitude at the origin. The derivative arrays
follow ijk order, in N per unit index. Their sums give common real and
imaginary offsets. gradient_N_nm3 acts on 4π times the moment in lab
coordinates. See [pair integration](graded_spatial.md) for the kernel.

返回轴向力、各点折射率实部与虚部导数、固定极化样本梯度。逐点折射率
导数含多次散射，不能直接用冻结场代替。偏心负自旋核对见
`python -I tests/axial_gradient.py`。径向参考对照运行
`python benchmarks/gradient_transfer.py`。

For #1110 registration 8230153373, the raw interaction derivatives
meet the 5% radial-reference gate for 18, 0 and 10 of 18 cases
for real offset, imaginary offset and radial slope respectively.
The corrected interaction passes all three on 18/18. Freezing the
internal fields passes none and gets the real-offset sign wrong
throughout. Good derivatives do not remove a bias in the force itself.

### Power and torque derivatives / 功率与力矩导数

With `flux_gradients=True`, `pair_recoil.integrate` returns gradient_W_nm3 and gradient_Nm_nm3 for δJ = Re vdot(g, δP), P = 4π times the moments. The axial angular momentum derivative rotates both source positions and polarization vectors. `site_sensitivity.axial` returns net_W, torque_Nm and their site derivatives real_W, imag_W, real_Nm, imag_Nm at fixed geometry via separate adjoints.

Run `python benchmarks/flux_gradient.py`. For common real index, common imaginary index and radial contrast, all 36 slopes per direction have resolved signs matching the radial ODE (orders 12/16, two centered steps). At 5%, net power and axial torque each pass 0/18, 18/18, 6/18 raw and 18/18, 18/18, 8/18 corrected. Only the symmetric continuum reference uses absorbed power divided by angular frequency. Identical pass counts do not imply identical lattice observables.

净功率与轴向力矩分别求导。均匀实部、均匀虚部和径向梯度方向均同号，但修正后的径向导数仍各仅 8/18。离散导数复核不代表连续值准确，既有力矩 0/24 和力与力矩联合 0/18 保留。

Run `python benchmarks/torque_split.py` for the
[radial derivative split](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230490990).
Each of 36 JSON rows includes centered solves at ±1e−5 and ±5e−6
about d, with Fourier–Bessel angular integration at 12 and 16 nodes
and matching |m| cutoffs. For spin +1, ωτ′ = net′ + Σ(1−m)P′ₘ.
The angular check uses the same discrete forward model but neither
the pair kernel nor its adjoint. The largest differences from the
adjoint were 1.82e−20 W and 5.13e−36 Nm or less per unit contrast.
All 36 net slope errors exceed their corresponding mode terms in
magnitude. Opposite signs partially cancel in 10 raw and 2 corrected
cases. The corrected mode term is at most 1.91% of the net error.
This leaves the corrected torque slope at 8/18 and historical
absolute torque at 0/24.

对径向梯度作双步长扰动并逐角模态积分，36 项均由净功率斜率误差主导。
原始与修正分别有 10、2 项部分抵消。此对照独立于成对积分和伴随，
仍共享体素前向解，不证明连续绝对力矩准确。

### Radial sampling at zero contrast / 均匀基点的径向取样

Use `os_photonics.radial_sampling.directions` with NumPy and SciPy.
Pass sphere-centered sites_nm, positive volumes_nm3, radius_nm and a
dimensionless kink a in [0,1). The direction is max(0,t−a)/(1−a)
minus its volume mean, where t=r/R. It perturbs the real index only.

* point evaluates the direction at each site.
* shell groups equal normalized radii rounded to 12 places. In increasing
  order assign each group its share of total volume as a concentric
  layer and integrate the ramp there. These layers are quadrature
  assignments. They do not describe the clipped shape of a voxel.
* matched minimizes the volume-weighted mean square change from shell,
  enforcing monotonicity, the ramp range, and normalized moments against
  1, t² and t⁴. The reported target integrates against 3t² dt.
  Require solver success, moment errors ≤1e−10 and order slack ≤1e−12.
  None means unresolved. Numerical feasibility gives no proof of
  optimality or uniqueness of physical material.

Run `python -I tests/radial_sampling.py` and
`python benchmarks/radial_sampling.py`. Use the same corrected lattice
adjoints at n=1.5+0.01i, radius 142.08 nm, a=0.5. For grids 6,7,8 at
532 nm along +z, joint force, net and torque slopes pass 1,2,2 of 3 for
point, shell, matched. The six held 517/607 nm cases along [2,1,−2]
pass 4,5,6. At 532 nm on grid 6 matching still misses the 5% torque
limit with about 5.28% error. At 607 nm on grid 8 the point torque
error is smaller than either replacement.

对同一均匀球伴随，分别代入点值、同心层平均和有界单调矩匹配。
532 nm 六格时匹配法力矩斜率误差仍约 5.28%，留出六项联合通过
也不代表逐项更优。仅考察零梯度处斜率，保留非零梯度及绝对量失败。
