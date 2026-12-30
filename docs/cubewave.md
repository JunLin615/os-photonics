# Full-cube volume integral scattering / 完整立方格体积分散射

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":[1.8,0.02]},{"ijk":[1,0,0],"n":[1.8,0.02]}]}
```

Use the example with the CommonJS function in `os_photonics/cubewave.cjs`.
Run `node tests/cubewave.cjs` for synthetic checks. This is a small full-wave
reference for finite nonmagnetic dielectric objects and arrays in a uniform
transparent medium. By default each of 1–64 distinct integer triples ijk gives the center
origin_nm + pitch_nm × ijk. Default origin is zero. Use complete cubes only.
Use absolute passive n or [n,κ], real background_n (default 1), vacuum
wavelength_nm, exp(−iωt). The real unit direction defaults to +z, transverse
electric polarization to +x. Supply three real or complex components, normalized
internally to unit incident amplitude at the coordinate origin.

## Method and checks

For d = pitch_nm, k = 2π background_n / wavelength_nm, t = kd, define
χ = (n / background_n)² − 1. Solve (I − Kχ)E = Einc,avg by dense partial
pivoting with a constant vector basis tested over each cube. In pitch units
write T(u) = ∏ max(0,1−|uᵢ|), r = |Δijk + u|. Integration by parts gives

    K_ab = ∫ exp(i t r) [t² δ_ab T + ∂a∂b T] / (4π r) d³u .

The second derivative of each tent has weights 1,−2,1 at −1,0,1.
This includes the self term. A pyramid transform removes corner singularities
on the split volumes and faces including touching cells. No additional dipole
radiation correction applies. The exact cube factor ∏ sinc(t uᵢ/2) with
sinc(x)=sin(x)/x enters both the incident average and the outgoing amplitude
for direction u. Each moment_nm3 is P = χ E d³/(4π). The cross sections in
nm² use extinction 4πk Im Σ Einc,avg*·P, absorption Σ k d³ Imχ |E|² and the
solid angle integral of k⁴ times the squared transverse phased moment sum
including the cube factor. Multiply by 10⁻¹⁸ and incident irradiance in W/m²
to get watts. material_field is the cell approximation to the internal field.

Use 0.0001 ≤ kd ≤ 2, span ≤256 pitches per axis, ≤128 distinct displacements
up to symmetry (otherwise over_budget for excess block count). The solver
doubles Gauss orders nodes (2–8, default 5) and polar_nodes (3–24, default 8,
twice as many azimuths). Status computed requires the relative field change
under volume quadrature refinement, scattering change under angular refinement,
power imbalance divided by scattering plus absorption and linear residual
all ≤ rtol (default 1e−5). Otherwise unresolved retains the fine result.
Singular pivots fail explicitly. min_pivot is only a warning indicator.
Separated arrays can alias angular integration. Check larger orders and
smaller pitches independently, especially for large max_internal_kd.

## Synthetic spatial comparison / 合成空间离散对照

80 × 40 × 40 nm bar along x, example material and illumination, with the
same physical volume partitioned into 2m × m × m cells. Cross sections in nm².

| m | x scatter | x absorb | y scatter | y absorb |
|---|---:|---:|---:|---:|
| 1 |43.302|57.182|23.849|31.847|
| 2 |45.258|61.599|24.545|34.035|
| 3 |46.067|63.257|25.002|35.129|

In the electrostatic weak-contrast limit the first internal-field correction
is −χ times the depolarization factor. Independent opposite-face charge energy
integration gives Nx ≈ 0.198316 and Ny ≈ 0.400842. With two cubes at kd=0.0002
and χ=0.001 the inverse averaged field recovers each within 1e−6. Center point
interactions with a 1/3 self term give Nx = 1/3−1/(2π) ≈ 0.17418. The dynamic
table shows residual spatial dependence even with excellent power closure.

## 中文说明

用于均匀透明背景中有限非磁介质小阵列。上例可直接传入同名模块。真空波长、
格距和原点均用 nm，格心为原点加 ijk 乘格距。只支持完整立方格，拒绝部分填充和
移动采样点。材料为绝对折射率或 [n,κ]，背景默认空气折射率 1，时间约定
exp(−iωt)。默认沿 +z 入射、+x 偏振，可指定实单位方向和三分量复横向电场，
入射场在坐标原点归一。每格返回内部常量场、体积归一偶极矩及吸收截面，
截面单位 nm²，乘 10⁻¹⁸ 和入射辐照度 W/m² 得功率 W。

源格与接收格双重积分，利用帐篷形分片线性权重 T 的分布导数计入自项，
分锥消除相邻格奇异性。入射与辐射均计入有限格形状因子。上表是合成算例，
沿 x 的介质条细化后体积不变。独立端面电荷能量积分核对了低反差静电极限。
computed 仅表示求积加倍、角向积分、方程残差和功率平衡通过相对容差。
unresolved 保留细阶结果。仍需检查格距、形状、材料内部波数和大间距角向混叠，
grid_refinement_verified 固定为 false。以上无实测数据。

### Depth transfer / 深度热源传递

Run `python examples/cube_depth.py` with the Physics pin in
[exchange](../.github/workflows/exchange.yml). The 40×40×80 nm rod
in vacuum has index 1.8+0.07i, 532 nm x-polarized axial illumination
at 10⁷ W/m². Track z from the cold end at 300 K. The thermal model
has uniform conductivity 1 W/(m K), insulated sides and top. Average
the source over each cross section and compare top temperature with
the first depth moment divided by area and conductivity. This does
not predict lateral hot spots. Reverse illumination to check the
entire heat sequence. Preserve all 12 thermal slices for 2,16,54
optical cells and check the 16-cell map separately on three slices.

合成介质条沿 +z 入射，光学格数 2、16、54 时总吸收约 1.135、
1.204、1.244 nW，质心相对中面偏移约 +0.0254、+0.0406、+0.0244 nm。
反向入射总功率不变，偏移反号。12 层接收网格保持一阶矩，
16 格光学解压成三层时顶面温升映射差约 3.39 µK。光学偏移随
加密不单调，不能据此认定局部场已收敛。

## Incident phase basis / 入射相位基函数

```json
{"task":"cubewave","basis":"incident","wavelength_nm":532,"pitch_nm":120,"cells":[{"ijk":[0,0,0],"n":[1,0.000001]}]}
```

The preceding method defaults to basis = "constant". Select "incident"
for weak contrast when a coarse grid fails to resolve propagation phase.
Within each cube at center R use E(x) = material_field exp(i k s·(x−R))
for incident unit direction s. The testing function carries the conjugate
phase. Replace T everywhere in K by T exp(−i t s·u), including all product
derivatives. The right hand side becomes the incident field at R. The
128-block budget keeps signed offsets on nonzero carrier axes. Zero components allow reflections. Equal absolute carrier components allow permutations with corresponding sign corrections.
The dense system size is unchanged. Integration can cost substantially more.

phase_coefficient_nm3 is χ material_field d³/(4π). moment_nm3 is its volume
integrated equivalent after multiplying by ∏ sinc(t sᵢ/2). Use the coefficient
in optical work with the incident center field. In direction v, radiate
the coefficient times ∏ sinc(t (vᵢ−sᵢ)/2) with the same center phase as
before. Absorbed power density remains constant per cell. The signed phase
gradient does not model intravoxel heating gradients.

For the synthetic case above, absorption divided by the weak-loss limit
k Imχ d³ is 0.843428 with a constant basis and 0.99999956 with incident phase.
With eight 60 nm cells covering the same cube these become 0.958847 and
0.99999956. This removes the leading weak-contrast phase averaging error.
The field can still deviate strongly from an incident wave. With n = 3+0.1i,
a single incident-phase cell gives 1734.52 nm² absorption and eight
constant cells give 2040.57 nm². Neither number certifies convergence.
Use pitch refinement and compare both bases before interpreting resonances.

默认 constant。弱反差粗网格可选 incident，在每格内沿入射方向保留背景介质中的
传播相位，测试函数取共轭。载波非零的轴保留位移符号，零分量可翻转，绝对值相等的轴可配合符号互换，未知数个数不变，积分成本上升。
material_field 为格心系数，moment_nm3 包含格内相位积分。远场须使用
phase_coefficient_nm3 和出射方向减入射方向的形状因子。每格吸收密度仍为常数。
示例相对一阶弱损耗极限的吸收比从 0.843428 改善为 0.99999956。强反差和共振时
场未必沿入射方向传播，仍需分别改变基函数和格距，不应据此判定空间收敛。

## Optional spatial residual / 可选空间残差

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":120,"cells":[{"ijk":[0,0,0],"n":[3,0.1]}],"spatial_check":true}
```

Set spatial_check to true to test the computed field on eight half-pitch
children per original cube, without solving for new unknowns. Both bases
are nested. For incident phase, lift each parent coefficient to child center
with exp(i k s·ΔR) and apply its conjugate when averaging residuals back.
diagnostics.spatial reports the RMS over all child tests (projected_rms),
its RMS after restriction to parents (parent_rms, ideally zero by Galerkin
orthogonality), change under doubled quadrature (quadrature_change), and
each parent region's residual_rms. The incident field amplitude is one.
The largest residual identifies a region to examine, not a local error bound.

For A = I − Kχ, exact field E and approximate field H, the L² norm of the
orthogonal projection of b − AH onto any child test space cannot exceed
‖A‖ ‖E−H‖. The static part of K is a negative longitudinal projection
in full space (Fourier symbol −ξξᵀ/|ξ|²), restricted after zero extension,
so its norm is at most one. For r > 0 put g = (exp(i k r)−1)/r.
The regular remainder has radial and tangential eigenvalues before
division by 4π given by

    k² exp(i k r)/r + g'' = −2 g'/r
    k² exp(i k r)/r + g'/r .

Since g = i k ∫₀¹ exp(i k r u) du, |g'| ≤ k²/2. The spectral norm
of this remainder is bounded by 3 k²/(8πr). Its integral over a region
of given volume is bounded by integrating the majorant over the equal-volume
ball of radius R about the evaluation point. The Schur test on source and
receiver then gives

    operator_bound = 1 + max |χ| (1 + 3(kR)²/4)
    estimated_relative_floor = projected_rms / (operator_bound × coarse_field_rms).

This estimates a **lower** bound on ‖E−H‖/‖H‖ over the supplied cubes.
Only exact integration gives the mathematical bound. The diagnostic uses
numerical quadrature, with no rigorous enclosure of quadrature or roundoff.
It does not bound errors in cross sections or temperatures. A small value
is inconclusive even for exact integration.

The default spatial_rtol is 0.05. A larger floor yields exceeds_tolerance.
If quadrature_change or parent_rms exceeds rtol the screen reports
quadrature_unresolved first. More than 64 children or 128 child blocks
gives over_budget for this check. All three cases set the overall status to
unresolved and retain the original coarse solution. An inconclusive screen
leaves the usual numerical status unchanged. grid_refinement_verified
remains false. A receiver will suppress detection for an unresolved source.

Synthetic 120 nm cube at 532 nm with index 3+0.1i, same volume throughout.

| basis | cells | absorption nm² | projected RMS | estimated relative floor |
|---|---:|---:|---:|---:|
| constant | 1 |1321.00|0.43340|9.66%|
| incident | 1 |1734.52|0.36162|7.04%|
| constant | 8 |2040.57|0.49248|8.83%|

The two single-cell power balance errors are below 10⁻¹⁴ relative.
The residual still flags both fields and the eight-cell result. For a
matched host at normal incidence, the constant basis gives exactly
projected_rms² = sinc²(kd/4) − sinc²(kd/2) in exact arithmetic, while
the incident basis gives zero. This tests the estimator independently.

启用 spatial_check 后，把粗格场代回八个半格的测试空间，不另解新场。
沿用入射相位基时对子格系数补偿格心相位。projected_rms 为子格投影残差，
parent_rms 为回到父格的残差，后者应接近零。静态纵向投影与动态核的范数
给出上式。estimated_relative_floor 估计连续场误差相对粗场 L² 范数的**下限**。
求积加倍差值不保证严密包围数值误差。小值不能证明收敛，也不能把该指标当成
吸收、散射、温升或单格误差界。此处残差定位仅供选择进一步检查的区域。

超过默认 5% 空间阈值、求积未解析或子格预算超限时，总状态为 unresolved，
保留原解。最多测试 64 个子格和 128 种子格位移块。上表合成强反差算例即使
功率平衡通过，三组场仍都触发警示。无反差平面波极限另有独立解析核对。

## Local refinement / 局部八分

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"refine_ijk":[[1,0,0]]}
```

First run without refine_ijk and enable spatial_check to rank regions by
their child residual RMS. For a separate solve, remove spatial_check and
list occupied integer triples in refine_ijk. Each selected parent becomes
eight independent cells of pitch d/2 at offsets ±d/4 in x,y,z. Both bases
support one level, up to 64 leaves and 128 distinct interaction blocks
including pitch. All remaining cells retain their original trial functions.
For a coarse-fine block partition the coarse volume into eight equal pieces.
Sum the source pieces or average the receiver tests, including the phase
rotations below for incident basis. Compute optical work, loss
and coherent far fields at each leaf's own pitch and center.

moments retains parent order. A refined parent reports a projected
material_field (volume average for the constant basis) and the sums of moment_nm3 and absorption_nm2. For local
fields or heat use children instead, with octant bits xyz (0 low, 1 high),
center_nm and the same per-cell quantities. Summing both levels would double
count. Existing parent-grid heat transfer preserves the integrated parent
power but averages away internal heat gradients. host_kd uses parent pitch,
max_internal_kd uses actual leaf pitch. A computed status still leaves
grid_refinement_verified false.

### Synthetic comparison / 合成对照

Use the two touching cubes above, electric polarization x. For uniform m
subdivisions per edge use origin_nm = [40/m−40] repeated three times,
pitch_nm = 80/m and indices [0,2m) × [0,m) × [0,m). Keep the index step at
x = 40 nm. Compare the complex vector field to m = 3 by exact piecewise
integration on six subdivisions per parent edge. Report ‖E−E₃‖₂/‖E₃‖₂.

| refinement | leaves | field difference | absorption nm² | scattering nm² |
|---|---:|---:|---:|---:|
| neither |2|33.59%|936.79|3351.08|
| x = 0 nm |9|31.73%|1041.06|3567.27|
| x = 80 nm |9|23.48%|988.54|3460.60|
| both (m = 2) |16|20.28%|1117.49|3684.24|
| reference (m = 3) |54|—|1217.87|3915.43|

The larger projected residual (0.39944 versus 0.34090) occurs at x = 80 nm.
Refining there reduces the field difference most for nine leaves. Refining
the high-index cell at x = 0 nm brings absorption closer instead. The
reference is a finer numerical comparison, with no continuum certification.
The receiver test independently checks the low-loss projected forward
amplitude at both pitches. Tests omit the larger spatial sweep.

先单独用 spatial_check 查看原格残差，再关闭该检查，用 refine_ijk 指定待细分
的已有格。两种基均支持，最多 64 个叶格。粗细耦合将粗格划为八份，源端相加，
接收测试端平均。每个子格独立求场并按实际格距和位置计算损耗与辐射。
父格保留输入顺序，常数基场为体积平均，偶极矩和吸收为求和。children 中 octant
各位表示 xyz 低半区 0 或高半区 1。热源只能选一层计数。原父格网格交接
仍会平均掉格内热梯度。

上表对照为合成计算。按残差选择 x = 80 nm 格，九个叶格的相对复场差异从
33.59% 降至 23.48%。若主要关心吸收，细分高折射率格更接近参考结果。
54 格对照本身尚未证明收敛，不能用总功率闭合代替场误差检查。

### Absorption-weighted residual / 吸收目标加密

With spatial_check enabled, set absorption_goal to true to solve two
extra linear systems on the existing virtual child mesh (same limits).
For example, pipe this line to the installed CLI in JSONL mode.

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"spatial_check":true,"absorption_goal":true}
```

Let u be the lifted parent solution, A the child operator, r = b − Au.
Solve Ae = r, then Aᴴz = W(2u+e), with real diagonal
W = k (d/2)³ Im χ. The difference in total absorption between meshes is
Re(zᴴr), including the quadratic term eᴴWe. diagnostics.spatial.goal
reports this change from direct field energies (delta_nm2), signed dual
sum minus that change (closure_nm2), and both relative linear residuals.
Each spatial.cells entry reports absorption_work_nm2 for the residual
components in that parent. A lossless neighbor can influence distant
absorption. Contributions can cancel. Check spatial and linear diagnostics
before ranking magnitudes. The extra solves leave all returned optical
moments and cross sections on the original grid.

In the example, the x = 0 and 80 nm parents contribute +118.020 and
+62.679 nm² respectively. Together these recover the +180.698 nm² change.
Refining only the first actually changes absorption by +104.27 nm².
A partial refinement changes the operator and requires its own solve.

合成双格算例中，按吸收贡献绝对值优先加密左格，与按场残差选右格不同。
分格数值表示全域细化时各处残差对总吸收截面变化的有符号贡献，单位 nm²。
单独加密后的收益要重新求解。此差值只比较两级离散，无法证明连续解误差，
也不能当作局部热源。启用此选项后，主输出仍使用原格。

#### Signed receiver / 带符号的热响应

Optional goal_weights supplies one row per input cell with eight finite
dimensionless factors in octant order (4x+2y+z). Each entry multiplies W
on that child for both field energies. The effective coarse weight is
the row mean. With goal.weighted true, the work and delta refer to this
weighted functional. The physical heating remains nonnegative.

Run `python examples/cube_depth.py` with both engines installed
(OS Physics c02eef56d1c519d8b876d8063dbd834e85165fa2).
A synthetic 40 × 40 × 80 nm rod in vacuum has index 1.8+0.07i at
532 nm. Apply 10⁷ W/m² along +z. For a constant 1 W/(m K) thermal
conductivity, insulated sides and length H, compare two steady solves.
Subtract the far end rise with z=H fixed at 300 K from the far end rise
with z=0 fixed at 300 K. The difference weights each absorbed watt by
(2z/H−1)H/(k A), with A the cross section. Four equal depth bins preserve
the first moment at both optical resolutions. Temperatures here refer to
the end cells of this thermal discretization.

左右两次恒温条件下的远端温升之差由吸收的一阶矩决定。沿 z 从低到高，
两个父格的贡献约 −2.69946 和 +2.74954 nm²，合计对应约 +25.04 µK。
原格、只分低格、只分高格、全分的温差分别约 +36、−1316、+1423、+61 µK。
局部单格细化可能破坏抵消，甚至改变符号。需同时考虑几何对称和接收量，
保留原格空间误差警告。以上为合成离散对照，未确认连续温差。

### Repeated solves / 重复求解

Within one batch or session, up to 512 integrated Green tensor blocks
are reused in least-recently-used order. The key includes the signed or
symmetry-reduced offset, host wavenumber times interaction pitch, quadrature
order and optional incident carrier vector. Contrast, source, origin phase,
matrix assembly and field solve are evaluated for each request. No cache
files or caller-owned objects are retained.

同一批次或会话的偏振及材料扫描可复用格林张量积分，缓存限 512 块。
改变归一化格距、格间偏移、积分阶数或基函数载波时相应积分重算。

## Local incident carrier / 局部细分的入射载波

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"refine_ijk":[[0,0,0]],"basis":"incident","direction":[0.6,0,0.8],"polarization":[0.8,0,-0.6],"background_n":1.2,"nodes":4}
```

On a tile centered at ΔR from the parent center let L = exp(i k s·ΔR).
The source coefficient gains L. The tested field gains conj(L)/8 when
restricted to a coarse receiver. Every half-pitch kernel uses half the
dimensionless propagation and carrier vectors. A refined parent reports

    material_field = Σ conj(L) E_child / 8
    phase_coefficient_nm3 = Σ conj(L) P_child
    moment_nm3 = Σ P_child ∏ sinc(k d sᵢ / 4)

Here d is parent pitch and P_child includes child volume and contrast.
Use n_octants in order 4x+2y+z instead of n for eight different child
indices. The projected parent coefficient preserves incident optical work.
It cannot replace resolved children in radiation or local absorption.
Run spatial_check and associated goals separately before refinement.

Synthetic oblique example above, cross sections in nm², quadrature order
4 doubled to 8. For a direct comparison set pitch_nm to 40, origin_nm to
[−20,−20,−20], remove refine_ijk and replace each parent index J with
2J + b for all eight bit triples b, keeping its material.

| grid | unknown vectors | absorption | scattering |
|---|---:|---:|---:|
| mixed |9|1155.055855|3135.178402|
| both parents split |16|1173.392110|3168.549481|
| direct half pitch |16|1173.392110|3168.549481|

The mixed calculation uses 64 signed geometry blocks. Its relative power
imbalance is 8.6 × 10⁻¹⁵. Agreement of the two 16-cell runs checks indexing
and phase consistency on the same mesh. It does not establish spatial
convergence. Tests also use a matched neighbor whose field is the projection
of the explicit child solution even when the neighbor stays coarse.

令 L 为父格载波从格心传播到子格中心的相位因子。粗格作源时乘 L，粗格作
接收测试时乘其共轭再除以八。父格场和极化系数分别按上式投影，真实积分
偶极矩直接求和。不同子格可用 n_octants 按 4x+2y+z 顺序指定材料。父格投影
保留入射光做功，辐射与局部吸收仍须使用子格。目标诊断须在细分前另行运行。
上表是斜入射合成结果。两个 16 格解等价只验证同一网格下的相位与编号。

### Oriented resonances / 非正交振子立方体

A cell can use [oriented_lorentz](oblique.md) instead of n or n_octants.
All axes are in the common laboratory frame. Transform the integrated
Green block from the cache back to this frame before applying it to
χ E with χ=ε/εhost−I. Reversing the matrix order changes the field.
The dissipated cross section of each term is k V Im χⱼ |aⱼ·E|² in nm².
Read oscillator_nm2 in input order on this cell and any refined children.
Here max_internal_kd uses the square root of an absolute row sum bound
on relative permittivity. Use explicit refine_ijk for resolution checks.
A separate coarse solve can use spatial_check and the goals below.

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"oriented_lorentz":{"source":"synthetic","valid_nm":[480,700],"epsilon_inf":2.25,"terms":[{"axis":[1,0,0],"term":[0.02,515,0.08]},{"axis":[1,1,0],"term":[0.04,620,0.12]},{"axis":[0,0,1],"term":[0.03,580,0.1]},{"axis":[1,-1,1],"term":[0.07,550,0.15]}]}},{"ijk":[1,-1,0],"n":[1.65,0.01]}]}
```

两格合成算例的吸收截面为 136.398 nm²。仅细分第一格得到
140.732 nm²，两格均细分得到 142.096 nm²。每次均核对消光、
散射与吸收，功率闭合并不意味着 140 nm² 的判断可靠。
`node tests/cubewave.cjs` 另用单格立方对称性核对秩一响应。
背景匹配、轴向 [1,1,0]、x 偏振时各截面为对应各向同性单格的一半。
正交态无散射，近零响应的相对误差指标可能无意义。

#### Tensor refinement / 张量材料细分

Set spatial_check and absorption_goal true on the unrefined device.
The reciprocal χ is complex symmetric. Its largest absolute row sum
bounds the spectral norm used in the field screen. In the absorption
objective let B = Im χ and let u and w be the lifted and corrected fields.
Use the real part of (w−u)†B(w+u) including all off-diagonal terms.
A cubereceiver mode_goal instead contracts the complex receiver row
with the tensor, without conjugating χ. Both goals predict the change
to the specified child grid, with no extrapolation to zero pitch.

上例场误差估计下限约 7.95%，超过 5% 示例容差。两格吸收贡献为
+4.423 和 +1.275 nm²，合计 +5.698 nm²。安装检查再取 1 mm 距离、
0.6 × 0.4 mm 接收面、1000 W/m² 入射，直接细分的复振幅变化为
(−0.94334−5.52893i) × 10⁻¹⁰ √W，与转置求解核对。接收复算采用
0.2 的场筛查阈值，未排除更细网格仍会改变结果。

### Net vacuum radiation force / 真空中整体辐射力

```json
{"task":"cubewave","wavelength_nm":640,"pitch_nm":4,"force_irradiance_W_m2":1000,"cells":[{"ijk":[0,0,0],"n":1.6},{"ijk":[40,0,0],"n":[1.4,0.4]}],"polarization":[0,1,0]}
```

Pass this request to python -m os_photonics. For a plane wave in vacuum
force_irradiance_W_m2 requests the steady force on the whole array.
Let d be the incident direction and u an outgoing direction. Integrate
the scattered first moment J=∫u dCsca in nm² using the same coherent
far field as the scattering cross section. For irradiance I in W/m²
the force in N is I·10⁻¹⁸ (Cext d−J)/299792458.
Independently accumulate longitudinal_N from Cabs + ∫ |d−u|² dCsca/2
with the same scale. closure_N gives the projected difference.
quadrature_change_N measures the first-moment change on doubling
angular order. The overall test scales the moment difference by Csca.
Check absolute changes separately for small lateral components.
No material-host momentum convention, individual particle force,
substrate reaction, mechanical dynamics or thermal recoil is supplied.

In this synthetic quarter-wave pair the y dipole moments have different
phases. The x-directed scattered moment is about +1.26881×10⁻⁶ nm².
Reflection across x=0 reverses the lateral force. For point sources
with those moments, integrate over azimuth around x first. With μ=uₓ,
the factor 1−uᵧ² integrates to π(1+μ²). The unit cube form factor
squared differs from one by at most (kd)²/12 at this small pitch.
Run node tests/cubewave.cjs to compare the signed interference term.

入射沿 +z，偏振沿 y，输入辐照度 1000 W/m²。算例的整体横向力约
−4.2323×10⁻³⁰ N，纵向约 1.34627×10⁻²⁴ N。积分散射角分布的一阶矩，
不能只根据消光或吸收确定横向力。只核验离散模型，未估计实际力的
可测性，也未证明体积网格收敛。

### Momentum versus a sphere / 动量对照球体解析解

Run `python examples/sphere_momentum.py` after installation. For the
synthetic 80 nm sphere, n=1.5+0.01i, λ=532 nm, 1000 W/m²,
the [Mie reference](mie.md) gives 1.14052×10⁻²⁰ N. Select centers
inside a sphere, then adjust pitch to preserve volume exactly.
The 8, 19 and 32 cube cases vary shape as well as pitch.

In the incident basis, the +z carrier permits x and y reflections
and exchange. Transform both tensor indices back to the laboratory
frame before applying the local material. The 32-cube mesh uses
40 blocks instead of 171 signed offsets, with the same 128 limit.
No near-zero direction component is rounded to zero for this reuse.

两种基函数的 32 格纵向力与球体解析值相差均小于 0.1%，但常量基函数
散射一阶矩偏低 14.28%，入射载波基函数偏低 4.62%。消光与散射一阶矩
的误差相抵。整体力接近解析值不能证明散射方向分布或形状已经收敛。

### Orientation holdout / 斜入射留出

A signed permutation S satisfying S q=q transforms the Green block as
K(S Δ,q)=S K(Δ,q) Sᵀ. Group only exactly equal absolute components
of q, ordering offsets after accounting for signs. Apply the inverse
transform on both indices. For q parallel to (1,−1,1), this uses 43
blocks for the 32-cell model, again within the 128-block budget.
The test checks a nonsymmetric lossy cluster against uncompressed
signed displacements to exercise the two negative sign changes.

For the same volume-matched sphere benchmark, take (1,1,0)/√2 input
polarization and project force onto (1,−1,−2)/√6. The exact sphere
has zero transverse force. On the 8,19,32 cell shapes the signed
component changes sign, reaching −0.15404% of the Mie axial force on
the final grid. Switching to the perpendicular input polarization
reverses it. Equal incoherent weights cancel the lateral error as
required by threefold symmetry of the geometry around this direction.

球体受力沿传播方向。阶梯化的几何在体对角线照明下仍可能出现横向力，
换一组正交偏振后抵消。不能只看非偏振平均结果，也不能把离散外形
引入的横向分量当作球体的真实响应。绝对值接近但不同的方向分量
不共用这一对称性。

### Counterpropagating illumination / 反向相干平面波

```json
{"task":"cubewave","wavelength_nm":640,"pitch_nm":4,"force_irradiance_W_m2":1000,"cells":[{"ijk":[0,0,0],"n":1.6}],"polarization":[0,1,0],"counter":{"amplitude":[0,1]}}
```

Optional counter adds a mutually coherent wave in the opposite direction.
Use the constant basis and vacuum force option without spatial_check.
counter.amplitude is a complex field multiplier at the coordinate origin
relative to the first unit polarization. The second polarization defaults
to the same laboratory electric vector. Supply a separate transverse
unit polarization if needed. Its irradiance is the first irradiance
times squared amplitude. Cross sections stay referenced to the first
beam's irradiance. The two incident cell averages drive one common
current solution. Near cancellation of **all** averages requires refinement.

Each signed extinction Cⱼ uses work of incident wave j on that same
solution. Their sum supplies absorption and scattering. Their difference
supplies axial incident momentum removal, so replace Cext by C₁−C₂ in
the force formula above, and subtract 2 C₂ in the longitudinal check.
C₂ can be negative, including in passive systems.

For counter amplitude i and a centered vacuum cell, the incident
intensity is proportional to 2+2 sin(2kz). The static single-cell
field gives force 2 k d³ χ/(1+χ/3) times I·10⁻¹⁸/c at z=0.
Here χ=1.6²−1. This is a discretization limit, not the continuum
polarizability of a cube. The dynamic solution gives 4.30212×10⁻²⁴ N
and eight subcells give 4.33203×10⁻²⁴ N.

两束等强相干光形成驻波。即使入射净能流为零，介质仍可受到强度梯度
产生的力。沿 z 移动四分之一波长后力变号，在八分之一波长处为零。
两束消光贡献要按传播方向分别计入，不能把它们当作独立功率相加。
相位参考在坐标原点，未对热运动、时间漂移或支撑受力建模。

### Force conditional on absorption / 吸收读数约束下的受力

Run `python examples/standing.py` or pass JSON to
`python -m os_photonics.standing`. Use source and a cubewave device
with force irradiance but no counter. Give the signed unit force
projection axis, ratio of backward to forward **irradiance**, visibility
(maximum modulus of the mean relative phasor, default one) and optional
heat_interval_W, an absolute absorbed power interval in watts.
The waves have the same fixed laboratory polarization. Their powers
are constant. Only relative phase varies across realizations. A heat
reading requires a calibrated link to this same absorption and exposure.

Each power or force projection is affine in Re γ and Im γ, where γ
is the phase ensemble mean. Four quadrature phases starting at π/4
recover [constant,real coefficient,imaginary coefficient]. Use the
same γ in both. Rotate coordinates on the coherence disk to align
the first with absorption. Clip the unconstrained extremizer in that
coordinate and take the appropriate sign on the circle. A 1e−12
relative roundoff guard expands the observation interval. The returned
coherence is a mean phasor. For modulus below one, realize it as a
mixture of phases, without changing either beam's power.

For the centered synthetic absorbing cell the heat law is A₀(1+Re γ)
and axial force is F₀ Im γ. The example independently replays both
endpoints using the field solver and tests half visibility with a
two-phase ensemble. Computed limits concern this discretized model.
Resolve mesh, angular accuracy and phase statistics separately.

中心吸收格在相位相差 ±π/2 时吸收同为 6.96268×10⁻¹⁷ W，但轴向力
分别为 ±4.30574×10⁻²⁴ N。读数介于 1.8 和 1.9 倍基准吸收时，
受力绝对值至多为峰值的 60%，仍不能判定方向。若平均相量的模
最多为 0.5，该读数与模型不相容。假定光学吸收与共同曝光一致，
未把实际温度直接当作吸收功率。

See [prescribed independent mirror forces](mirror_couple.md) for a rigid
bench and support response. 预设镜面力偶单独验算，未从整体力推测局部分布。

### Single-wavelength principal axes / 单波长主轴

A full cube can replace `n` with e.g.

```json
{"principal":{"source":"synthetic uniaxial","wavelength_nm":532,
 "axes":[[1,0,0],[0,1,0],[0,0,1]],"indices":[[1.5,0.01],[1.5,0.01],1.3]}}
```

Rows are real orthonormal laboratory directions. Each passive absolute
index is squared and multiplied by its direction's outer product to
form the relative permittivity contribution. The solve uses the sum
divided by host permittivity minus identity. The material excludes
`n_octants` and `oriented_lorentz` too. Supply provenance and the exact
solve wavelength. No interpolation or dispersion inference is performed.
Moment output retains `principal_source` and the three absorbed cross
sections `principal_nm2` in input order. These are field projections
in one coupled solution. They are not spatially separated heat sources.
测试以旋转 45° 的单方块核对两个独立标量解的复偶极矩和分轴损耗。

### Two transverse mirrors / 双镜面对称约化

Opt in with `mirror_xy:true` for constant cubes, axial incidence
(±z), x polarization including any counter wave, no refinement or
spatial check. Supply the entire geometry. The x and y index ranges
must each have half-integral midpoints. Every site must have three
partners. For reflection matrix D check χ′=DχD in lab coordinates.
The drive selects E′=Dxx D E. Thus Ex is even, Ey changes sign on
either reflection and Ez changes sign on x reflection alone.

The matrix adds signed partner columns before solving one quadrant
(up to 64 independent cells, 256 physical cells, same 128 block cap).
Both quadratures check the residual on **all** rows after expansion.
All output fields, absorption and angular integrals cover the full object.
See `diagnostics.independent_cells`. An asymmetric sample, a missing
partner or an incompatible drive is rejected.

Run `python examples/sphere_momentum.py`. With the [surface-normal
mixture](shellgrid.md) at R=150 nm, 64 → 184 physical cells (16 → 46
independent) give −4.1682 → −4.9523 × 10⁻²⁰ N. Relative errors against
the sphere are still 48% and 38%. 输入完整几何，按材料张量和入射
偏振校验对称性，求解后检查全部方程。网格误差仍大。

### Axial torque / 轴向光力矩

With vacuum force enabled, set `axial_torque:true` for a single ±z
plane wave and at least six polar nodes. The axis is laboratory +z
through coordinate zero, even for incidence from +z toward −z.
Moving the object in x or y with origin_nm changes the lever arm.
The new output is `momentum.axial_torque`.

For exp(−iωt), replace the tested incident field E in the extinction
functional by i ẑ × E, the generator of rotations acting on this
plane wave. The resulting signed area is `extinction_nm2` inside the
torque record. Expand scattered components in the rotating local
θ,φ basis in exp(i m φ). Each channel carries total axial angular
momentum m times its power divided by ω. The basis already rotates,
so adding a separate spin recoil would double count. Integrate by
the same polar rule as scattered power. `scattering_by_m_nm2` starts
at `first_m` and increases by one. `scattered_nm2` is its m-weighted sum.
Multiply the signed extinction minus this sum by I × 10⁻¹⁸ / ω for
`torque_N_m`. Only the total object response is determined.

The angular indicator adds the coarse/fine signed difference and
Nyquist-weighted outer-bin powers at both resolutions. It contributes
to the numerical status. It cannot exclude aliasing, especially for
large lateral offsets, or bound shape errors. Check larger angular
orders, grid refinement and changes of origin independently.

Run `node tests/cubewave.cjs`. For one synthetic 20 nm cell with index
1.5+0.01i at 532 nm and 1000 W/m², (x ± i y)/√2 gives opposite
±4.00925 × 10⁻³¹ N m, matching ±absorbed power/ω in this discretization.
For a dissimilar pair moved by +80 nm in y, check Δτz=−80 nm Fx.
这两项分别检查圆偏振符号和力臂。结果依赖场离散，不能推断局部载荷，
也不表示实际仪器表现。

### Vector torque about a specified point / 关于指定点的三维力矩

Set `torque_origin_nm:[0,0,0]` or another lab point O, with vacuum
force irradiance. Read `momentum.torque.torque_N_m` in laboratory xyz.
This supports oblique incidence, the incident basis, and counter waves
within their existing restrictions. It integrates the rotation generator
directly. No azimuthal order truncation is introduced, but angular
quadrature and spatial resolution still matter.

For axis a use Jₐ=−i(r−O)×∇|ₐ+i eₐ× acting on the electric field.
For each leaf at R and pitch d, let H(v)=∏ sinc(kd vᵢ/2) and let b
be the basis carrier direction (zero for constant cells). In incident
work, act on each tested plane wave of direction u with spin i eₐ×
and the scalar factor

    k [(R−O)×u]ₐ + i [u×∇ log H(u−b)]ₐ .

Sum before taking the signed extinction. For scattered amplitude use
the outgoing direction u and reverse the sign of the imaginary term,
from the negative Fourier phase. The transverse projector commutes
with total rotations, so contract with the conjugated transverse field
and integrate the real part over solid angle. Subtract this recoil
from extinction and multiply by I × 10⁻¹⁸ / ω. The signed area triples
are reported in nm². The quadrature change is an absolute torque
difference and enters status normalized by scattered power divided by ω.

Run `node tests/cubewave.cjs`. Compare z against the independent angular
channel calculation at coordinate zero. Moving the reference from
zero to O changes torque by −O×F. A centered oblique cell also checks
the finite-cube work term by differencing a rotated incident wave.
This last term is basis dependent and can be a discretization artifact.
The tests do not certify a continuum solution.

原点与网格中心用同一实验室坐标，单位 nm。改变力矩参考点不移动
物体。斜入射时应对单元形状因子求导。网格投影会改变该项，不能
从单格数值推断真实形状力矩或局部受力分布。
