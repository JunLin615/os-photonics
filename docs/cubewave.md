# Full-cube volume integral scattering / 完整立方格体积分散射

```json
{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":[1.8,0.02]},{"ijk":[1,0,0],"n":[1.8,0.02]}]}
```

Use the example with the CommonJS function in `os_photonics/cubewave.cjs`.
Run `node tests/cubewave.cjs` for synthetic checks. This is a small full-wave
reference for finite nonmagnetic dielectric objects and arrays in a uniform
transparent medium. Each of 1–64 distinct integer triples ijk gives the center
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
128-block budget now counts signed vector displacements without permutations.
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
传播相位，测试函数取共轭。块预算按有符号位移计算，未知数个数不变，积分成本上升。
material_field 为格心系数，moment_nm3 包含格内相位积分。远场须使用
phase_coefficient_nm3 和出射方向减入射方向的形状因子。每格吸收密度仍为常数。
示例相对一阶弱损耗极限的吸收比从 0.843428 改善为 0.99999956。强反差和共振时
场未必沿入射方向传播，仍需分别改变基函数和格距，不应据此判定空间收敛。
