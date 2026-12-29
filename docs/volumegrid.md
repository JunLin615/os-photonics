# Volumetric absorption transfer / 体吸收功率映射

```python
from os_photonics import solve
request = solve({"task":"examples"})["volumegrid"]
mapped = solve(request)["result"]
assert mapped["status"] == "mapped"
print(mapped["total_W"], mapped["shift_m"], mapped["grid"])
```

Pass optical as a [voxelheat](voxelheat.md) request without sheet_z_m.
Each source cube carries uniform absorbed density. The receiver grid
uses the bench frame, minimum corner origin_m, positive integer shape
[nx,ny,nz] and positive spacing_m. By default cubes must be aligned with the
receiver axes, which permits signed axis permutations. The default
max_cells budget is 100000 receiver cells. The mapping adds each
source wattage times the overlap volume fraction, then divides by the
receiver cell volume. Empty space has zero generation. In grid, the
generation_W_m3 array uses x + nx (y + ny z). Add conductivity and
boundary conditions separately in [OS Physics](https://github.com/JunLin615/os-physics/blob/bc789470e3305e43513e86fc8b3b9399725fafab/docs/thermal.md).

Inspect solver, total_W, mapped_W, unmapped_W and balance_error_W.
Volumes missing a fraction above 10⁻¹⁰ are listed in uncovered. An
incomplete mapping or unresolved optical solve returns a null grid.
Use coordinates near the origin to resolve small cells. shift_m is
the receiver center-of-power displacement relative to the optical
centroid. Conservation of watts alone does not preserve depth.

With both packages installed, run `python examples/volume_heat.py`.
Two synthetic absorbing cubes supply about 38.772 nW. The bottom
temperature is fixed, other faces insulated. For the 1D steady heat
equation the top rise is Σ Pᵢ(zᵢ−z₀)/(kA), about 1.63558 K. The same
formula for mapped centers follows by summing half-cell and internal
thermal resistances in the discrete stencil. One receiver cell moves
the centroid and biases this estimate by about +0.303 K. Two and four
aligned cells preserve the first moment. This is a numerical continuum
test. Nanoscale constitutive behavior and interfaces are unverified.

输入 optical 使用 voxelheat 体热源，不指定投影面。光学立方格内部
假设均匀吸收，默认轴线须与接收网格平行，可交换轴次序及反向。接收网格
使用 bench 坐标、最小角点和米制间距。默认至多 100000 个接收格。
各格按交叠体积分配功率，再除以接收体积。热源密度单位 W/m³，x 最快、
z 最慢。热导率和边界条件由接收端另行设置。覆盖不完整或光学求解
未通过时不导出网格。请保留未覆盖清单、功率平衡和重心位移。

安装两仓后运行上述联算脚本。两格合成吸收约 38.772 nW。底面恒温，
其余绝热。按一维稳态热方程，顶面温升由功率对底面的深度一阶矩决定。
单格接收虽保留总功率，仍使温升偏高约 0.303 K。对齐的两格和四格保留
深度一阶矩。此算例仅检验连续介质模型的离散与映射，未验证纳米尺度
本构和真实界面。

## Temperature return / 温度回传

Set weights to true to include transfer rows in optical cell order.
Each [index,fraction] gives a receiver flat index and its share of
the source volume. Average receiver temperatures with the same weights.
The three-bin split of two equal layers uses [⅔,⅓,0] and [0,⅓,⅔].

Run `python examples/volume_feedback.py` with both packages installed.
Import steady_volume from os_photonics.volume_feedback or pass case
JSON on stdin to `python -m os_photonics.volume_feedback`. The
[example](../examples/volume_feedback.py) defines the case. Each voxel
has [n,k] at reference_K and constant dn_dK, dk_dK in K⁻¹. Use a
fixed grid with fixed temperature or convection. No additional heat
sources are accepted. The optional relaxation in (0,1] scales the
update. The stopping test uses the unrelaxed maximum temperature
difference. Inspect history, status, optical_temperature_K and
returned_temperature_K. Temperatures outside valid_K raise errors.
Expansion, uniqueness and dynamic stability are unverified.

指定 weights 为 true 可按光学体素顺序获取接收格编号和体积交叠比例。
回传时将热学温度按相同权重平均，包括无吸收体素。两格映射为三格时，
回读权重分别为 [⅔,⅓,0] 和 [0,⅓,⅔]。安装两仓后按上述方式复算。
各格给出参考温度下的复折射率和每开尔文的变化率。固定几何和热网格，
只允许恒温或对流边界。可用 relaxation 调整迭代步长，以未松弛的
最大温差判断收敛。请核对求解状态和最后一轮输入及回传温度。超过
温度适用范围即报错。未考虑热膨胀，也未证明解的唯一性或稳定性。

## Layer temperature bias / 分层温度偏差

Run `python examples/volume_bias.py`. For two equal layers of height h,
let P and Q be the total generated watts in the bottom and top layers,
A the area, k the thermal conductivity and R = h/(kA). Integration of
the piecewise quadratic temperature above a fixed bath yields mean
rises R(P/3 + Q/2) and R(P/2 + 4Q/3). For m uniform receiver cells per
layer, summing the discrete center temperatures instead adds RP/(6m²)
and RQ/(6m²) at fixed powers. The insulated top reconstruction still
gives R(P/2 + 3Q/2). An exact top value therefore does not certify the
temperatures used in optical feedback.

In this synthetic case dk/dT for the optical extinction coefficient is
10⁻⁴ K⁻¹. Iterating the exact thermal means with the same optical solver
gives 300.7640 K and 301.5407 K. The maximum coupled temperature error
falls from 0.214 K at one cell per layer to 0.00334 K at eight.
Compare the [separate Physics study](https://github.com/JunLin615/os-physics/blob/7ab3043ec9ba38232f14a16bd388121e5ac05ac5/docs/volume_compare.md)
for surface temperatures at fixed power. This benchmark concerns layer
averages under feedback. Neither establishes the optical grid accuracy.

运行上述脚本。两层光学体素等高，底层和顶层吸收分别为 P 与 Q。
固定功率时，每层用 m 个等厚热学格，离散平均温升比二次温度分布
的解析平均值分别高 RP/(6m²) 与 RQ/(6m²)，但绝热顶面的重建温升
仍然正确。采用相同电磁求解和解析热学回传，得到 300.7640 K 与
301.5407 K。每层从一格加密到八格，耦合温度最大误差从 0.214 K
降至 0.00334 K。此项检验没有独立验证光学离散或真实热学本构。

## Sphere receiver overlap / 部分体积球的接收网格

```python
from os_photonics import solve
optical = dict(source="synthetic", irradiance_W_m2=1e6,
               origin_m=[0,0,0], axes_bench=[[1,0,0],[0,1,0],[0,0,1]],
               device=dict(task="voxeliter", wavelength_nm=532,
                           sphere=dict(radius_nm=50, n=[1.5,0.01], diameter_cells=3)))
grid = dict(frame="bench", origin_m=[-5e-8]*3, shape=[2]*3, spacing_m=[5e-8]*3)
out = solve(dict(task="volumegrid", optical=optical, grid=grid, weights=True))["result"]
assert out["status"] == "mapped"
print(out["total_W"], out["receiver_material_volume_m3"], out["shift_m"])
print(out["grid"]["generation_W_m3"])
```

The [voxelheat](voxelheat.md) spherical parts require signed permutations of
the bench axes for receiver transfer. For each occupied optical cube C and
receiver B, use |sphere ∩ C ∩ B| / |sphere ∩ C|. This accounts for empty
portions even when both grid cells have the same pitch. The denominator
comes from the same geometric operation as the numerator. Retain optical
site wattages without renormalizing uncovered parts. Divide receiver watts
by the **full receiver volume** for generation_W_m3. The material volume
vector has the same x-fastest order. Thermal material properties and
boundary conditions must be specified separately.

The geometric calculation scales to a unit ball and uses signed inclusion
and exclusion of boxes with one corner at its center. For each positive
octant box, integrate the divergence of the position vector. Three times
the volume equals the sum of face distances times clipped planar areas
plus the spherical patch area. Subtract the three excluded caps from the
octant and add their pairwise overlaps. A corner inside the sphere needs
only the box volume. This calculation is independent of the optical slice
quadrature. geometry_l1_error_m3 sums the absolute per-site volume
differences. Check source_volume_m3 against optical_volume_m3 and compare
mapped_volume_m3 + unmapped_volume_m3 to the former. The computed power
balance is independent of those geometry diagnostics.

Run `node tests/sphere_heat.cjs`. The synthetic example delivers about
108.816 pW. All eight octants contain πR³/6 ≈ 6.54498e−23 m³ of material.
The lower four receiver densities are 1.07293e11 W/m³ and the upper four
1.10339e11 W/m³. Source centroid z is 0.40333 nm. The receiver-center
shift along z is −0.05343 nm at 2³ bins, +0.06320 nm at 3³ and −0.00301 nm
at 8³. Convergence need not be monotone. Quadrature-site weighting instead
of material-centroid weighting would displace the source by +0.03339 nm.
The test checks every transfer fraction using reflection symmetry, and a
plane at x=R/2 that leaves 5/32 of the volume unmapped. Incomplete coverage
returns a null thermal grid even at zero absorption. These are transfer
checks only, without a thermal solve or independently resolved local fields.

[voxelheat](voxelheat.md) 球体部分体积传递要求光学轴为 bench 轴的带符号排列。
每个源格 C 对接收格 B 的权重为球与 C、B 三者交集体积除以球与 C 的交集体积。
分子分母均用同一几何算法。保留光学逐格瓦数，不把未覆盖功率重新分配。热源密度
generation_W_m3 按完整接收格体积计算。receiver_material_volume_m3 按同样顺序
展平，x 最快。热学材料参数与边界条件需另行指定。

在单位球中用容斥法组合以球心为角点的长方体。对第一卦限长方体，按散度定理，
体积的三倍等于三处平面截面积乘面距之和再加球面片面积。球面片从八分之一球面
扣去三个球冠，加回两两交叠；角点在球内时直接用长方体体积。该计算独立于光学切片求积。
geometry_l1_error_m3 是逐格体积绝对差之和。分别核对 source_volume_m3 与
optical_volume_m3、已映射与未映射体积之和，以及功率平衡。

示例总功率约 108.816 pW。八个分区的材料体积均为 πR³/6。下四格和上四格的热源密度
分别约 1.07293e11 和 1.10339e11 W/m³。源质心 z 为 0.40333 nm。2³、3³ 和 8³
接收格分别产生 −0.05343、+0.06320 和 −0.00301 nm 的 z 向偏移，变化不单调。
若误用光学积分点，源质心将偏移 +0.03339 nm。测试按镜面对称性核验全部传递权重，
并用 x=R/2 的平面核对缺失球冠体积占比 5/32。覆盖不全时即使吸收为零也不返回
热网格。这里仅验证功率映射，未进行热求解或独立验证局域场。

## Local index feedback / 温度回传与局域折射率

With weights=true, source_ijk gives optical site identities in transfer row
order. [sphere_feedback.py](../examples/sphere_feedback.py) uses the same
overlaps to send watts to the grid and return volume-averaged temperature.
Start steady_volume with sphere.n=[n,k], dn_dK and dk_dK at reference_K.
The angular focus is recalculated at each update. Compare the residual
and energy audits separately from optical and thermal refinement.

For direct replay, voxeliter also accepts sphere.site_indices as a list
of {ijk,n} records overriding sphere.n, one for every occupied site.
A permutation does not affect the result. Use source_ijk from the same
sphere geometry and diameter_cells. The real self correction integrates
the constant-polarization part of the spherical interaction. It does
not resolve subcell gradients, large internal jumps or expansion.

算例分别采用径向和方位偏振、4³ 和 6³ 热网格。热学介质均匀，球体仅为光学
吸收支撑。回传用球内体积交叠分数，校验两侧功率乘温升之和一致。
收敛只说明给定离散下的固定点残差较小。未验证真实材料参数或热稳定性。

## Tilted full cubes / 任意朝向的完整体素

Set rotate=true for full cubes with a right-handed orthonormal
axes_bench frame in optical. Keep the thermal grid in bench coordinates.
The entire illumination and object rotate together. To change incidence
relative to the object, change the optical solve separately. Partial
sphere cells still require alignment.

Intersect each cube with each candidate thermal box in source pitch
units. Clip its convex faces at the six planes and close every cut with
a polygon. Triangulate the faces and sum tetrahedron volumes from an
interior point. Use the original uniform source density. Do not
renormalize partial coverage. A limit of 100000 candidate intersections
applies to oblique grids. Near-coincident crossings within 1e−14 pitch
are merged on cut faces. This uses floating-point geometry. Extreme
bench offsets relative to pitch can lose precision.

运行 node tests/rotatedgrid.cjs。绕 z 轴转 45°，与原立方体等大同心的
接收盒仅覆盖 2(√2−1)≈82.84%，其余功率明确未映射，不交付热网格。
再使体对角线沿台架 z 轴，按 z 跨度三等分，首尾两块是角部四面体，
功率分数应为 1/6、2/3、1/6。安装 [指定版本的 Physics](voxelheat.md)
后可用 python examples/sheet_mean.py 核对该例冷端散热与顶面温升。
倾斜和裁切不会改善光场离散。

### Separating centroid errors / 质心偏移分解

For full cubes, covered_centroid_m is the bench power centroid
of the part inside the thermal grid, before assigning cell centers.
clipping_shift_m subtracts the full source centroid from this value.
cell_shift_m is the power-weighted mean displacement of the covered
power to receiver centers. Their sum equals shift_m up to roundoff.
Each quantity is null at zero mapped power. These diagnostics can be
read on incomplete transfers, but the grid is still withheld.
No decomposition is supplied for partial spheres.

每个裁切四面体的质心为四顶点平均，按体积和吸收功率密度加权。
只保留体对角线例最下方的三分之一跨度时，覆盖功率 1/6。
以边长 L=40 nm 计，沿台架 z 的裁切偏移为 −3L/(4√3)，
网格中心替代再贡献 −L/(4√3)。两者对应不同问题，扩大接收
范围与加密网格应分别检验。

### Tilted temperature return / 倾斜体温度回传

With steady_volume set rotate=true at case level for tilted full
cubes. The returned_temperature_K averages the piecewise constant
receiver temperatures on each optical cell using the overlap
fractions. cell_std_K is their population standard deviation on the
same support. A uniform optical index update cannot represent this
variation. A zero spread on a coarse thermal grid need not persist.

Each iteration reports max_cell_std_K and pairing_error_W_K.
For optical powers P, receiver powers Q and the overlap matrix W,
Q = W P and the returned temperature rise is Wᵀ ΔT up to tiny
normalizations. Compare P·(Wᵀ ΔT) and Q·ΔT, with ΔT relative to
reference_K. This consistency check does not measure field accuracy.

运行 python examples/sheet_mean.py。单格倾斜体按 1/6、2/3、1/6
回传三层温度。以最终吸收功率 P、热层厚 h、热柱截面积 A、
导热率 k 定义 U=Ph/(kA)，相对底面三层温升为 0.5U、4U/3、1.5U。
回传温升应为 11U/9，直接读中心会高估 U/9。合成消光系数温度斜率
为 0.001/K。离散配对量单位 W·K，冷端能量平衡仍按 W 单独核对。

### Temperature planes / 分温度数据

For full cells supply [thermal_index](thermo.md) instead of n,
dn_dK and dk_dK. Each distinct table is sampled at the fixed device
wavelength before iteration. Every plane must support that wavelength
and the temperature knots must span valid_K. The iteration updates
each uniform cube from its mean temperature. At exit index_averaging
reports n,k at the returned temperature, the overlap-weighted average
of n,k evaluated at individual thermal cell temperatures, and the
latter minus the former. Neither is a subcell electromagnetic solution.
Indices used in the final optical solve may lag the returned temperatures
by the reported fixed-point residual.

脚本末尾使用 300.6 K 处改变斜率的合成表，k=0.02+
0.001 max(0,T−300.6 K)/K。最冷格低于拐点，其余格及回传均温
均高于拐点。分别查表后求平均得到的 k 比先平均温度再查表高
0.001(300.6−T冷)/6。该诊断用来发现需细化的区域，不能视为
有效介质公式或器件响应的误差上界。部分球格仍用线性关系。

### Heterogeneous child materials / 子格独立材料

For steady_volume with a cubewave device and octant_heat enabled, a
parent in refine_ijk can supply octant_laws in place of its material.
Give eight entries in 4x+2y+z order, each either {thermal_index} or
{n, dn_dK, dk_dK} with reference [n,k] and slopes per kelvin. The
temperature range and reference kelvin value belong to the whole case.
Each child receives its own overlap-weighted temperature, even if
several children share a thermal bin. Without this option children inherit
the parent law. The optical carrier affects phase, not the local heat
density within a leaf. The thermal mesh and conductivity remain prescribed.

Run `python examples/cube_depth.py` after installing OS Physics
c02eef56d1c519d8b876d8063dbd834e85165fa2 and this package. The final
synthetic 40 nm cube has eight distinct reference indices with alternating
extinction slopes ±0.001/K. The comparison uses oblique carrier incidence,
two thermal bins and an independent explicit 20 nm optical grid.

在稳态热反馈中，对指定细分的格可用 octant_laws 代替父格材料。逐子格提供
线性温度律或温度切片表，按 4x+2y+z 排列。必须启用 octant_heat。算例在
斜入射下逐格比较热源功率、回传温度与消光系数。光学材料改变不会自动改变
热导率。两种光学输入描述同一网格，不能据此证明收敛到连续解。
