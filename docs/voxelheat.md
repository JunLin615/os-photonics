# Voxel absorption and surface transfer / 体素吸收与表面映射

Run `node tests/voxelheat.cjs` from the checkout using Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下为合成计算。
All examples are synthetic.

```js
const voxelheat = require('./os_photonics/voxelheat.cjs')
const input = {
  task:'voxelheat', source:'synthetic', irradiance_W_m2:1e6,
  device:{wavelength_nm:532,pitch_nm:20,cells:[
    {ijk:[0,0,0],n:[1.5,0.02]},
    {ijk:[0,0,1],n:[1.4,0.01]}
  ]},
  origin_m:[0,0,0],axes_bench:[[1,0,0],[0,1,0],[0,0,1]],
  sheet_z_m:0
}
const output = voxelheat(input)
console.log(output.volume,output.projection,output.heat)
```

## Full cube convention / 完整立方格约定

Supply a [voxel device](voxel.md) with a uniform plane wave and
irradiance_W_m2 on a plane normal to propagation. Each site already
has a three-dimensional absorption cross section. Use no extra width,
area or cosine factor. For an invariant two-dimensional device with
a cross section in nm, use [cellheat](cellheat.md) instead.

输入[体素器件](voxel.md)和垂直传播方向截面上的均匀平面波辐照度
irradiance_W_m2。各格已给出三维吸收截面，无需另乘宽度、面积或
余弦因子。若器件沿某方向不变，二维截面单位为 nm，则使用
[cellheat](cellheat.md)。

```text
power_W[i] = irradiance_W_m2 × 1e−18 × absorption_nm2[i]
cell_volume_m3 = (device.pitch_nm × 1e−9)³
density_W_m3[i] = power_W[i] / cell_volume_m3
```

The model assumes all absorbed energy becomes heat locally and assigns
a constant time-averaged source density to each occupied cube. There
is no fluorescence, heat transport, temperature response or subcell
field reconstruction. source is a required provenance string. Keep the
input, material sources, irradiance calibration and full result together.

模型假设全部吸收能量在当地转化为热，对各个占用立方体使用均匀时间
平均热源密度。未计算荧光、热传递、温度响应和格内场重建。source 为
必填来源标识，请一起保存输入、材料来源、辐照度校准与完整结果。

volume retains input order including zero-power cells. It includes
ijk, bench points_m, three full edges_m, a shared cell_volume_m3,
power_W, density_W_m3, total_W and the power-weighted centroid_m
(null for zero total). origin_m locates local optical zero in the
right-handed bench frame. axes_bench lists the three local unit axes
in bench coordinates. For optical coordinates x,y,z in nm, map to
origin_m + 1e−9 (x ex + y ey + z ez). The local coordinates already
include device.origin_nm, the location of cell ijk = [0,0,0].

volume 按输入顺序保留所有格，包括零功率格。给出 ijk、bench 系下
的 points_m、三条完整边向量 edges_m、共用单格体积 cell_volume_m3、
power_W、density_W_m3、total_W 和功率质心 centroid_m（总功率为零
时为 null）。origin_m 指局部光学原点在右手 bench 中的位置。
axes_bench 是以 bench 表示的三条局部单位轴。局部坐标 x,y,z（nm）
映射为 origin_m + 1e−9 (x ex + y ey + z ez)。该局部坐标已经包含
device.origin_nm，即 ijk = [0,0,0] 的格心位置。

## Conservation and resolution / 守恒与分辨率

balance_error_W is extinction minus scattering minus absorption.
mapping_error_W and density_error_W compare the point sum and the
integrated density to optical absorption (relative tolerance 1e−10).
Angular balance is tested in cross sections even for zero irradiance.
The allowed residual is balance_rtol (default 1e−8) times the larger
of absolute extinction and scattering plus absorption. A failure returns
optical_balance_unresolved with the volume diagnostic and heat:null.
Refine polar_nodes and azimuth_nodes. Check spatial resolution separately
using host_kd, max_internal_kd, changes with pitch and, where applicable,
[sphere comparisons](spherecheck.md). A cell center can be up to
cell_radius_m from a point inside its cube.

balance_error_W 为消光减散射再减吸收。mapping_error_W 与
density_error_W 分别将点功率之和、密度体积分与光学总吸收比较，
相对容差为 1e−10。即使辐照度为零，仍在截面层面检查角积分平衡。
允许残差为消光绝对值与散射加吸收两者较大值乘 balance_rtol（默认
1e−8）。失败时返回 optical_balance_unresolved，保留体积诊断并令
heat 为 null。需加密 polar_nodes 和 azimuth_nodes。另行通过 host_kd、
max_internal_kd、格距变化及适用时的[球体对照](spherecheck.md)检查
空间分辨率。格内点至格心距离最大为 cell_radius_m。

## Physics receiver / Physics 接收端

Without sheet_z_m, the successful status is volume_only and heat is null.
To deliberately discard depth, supply sheet_z_m in **local meters**.
Columns with identical i,j merge into one nonoverlapping square on that
plane. projection.source_indices preserves the zero-based input groups.
max_projection_m measures the largest center displacement, and
centroid_shift_m is the projected minus original centroid vector.

省略 sheet_z_m 时，成功状态为 volume_only，heat 为空。明确需要舍弃
深度信息时，以**局部米制坐标**给出 sheet_z_m。相同 i,j 的格沿深度
合并为平面上一个互不重叠的正方形。projection.source_indices 保存各格
对应的从零开始输入下标。max_projection_m 为格心最大位移，
centroid_shift_m 为投影质心减原体积质心的矢量。

For projected status, pass only heat into Physics
[transfer footprints](https://github.com/JunLin615/os-physics/blob/0f09438ba81a017dbbfa21a5c77d6ea3d7166a90/os_physics/transfer.py)
or the [assembly absorption](https://github.com/JunLin615/os-physics/blob/0f09438ba81a017dbbfa21a5c77d6ea3d7166a90/os_physics/assembly.py)
field. The receiving triangle normals must oppose ex × ey. Receiver
vertices are in bench meters. Check coverage, unmapped watts and plane
error before thermal use. The separate
[beam importer](https://github.com/JunLin615/os-physics/blob/0f09438ba81a017dbbfa21a5c77d6ea3d7166a90/os_physics/photonics.py)
requires a beam task. It does not accept this calculation. There is
no direct volumetric transfer through these surface interfaces.

状态为 projected 时，只将 heat 传给 Physics 的 transfer footprints 或
装配的 absorption 字段。接收三角面法向须与 ex × ey 相反。接收顶点为
bench 米制坐标。应用前核对覆盖率、未映射功率及平面误差。独立的
beam 导入器要求 beam 任务，不能直接接收本计算。这些表面接口不会
传递三维体热源。

The two-cell example yields 2.54466573 and 1.33254991 pW, each in
8e−24 m³. Total absorption is 3.87721563 pW. The projection moves the
centroid by −6.87375 nm along z and the furthest center by 20 nm.
The following standalone receiver input uses this rounded total and
the same square. With Physics installed, pass it to os_physics.solve.
A full overlap should deposit one third of the total at nodes 0 and 2
and one sixth at nodes 1 and 3 by linear triangle integration. This is
an analytic expectation. Run [voxel_sheet.py](../examples/voxel_sheet.py) with both packages installed to check both diagonals using the full precision sender result.

上例两格分别吸收 2.54466573、1.33254991 pW，各占 8e−24 m³，总吸收
3.87721563 pW。投影使质心沿 z 移动 −6.87375 nm，最远格心移动 20 nm。
以下独立接收样例沿用舍入后总功率及同一正方形，安装 Physics 后可传给
os_physics.solve。按线性三角形积分，完全重合时节点 0、2 各应获得总量
的三分之一，节点 1、3 各六分之一。这是解析预期，安装两仓后运行 voxel_sheet.py，以未舍入的发送端结果分别检验两种三角剖分。

```json
{
  "kind":"transfer","operation":"footprints","frame":"bench","mesh_frame":"bench",
  "source":"synthetic","points_m":[[0,0,0]],
  "power_W":[3.87721563e-12],"total_W":3.87721563e-12,
  "cell_edges_m":[[2e-8,0,0],[0,2e-8,0]],
  "nodes_m":[[-1e-8,-1e-8,0],[1e-8,-1e-8,0],[1e-8,1e-8,0],[-1e-8,1e-8,0]],
  "triangles":[[0,2,1],[0,3,2]],"tolerance_m":1e-12
}
```

## Iterative optical solve / 迭代光学求解

Use device.task = "voxeliter" for the [iterative solver](voxeliter.md).
Omitting it preserves the dense solver. Put iteration and cell budgets in
device. The top-level balance_rtol controls the optical balance check.
Inspect optical.status and optical.residual. Budget and iteration failures
return optical_unresolved with null volume and heat. A failed balance
check retains diagnostic volume data but suppresses the sheet.

The second case in voxel_sheet.py grades the extinction coefficient along
x across 75 cells. Projection onto 25 patches retains roughly 205.4 pW
and an x centroid of 5.215 nm, while dropping about 20.24 nm of depth.
The receiver should reproduce both lateral first moments. GMRES residual
does not estimate geometry, material or depth projection error.

指定 device.task 为 voxeliter 可启用迭代解，省略时仍使用直接解。迭代
和体素预算放在 device，功率平衡容差用外层 balance_rtol。超预算或未
收敛时无体热源和投影。功率失衡时仅保留体数据供诊断。联算脚本第二例
沿 x 改变消光系数，将 75 格投为 25 个面元，核对约 205.4 pW 的总功率
和 5.215 nm 的横向重心。投影丢失约 20.24 nm 深度。迭代残差不能估计
几何、材料或深度投影误差。

## Partial sphere volume / 球体部分体积

Use a [voxeliter sphere](voxeliter.md) with explicit device.task = voxeliter.
See [volumegrid](volumegrid.md) for a complete synthetic example.
The sphere request excludes explicit cells, pitch_nm, origin_nm and sheet_z_m.
A projected rectangular footprint cannot represent the clipped support.
Full-cube requests reject partial fill metadata.

Volumes with geometry = sphere_parts use a separate material_volume_m3 per
index. Divide the site power by that volume to obtain density_W_m3. points_m
are material centroids in bench coordinates. optical_points_m are the adjusted
optical quadrature sites. optical_shift_m reports their power centroid minus
the material power centroid. The mapping assumes uniform heat production
inside each clipped part. No scalar cell_volume_m3 or full edges_m are
provided for these parts. occupied_m3 sums their volumes and volume_error_m3
subtracts the analytic ball volume. The cell_radius_m diagnostic uses the
cube diagonal as a conservative distance bound from a material centroid.

球体使用 [voxeliter](voxeliter.md) 的 sphere，须显式指定 device.task 为 voxeliter。
完整合成示例见 [volumegrid](volumegrid.md)。不能混用显式 cells、pitch_nm、origin_nm，
也不支持 sheet_z_m 矩形投影。完整立方格请求拒绝部分填充标记。

geometry 为 sphere_parts 时，每格功率除以各自 material_volume_m3 才得到材料内密度。
points_m 是 bench 下的材料质心，optical_points_m 是光学积分点。optical_shift_m
为积分点加权质心减材料加权质心。假设各切割部分内部均匀发热。省略统一的 cell_volume_m3
和完整立方格边向量 edges_m。occupied_m3 为材料总体积，volume_error_m3 为该体积减去
解析球体积。cell_radius_m 取整格对角线，保守估计材料质心至任意格内点的距离。

## Coherent focus / 相干聚焦

For voxeliter only, replace irradiance_W_m2 with focus, e.g.
`{"power_W":0.001,"na":0.8,"basis":"radial"}` using the [voxfocus](voxfocus.md)
conventions in the optical frame. Source and device remain at the top level.
The reference intensity P/λ_medium² scales the squared coherent local field.
Do not apply the on-axis intensity again. optical.focus (solver.focus in volumegrid)
includes the incident, absorbed and collected powers. In addition to the source
power audit, require incident normalization and beam closure relative to input,
and scattering quadrature agreement relative to scattered watts, within balance_rtol.
These checks cannot certify local convergence.

用 [focused_volume.py](../examples/focused_volume.py) 对照居中球体解析总吸收，
再分别改变直径格数与热网格。热学假设整个立方体均质，底面定温，其余绝热。
顶面平均温升由热源相对底面的一阶矩除以导热系数和横截面积给出。
map_bias_K 表示网格中心替代真实材料分块质心引起的偏差，
moment_residual_K 是扣除该偏差后的热解残差。解析球解只校验总吸收，不校验局部热点。

### Full cubes / 完整立方体

For a prescribed plane wave, device.task can also be
[cubewave](cubewave.md). Use its complete constant-basis cells.
An unresolved optical quadrature or linear solve withholds both maps.
The additional balance_rtol gate for sheet export remains. Inspect
optical.diagnostics. Numerical power closure cannot validate the grid.

取内置 cubewave 两格输入，辐照度 10⁶ W/m²，局部 x 指向台架 y，
局部 y 指向台架 −x，原点为零。体热源和压至 z=0 的面热源均为
57.18160547 pW，热源质心在台架 y=20 nm。网格变化仍会改变吸收。

## Depth loss / 压缩深度引起的误差

For full cubes with uniform absorbed power density and a requested
sheet, projection.depth now includes signed_W_m, absolute_W_m and
second_W_m2. These integrate z−sheet_z_m, its absolute value and
its square against absorbed power. Columns follow source_indices.
max_support_distance_m includes the half-cell beyond the furthest
center. For a center offset d and pitch L the mean square is
d²+L²/12. For |d|<L/2 the mean absolute offset is L/4+d²/L.
A response kernel with depth derivative bounded in magnitude by G
thus has a sheet substitution error at most G times absolute_W_m.
This quantifies geometric projection only. It assumes no lateral
remapping and does not bound optical discretization error.

上例中两格厚度 L=40 nm。面在中心，质心偏差为零，平均绝对深度
仍为 10 nm。取均匀平板，横截面积 A=2L²，导热率 k=1 W/(m K)，
底面定温，其他面绝热。总功率 P 下，均匀体源和中心面源的稳态
体平均温升分别为 PL/(3kA) 与 3PL/(8kA)，两者顶面平均温升相等。
面源高估约 29.78 µK，等于 second_W_m2/(2LkA)。这是对规定热源
几何的解析核对。另用 cubewave 的 spatial_check 演示强反差光场
未解析时不输出体热源或面热源。运行 python tests/smoke.py。

### Cross-repo replay / 跨仓复算

With [OS Physics](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
and this package installed, run `python examples/sheet_mean.py`.
Use the two optical cubes above in a single lateral thermal column.
The local origin is the first cube center. The thermal origin in
bench meters is (−L/2,−L/2,−L/2). For N even depth cells split the
central sheet equally between its two neighbors. Preserve both watts
and the first moment. Compare cell means of temperature rise in K.

With h=L/N a unit of power in cell j (one-based) gives cell i rise
(min(i,j)−1/2)h/(kA) from the series resistances below both.
Summing gives the same 3PL/(8kA) mean for the split sheet, and
PL/(kA) × (1/3+1/(6N²)) for the uniform volume. Consequently
N=2,4,8,16 should resolve 0%,75%,93.75%,98.4375% of the continuum
bias. At two cells the projected and volume loads are identical.

两格深度会完全掩盖面投影误差。分别核对吸收功率、冷端散热、
末格平均温升和体平均温升。深度加密只检验这个均质、侧面绝热、
横截面平均的接收模型，不能代替光场网格加密。

## Local cube refinement / 局部加密传热

Set octant_heat=true in voxelheat (inside optical for volumegrid)
with a cubewave device that specifies refine_ijk. Default false keeps
one volume per parent. True uses only the eight individual losses of
each refined cell. Every unsplit cube is tiled by eight equal volumes
with one eighth of its loss to use the same intersection machinery.
This tiling adds no optical resolution. The resulting list has eight
entries per parent in input order. For local pitch d and octant bits b
in xyz order the transfer index is 2 ijk + b and its center in nm is
parent_center_nm + (b−0.5) d/2. Read diagnostics.heat_pitch_nm.
Reuse the original origin_m and axes_bench. For feedback, keep the new
index map with the weights. Do not apply them to the parent list.

双包运行 python examples/cube_depth.py。合成杆长 80 nm，横截面
40 × 40 nm²，光学第二格细分，热学按深度划四层。两次计算使用
相同的光学解。两种映射总吸收均约 1.171 nW，保留子格后质心
沿 +z 移动约 0.468 nm。侧面绝热且负 z 面固定 300 K，热导率
1 W/(m K)。用功率乘质心改变量再除以热导率及截面积，核对
末格温升差约 0.343 mK。这里检查映射，未证明光学网格收敛。

### Temperature return / 温度回传

With octant_heat enabled, steady_volume takes one material law per
parent. A refined parent applies this law separately to the eight
returned temperatures. An unsplit parent uses the volume average over
eight equal transfer cubes. The result lists optical_sites, site_power_W
and transfer_groups in the same order as indices. Each group indexes
mapping.source_ijk. Only add site_power_W once. The transpose pairing
uses the same grouping. optical_temperature_K is the state used in the
last optical calculation and returned_temperature_K is its thermal result.

For a standalone cubewave solve, replace n on a refined parent by
n_octants with eight complex indices in order 4 bx + 2 by + bz.
Use the parent material law instead for steady_volume. Test against
eight explicit half-pitch cells with different losses.

同一光杆按每 K 增加 0.002 的合成消光系数迭代。16 个传热格对应
9 个光学自由位置。未加密格回读前两个热层的均温，加密格各自回读
所在热层温度。脚本独立核对每格索引、吸收功率和温度配对。局部
迭代残差不能证明稳态唯一性或网格收敛。

### Local conversion by resonance / 分振子局部转热

Default conversion remains unity. On a cubewave device, optional
`local_conversion` requires source and fractions. Supply one row per
parent in device.cells order. An isotropic cell takes one value.
An oriented cell takes one value per oriented_lorentz term in input
order. Every number in [0,1] denotes a **fraction of absorbed energy**
turned into local heat. All children inherit their parent coefficients.
Prescribe them for this wavelength, source and specimen. This interface
does not infer bulk material properties from a film calibration.

Optical balance uses conversion.absorbed_W. Volumetric and sheet powers
contain local heat only. conversion.absorbed_by_term_W and other_W are
in transfer-cell order before spatial projection. The unassigned part
does not automatically heat a nearby cell. No secondary transport,
delayed conversion or reabsorption is included.

`python -m os_photonics < examples/cube_conversion.json` 复算三维合成例。
532 nm，入射辐照度 10⁸ W/m²。第一格按四振子分别取
[0.8,0.2,0.2,0.2]，第二格取 0.5。吸收 14.0732 nW，进入
20 nm 网格的热功率 6.9621 nW，其余 7.1111 nW。位置和体积按
bench 坐标，以米计。沿用上述半格映射，整格平均与分格积分的
热功率一致，但热源重心不同。数值可复算，未经实物校准。

### Fixed-grid thermal check / 固定网格热学复核

With the installed engines (Physics
`c02eef56d1c519d8b876d8063dbd834e85165fa2`), run
`python examples/cube_depth.py`. The final cases use cube_conversion.json
and a synthetic homogeneous 80 × 80 × 40 nm **thermal** block,
k=1 W/(m K), fixed 300 K at z− and five insulated faces.
The thermal material fills even optically clear cells. This mapping
test has no material calibration, optical feedback or interface resistance.

Independently expand the cell-centered heat source in cosine modes for
the two lateral axes and sine modes with half-integer orders in z.
Divide each coefficient by the discrete Laplacian eigenvalue. Check
all cells against Physics, total boundary power against local heat,
and last-plane average against the source first moment divided by kA.

保留相同光学解，20 nm 热网格将整格平均源换成八分格源后，
最高单元温升由 51.367 降至 50.363 mK。保持八分格源再细分
热网格至 10 nm，顶层平均仍为 21.683 mK，最高单元却升至
51.654 mK。不能以较粗网格确认 50.8 mK 上限。若假设全部吸收
就地转热，20 nm 网格最高单元约 100.821 mK。上述结果针对
单元中心的离散温升，未给出连续空间最大值。

### Two spatial heat profiles / 两区热量分配

Use `os_photonics.heat_split.peak(data)` or
`python -m os_photonics.heat_split` with JSON on standard input.

```json
{"source":"synthetic two-cell control","absorbed_W":[1,1],"total_W":1,
 "rise_K_per_W":[[4,1],[1,4]],"probes":[{"index":0,"rise_K":[2,3],"saturated":false}]}
```

Supply two nonnegative, linear temperature-rise responses (K/W) on
exactly the same ordered grid with identical boundaries and reference.
Each template has one unknown uniform conversion fraction. total_W is
the known positive local heat sum, limited by both absorbed powers.
Each cell temperature rise is affine in the first heat share. Intersect
capacity and probe constraints on that one share. The peak is the upper
envelope of these lines. The minimum can occur where the hottest cell
changes, the maximum occurs at a share endpoint. Comparisons use exact
rationals on supplied values, outputs are floating point. Cell indices
are zero based. Do not apply this to nonlinear feedback, unmodeled
heating or uncertain templates without separate error analysis.

双仓回放 `python examples/cube_depth.py` 最后一组取相同两格和 20 nm
热网格，分别对两个光学母格指定一个未知转热比例。已知局部总发热
1 nW，最高单元温升仍可在 4.354–7.927 mK 之间。增加第 28 号单元
（x 最快，坐标索引 [0,3,1]）的 4.360523 mK 合成读数，
误差 ±0.2 mK 或 ±2 mK 时上界分别约 4.561 或 6.414 mK。
仅前者支持该离散模型的 5 mK 上限。每个极值都重新求解光场和温场。

### Bounded total local heat / 总热功率误差

total_W can also be a positive ordered interval [low,high] in watts.
Keep the two powers as separate variables and intersect the total,
capacity and probe strips. Nonnegative responses make the peak
nondecreasing in either variable. Both extremes can be attained on
the boundary of the feasible polygon. Parameterize each boundary,
clip to all constraints and check its affine upper envelope. Searching
only at the reported total endpoints may miss the entire feasible set.
Reported first_share is the range of the first heat divided by the sum.

保持第 28 号单元读数误差 ±0.2 mK，总功率 1 nW 的相对误差由
±5% 放宽至 ±10% 后，最坏温升从约 4.996 增到 5.439 mK。
前者距示例限值仅约 0.004 mK，远小于已观察到的网格效应量级。
这里只判断给定热响应矩阵，不能据此判定真实最高温度。

### Finite probe footprint / 温度探测面积

Replace a probe index with `"weights":[[24,0.25],[25,0.25],[28,0.25],[29,0.25]]`
for an average over four cells. Use distinct indices, nonnegative
weights and unit sum (1e−12 roundoff allowance). Missing coverage cannot
be silently normalized. For a **fixed total**, supply optional candidates
with index or weights plus error_K, the absolute error radius. Each
candidate is evaluated alone, after existing observations, in input order.

The score ambiguity_K is the greatest peak difference for two shares
that can give the same reading. A probe response c+m u permits pairs
separated by at most 2 error_K / |m|, or any pair if m=0. At fixed separation
the signed difference of a convex peak is monotone along the share axis.
Thus a worst pair touches a feasible endpoint. Its companion is the nearest
attainable peak minimum within that separation. Return both shares,
peaks and a common reading so the result can be checked.

固定 1 nW，示例探测误差均为 ±0.2 mK。增加单格 28、上述四格、
顶层全部 16 格的等权读数后，最坏剩余峰值差约为 0.413、0.523 和
3.574 mK。顶层均值几乎不区分两个发热分布。复算脚本按每对
候选功率重新求解场和温度。这里比较的是指定数值单元上的加权观测，
没有声称实际仪器达到该空间分辨率。

### Same physical probe across meshes / 固定物理探测范围

`os_photonics.heat_split.footprint(grid,low_m,high_m)` returns weights
in x-fastest order from rectangular overlap volumes divided by the
specified volume. Use an axis-aligned box in the bench frame, with
three lower and three upper coordinates in metres. grid.origin_m is
the lower corner. Extents must exceed 1e−10 cell widths and remain
covered (1e−12 cell boundary tolerance). This assumes uniform response
through the box and piecewise constant cell temperatures.

固定台架范围 [−20,20] × [−20,20] × [0,20] nm，
总热量 1 nW，体平均温升读数 3.958850306 ±0.2 mK。运行
`python examples/cube_depth.py`，保持光学解不变。热网格从
20 nm 加密到 10 nm，探测区域分别覆盖 4 和 32 个单元。
最高温升上界从 4.613 变为 5.202 mK。因此单凭前一个离散模型
无法确认满足 5 mK 限值。不能把同一单元编号当作同一物理探头。

## Patch to bench / 有限阵列到仪器台架

Supply [array_patch](array_patch.md) as device. Put irradiance_W_m2
only on device. Omit operation or set it to finite. Use complete cubes
with local absorption converted entirely to heat. The adapter keeps the
original patch frame even for glass. optical.owners links each volume
entry to a tile, layer and pixel. Use work_W on glass and extinction_W
in a homogeneous host. No periodic absorption or specular beam is
added. Use the same optical request without sheet_z_m in volumegrid
for a three-dimensional receiver. Check balance and grid refinement
before interpreting any thermal result.

用 array_patch 作 device，辐照度只填在 device 上。省略 operation
或设为 finite。完整立方体的吸收全部就地转热。基底模型仍按原片坐标
传递，optical.owners 记录每格的片号、层号和像素。有基底用 work_W，
均匀背景用 extinction_W。不叠加周期模型吸收或镜面背景。去掉
sheet_z_m 后可交给 volumegrid。另查功率闭合与网格加密。

Synthetic contact example with one missing layer and a 90° bench
rotation. Use opposing triangle winding for the Physics receiver.
合成贴面例缺一块膜层，台架转 90°，接收面三角形法线与热源相对。

```python
from os_physics import transfer
from os_photonics import solve
d=dict(task="array_patch",source="synthetic",wavelength_nm=532,pixel_nm=30,
       periods=[2,1],layers=[dict(indices=[[[1.4,.04]]]),dict(indices=[[[1.5,.02]]])],
       missing=[[0,0,1]],irradiance_W_m2=1000,support=dict(n=1.5,gap_nm=0,feedback_rtol=1e-11))
o=dict(task="voxelheat",device=d,source="synthetic",origin_m=[0,0,0],
       axes_bench=[[0,1,0],[-1,0,0],[0,0,1]],sheet_z_m=60e-9)
r=solve(o)["result"]
assert r["status"]=="projected"
nodes=[[x,y,60e-9] for y in (-30e-9,0,30e-9) for x in (-15e-9,15e-9)]
triangles=[[0,3,1],[0,2,3],[2,5,3],[2,4,5]]
for faces in (triangles,triangles[:2]):
    receipt=transfer.solve(operation="footprints",mesh_frame="bench",nodes_m=nodes,
                           triangles=faces,tolerance_m=1e-13,**r["heat"])
    print(receipt)
```

With [Physics transfer and overlap](https://github.com/JunLin615/os-physics/tree/b74405d39d170c5199a1ccd1cbc4b0a3ac6f1571/os_physics)
the full receiver maps 4.9882278986902244e−14 W of
4.988227898690227e−14 W with no uncovered cells. The half receiver
misses index 1 and 2.6937789588054693e−14 W. Both plane errors are zero.
Full coverage gives a centroid shift below 2e−24 m.

同一版 Physics 全覆盖时无漏格，质心偏移小于 2e−24 m。去掉后一半
三角形后第 1 号格未覆盖，漏功率如上。两次平面距离误差均为零。

### Heat by layer and tile / 分层与局部转热

Before solving the preceding patch, optionally set

```python
o["local_conversion"] = dict(source="synthetic conversion", layer_fractions=[.5,1],
                             overrides=[dict(at=[1,0,0],value=0)])
```

Give one fraction from 0 to 1 for each nominal pattern layer, including
missing layers. The optional overrides set a replacement fraction on
all occupied cells of one [tile_x,tile_y,layer]. Empty or duplicate
targets are rejected. The transparent support contributes no absorption.
optical.layer_W remains absorption. conversion.fractions is expanded
in volume order. conversion.total_other_W records energy per second
outside this local heat model. Its subsequent transport is unspecified.

Here 1.768326007198348e−14 W becomes local heat. The same Physics
receiver maps 1.7683260071983473e−14 W with full coverage and misses
6.211015372559691e−15 W with the half mesh.

每个标称图案层给一个 0 至 1 的吸收转热比例，包括缺片层。可按横纵片号
和层号覆盖一个非空区域的全部体素，拒绝重复目标。透明基底不吸收。
optical.layer_W 仍为原吸收功率，conversion.fractions 按体素顺序展开，
total_other_W 记录未在当地转热的功率，不预设其去向。上例与前述
Physics 接收面联算，全覆盖及半幅遗漏结果见上。

For [focused patch illumination](array_patch.md#focus-through-the-substrate--从基底聚焦入射)
omit irradiance_W_m2 everywhere. The glass pupil supplies the scale.
基底聚焦照明时所有层级均省略辐照度，由入射孔径功率确定归一化。

## Replay focused absorption / 复用多谱线聚焦吸收

Use the packet and exposures from [array_patch](array_patch.md#focused-spectral-replay--聚焦多谱线复算)
with a complete spectral query.

```python
answer = read_focus(packet, [dict(exposures[0],weight=.4),dict(exposures[1],weight=.6)])
device = answer["device"]
if device["status"] == "computed":
    projected = solve(dict(task="voxelheat",device=device,source="synthetic",
        origin_m=[0,0,0],axes_bench=[[0,1,0],[-1,0,0],[0,0,1]],sheet_z_m=30e-9,
        local_conversion=dict(source="synthetic",layer_fractions=[.7])))["result"]
    print(projected["status"],projected["heat"])
```

The isolated reader reconstructs per-site absorption forms in W and
merges by original patch ijk. The thermal kernel needs no field solve.
Use a trusted packet and retain its provenance, exposure query and
probe errors. Check device separately from the receivers. Only complete
optical coverage with resolved site power can enter voxelheat. A missing
receiver does not suppress a valid thermal load. Older packets without
local forms need rebuilding for heat. Heat fractions apply after mixing
and must be common across exposures. See tests/patch_focus_heat.py for
a volumegrid transfer and direct comparisons.

独立读出按原片 ijk 合并各谱线的体元吸收瓦数。热映射无需重求场。
保留可信原档、曝光条件与留出偏差。逐路接收缺测不影响已解出的吸收，
但光学覆盖不全或体元未决时禁止当作完整热源。旧包缺局部数据需重建。
转热比例在混合后施加，须适用于所有曝光。上述测试另含体积传递。

### Spectral heat fractions / 逐谱线转热

For different heat fractions at different wavelengths replace the common
local_conversion above with the following synthetic records.

```python
local_conversion = dict(spectrum=[
    dict(wavelength_nm=550, source="synthetic green", layer_fractions=[.5]),
    dict(wavelength_nm=532, source="synthetic excitation", layer_fractions=[.8])])
```

For focused_absorption only, give exactly one sourced layer record
per positive-dwell wavelength, in any order. Each may include overrides.
The reader combines repeated draws at the same wavelength. Site spectral_W
and conversion.absorbed_by_term_W use device.wavelengths_nm order and
already include dwell factors. The conversion applies before the spectral
sum. total_other_W retains the excluded energy without assigning a pathway.

仅针对 focused_absorption，按非零曝光的不同波长逐一提供有来源的逐层
比例，可逐条附加局部 overrides。顺序任意，同波长重复曝光合并。每个
体元的 spectral_W 和转热输出 absorbed_by_term_W 按 device.wavelengths_nm
排列，已含曝光权重。先按谱线转热再相加，其余能量另记，未推断去向。
