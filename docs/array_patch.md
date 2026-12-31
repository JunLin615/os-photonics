# Periodic cell and finite patch / 周期单元与有限阵列

Use the installed Python API or the JSON CLI with Node.js 18+.
The same pattern drives two full-wave calculations and can be
passed to a scattered-light receiver. No external data are needed.

```python
from os_photonics import solve
case = solve({"task": "guide", "model": "array_patch"})["example"]
for item in solve([dict(case, periods=[n, n]) for n in (1, 2, 3)]):
    r = item["result"]
    print(r["status"], r["periodic"]["absorption_W"])
    if r["status"] == "computed":
        print(r["finite"]["tiles"], r["finite_minus_periodic_W"])
```

```sh
echo '{"task":"array_patch","source":"synthetic","wavelength_nm":532,"pixel_nm":45,"indices":[[1,1],[1,[1.65,0.06]]],"periods":[2,3],"irradiance_W_m2":1000}' | python -I -m os_photonics
```

## Geometry and illumination / 几何与照明

Supply a source note, vacuum wavelength_nm, square pixel_nm, rectangular
indices[y][x] in increasing coordinates, and integer periods [Nx,Ny].
Each pixel is extruded along +z by depth_pixels times pixel_nm
(default one). Indices are absolute passive n or [n,k]. The same
transparent background_n (default 1) fills both ports and all exterior
space. No substrate interface, coating or discontinuity between copies.
The patch is centered in x,y with its front at z=0. Use exp(−iωt).

angle_deg and azimuth_deg follow [crossed](crossed.md), default zero.
Use normalized complex jones in incident [p,s] order, default
[[1,0],[0,0]]. Phases refer to the origin. Supply irradiance_W_m2
per area normal to propagation. cell_W is that irradiance times the
cell area projected normal to the incident direction. footprint_W
covers all tiles. Periodic order amplitude uses the outgoing p,s axes
and power normalization of crossed. Each fraction already includes
the angular flux factor. Transmitted amplitudes refer to the back.

输入来源说明、真空波长、正方像素边长（nm）、按 y 行和 x 列
递增的折射率矩阵、沿 x 与 y 的周期数。厚度为 depth_pixels
倍像素边长，默认一层。两侧同一透明介质。图案横向居中，前面
z=0，沿 +z 延伸。采用 exp(−iωt)，入射复振幅按 p、s 归一，
相位原点为坐标原点。辐照度按垂直传播方向的面积给定，入射
瓦数使用投影面积。透射参考面在背面。

## What to compare / 如何比较

The periodic result uses the flux deficit A = 1 − R − T over all
propagating orders. Multiply it by footprint_W to predict absorption
when ignoring edges. The finite result uses [cubewave](cubewave.md)
with a common plane wave and sums material absorption by tile. Compare
absorbed watts only. Finite scattering and extinction use cross sections
in nm². Their ratios to projected patch area need not lie in [0,1].
Boundary tiles have at least one outer edge. mean_interior_W is null
if none lie inside. Both means are per tile. Differences include both
termination effects and discretization errors.

Refine harmonics (default 1) for the periodic result and subdivision
(default 1 cube per pixel edge) for the finite result independently.
nodes, polar_nodes and rtol pass to cubewave. Computed reports its
linear and quadrature checks only. Unresolved retains its estimates.
An over_budget result preserves periodic predictions and the reason.
Use at most 64 tiles, 64 occupied cubes, a 256-pitch span per axis
and 128 distinct cube displacements up to symmetry. Outside 0.0001 ≤
2π background_n pitch_nm / wavelength_nm ≤ 2 the finite cube model
is unsupported. Host-matched
pixels need no cubes. A completely empty array has zero scattering
and no finite model. The periodic solver rejects missing propagating
orders and grazing cutoffs. Small signed flux roundoff is retained.

周期单元按各传播级总通量缺额求吸收，再乘整片投影入射功率。
有限阵列按体积分求逐单元吸收。仅比较吸收瓦数。有限散射截面
不能当作周期级次效率。外圈为边缘，均值均按单元计，无内部单元
时返回 null。差值同时含截断边缘效应和离散误差。分别加大
harmonics 和 subdivision，检查两种求解。computed 只表示
有限求解内部检查通过。超预算保留周期预测。最多 64 单元、
64 个有对比度的立方体，每轴跨度不超过 256 格距，独立位移
不超过 128 种，背景波数乘格距须在 [0.0001,2] 内。全空图案的有限模型为 null。

Set export_models=true for reusable periodic_model and finite_model
requests. Run `python -I examples/array_patch.py` in the checkout
for [cubereceiver](cubereceiver.md) with perfect direct-beam rejection.
The synthetic 3×3 example gives about 0.749 pW periodic prediction
and 0.792 pW finite absorption at the default grids. Run
`node tests/array_patch.cjs` for vacuum, uniform film, circular input,
one-cube, refinement and budget controls.

开启 export_models 可直接复用两个器件请求。上述脚本将有限
模型送到只接收散射光的相干接收面。合成 3×3 默认网格的周期
预测约 0.749 pW，有限吸收约 0.792 pW，未证空间收敛。

## Stack and missing copies / 叠层与缺片

Replace the top-level indices and depth_pixels with 1–12 layers
on the same rectangular grid, ordered along +z. Each has indices
and optionally depth_pixels (positive integer, default 1). Use a
host layer for a gap. The [crossed](crossed.md) harmonic budget applies.

```python
from os_photonics import solve
case = dict(task="array_patch", source="synthetic stack", wavelength_nm=532,
            pixel_nm=45, periods=[2, 1], irradiance_W_m2=1000,
            layers=[dict(indices=[[[1.4, .04]]]),
                    dict(indices=[[1]], depth_pixels=2),
                    dict(indices=[[[1.9, .1]]])],
            missing=[[0, 0], [1, 0, 0]], export_models=True)
r = solve(case)["result"]
if r["status"] == "computed":
    print(r["finite"]["layer_W"], r["finite"]["sites"])
    print(solve(r["finite_model"])["result"]["absorption_nm2"])
```

All indices start at zero. A missing [x,y] replaces a tile by host,
[x,y,layer] replaces one layer of one tile. Do not overlap deletions.
The periodic reference and footprint still cover the full rectangle
with the complete pattern. The difference now includes defects. Means
include empty tiles as zero and edge still means outer perimeter only.
Read finite.layer_W for summed absorption by layer and tiles[i].layer_W
for tile i = x + Nx y. Each finite.sites entry matches one finite_model
cell in order, with tile i, layer, local pixel [x,y], cube lattice ijk,
center_nm and absorbed watts. Host pixels have no entries. Here the
remaining cube is centered at [22.5,0,157.5] nm.

用 layers 替换顶层的 indices 和 depth_pixels，按 +z 排列 1 至 12
层，共用同一横向网格。各层厚度按像素计，默认 1，间隙填背景。
missing 中 [x,y] 表示整单元缺失，[x,y,层号] 表示单元内缺层，
均从零起算，不可重叠。周期参考仍用完整结构，投影面积与均值
保留空位，边缘只计矩形外圈。差异含缺片影响。finite.layer_W 和
各单元 layer_W 分别给出全片与单元逐层吸收瓦数。sites 与有限模型
立方体同序，给出单元号、层号、局部像素、格点、中心坐标及吸收瓦数。

## Build once and choose a solver / 构建后按需求解

```python
from os_photonics import solve
base = solve({"task":"examples"})["array_patch"]
models = solve(dict(base, operation="build"))["result"]
if models["status"] == "built" and models["finite_model"]:
    full, probe = solve([models["finite_model"],
                         dict(task="nearfield", device=models["voxel_model"],
                              points_nm=[[0,0,500]])])
    print(full["result"]["status"], probe["result"]["samples"][0]["total"]["E"])
```

The default operation is compare. Use finite to calculate only the
isolated patch, including when the infinite reference would hit an
order cutoff. Use build to emit periodic_model (crossed), finite_model
(cubewave) and voxel_model (voxel) without solving. The latter two
share the same cell indexing given by owners and are null for empty
patches. Geometry budgets still apply. A built result leaves solver
limits and numerical checks to each solver. Keep the source note and
irradiance separately with the exported models.

The exterior field above uses the [nearfield](nearfield.md) point
dipole approximation, with unit incident electric amplitude. It is
a different discretization from cubewave. Refine before interpreting
fields. [Unresolved sign discrepancies](https://github.com/JunLin615/os-photonics/issues/1110)
preclude relying on small voxel torque differences.

operation 默认 compare。选 finite 仅求有限片，周期级次截止时仍可用。
选 build 只构建周期、完整立方体、点偶极三个模型，后两者按 owners
对应同一格点，空片返回 null。保留几何预算，求解限制由下游检查。
另存来源和辐照度。示例的外场用单位入射电场、点偶极近似，与完整
立方体离散不同。需另验收敛，勿用体素小力矩差值作符号结论。

## Spectra and multiple receivers / 光谱与多接收面

Run `python -I examples/patch_spectrum.py` after installation. The
synthetic two-layer array has one missing layer in one tile. At 532 nm
it absorbs about 0.241 pW, versus a 0.269 pW periodic reference. Forward
and backward scattered mode powers are about 4.21 and 3.31 aW. A 620 nm
request outside the 500–600 nm table fails independently. These are
coarse-grid samples. No interpolation between receiver readings is assumed.

Use strings in indices or background_n for keys in a materials object.
Values follow [materials](materials.md). Each referenced key is evaluated
once per request at wavelength_nm. Check indices_at_wavelength for the
evaluated [n,k] pairs. The host must be transparent. Exported models
contain the evaluated values only. Retain the original request for
material provenance and rebuild when changing wavelength.

Supply receivers as 1–16 [cubereceiver](cubereceiver.md) settings in
compare or finite. Omit device and irradiance_W_m2, which come from the
patch. These ideal scattered-light apertures reuse the same finite solve.
They are independent views and may overlap. Do not sum overlapping powers.
The phase convention is common to all receivers. Only the scattered field
enters each receiver apart from its optional local reference. mode_goal
requires a separate cubereceiver call. The top-level status covers the
patch. Check each receivers[i].status separately before using its outputs.

安装后运行上述脚本，可复算缺层的双层阵列。用 materials 字典给像素
或透明背景命名，每次请求按真空波长求值，输出 indices_at_wavelength。
导出模型只含本波长数值，换波长需从原请求重建。620 nm 超出材料表，
保留失败，后续请求继续。532 nm 有限吸收约 0.241 pW，周期参考
约 0.269 pW。仅为粗网格合成结果。

compare 与 finite 可带 1 至 16 个 receivers 设置，共用有限求解、
照明和相位原点。设备与辐照度由阵列提供。只收散射光，可另加本振。
各接收面独立，重叠视场不能直接相加。另查每个接收面的 status。
mode_goal 需单独调用 cubereceiver。

## Larger finite patches / 较大阵列

Select [voxeliter](voxeliter.md) explicitly with iterative. This changes
the approximation to radiation-corrected point dipoles. No automatic
fallback occurs. Supply interaction, max_cells, max_iterations, restart,
rtol, balance_rtol, pair_cache_bytes, polar_nodes, azimuth_nodes and
fields inside iterative as needed. Omit the cubewave controls and
receivers. Use fields=true for angular far_field samples. Up to 8192 tiles
are allowed. Occupied site budget defaults to 256 with maxima of 1024
for pairs or 8192 for fft, subject to FFT workspace limits. build returns
a voxeliter finite_model. The direct voxel_model is null above 64 sites.

```python
from os_photonics import solve
case = dict(task="array_patch", source="synthetic", pixel_nm=15,
            wavelength_nm=532, periods=[10,8], indices=[[[1.4,.02]]],
            missing=[[3,2]], irradiance_W_m2=1000, export_models=True,
            iterative=dict(interaction="fft"))
p = solve(case)["result"]
if p["status"] == "computed" and p["finite_model"]:
    optical = dict(source=case["source"], irradiance_W_m2=case["irradiance_W_m2"],
                   device=p["finite_model"], origin_m=[0,0,0],
                   axes_bench=[[1,0,0],[0,1,0],[0,0,1]])
    grid = dict(frame="bench", origin_m=[-75e-9,-60e-9,0],
                spacing_m=[15e-9]*3, shape=[10,8,1])
    out = solve(dict(task="volumegrid", optical=optical, grid=grid))["result"]
    print(p["finite"]["absorption_W"], out["status"], out.get("mapped_W"))
```

Here [volumegrid](volumegrid.md) solves the exported model again and
maps all absorption locally to heat. Verify coverage before using a grid.
The synthetic 79-site pair and FFT operators agree on about 0.1664 pW.
This checks implementation consistency. Inspect host_kd, max_internal_kd,
power balance and refinement independently. A solver failure without
moments returns finite_diagnostics and no finite power. A balance failure
keeps estimates with unresolved status. The periodic calculation still
uses the complete cell.

显式提供 iterative 才启用点偶极近似。迭代和角度参数写在此对象内，
不能合用完整立方体接收面。fields=true 可取远场。最多 8192 单元，
散射点预算默认 256，点对法上限 1024，FFT 上限 8192 并受工作区限制。
上述脚本导出后由 volumegrid 复算并按全部就地转热映射。79 点合成例
两种算法均得约 0.1664 pW，需另查格距、能量和映射覆盖。迭代失败
无场时只报诊断，功率未闭合时保留估计并标记 unresolved。

## Registration and repair / 配准与局部替换

Set shift_pixels=[dx,dy] in a layer to translate its material in both
models. Use overrides for changes confined to the finite patch. Each
entry selects at=[tile_x,tile_y,layer] and provides replacement indices
on the same grid, a shift_pixels added to the layer translation, or
both. The replacement covers that whole layer of that tile. Named
materials work here too. Each shift component must be within ±128 pixels
and an exact integer after multiplication by subdivision. No rounding,
wrapping or cropping occurs on the patch. Overlapping occupied cubes or
multiple edits to the same tile-layer, including missing, are errors.

```json
{"task":"array_patch","source":"synthetic repair","wavelength_nm":532,
 "pixel_nm":45,"periods":[2,1],"irradiance_W_m2":1000,
 "layers":[{"indices":[[1.5,1]],"shift_pixels":[1,0]}],
 "overrides":[{"at":[0,0,0],"indices":[[[1.4,0.04],1]],"shift_pixels":[-1,1]}]}
```

The repaired absorber is at [−67.5,45,22.5] nm. The phase origin,
footprint, edge flag, tile ownership and tile center coordinates refer
to the nominal rectangle even when occupied sites extend beyond it.
Use sites[].center_nm for actual coordinates. Keep the original request
to identify each change. The periodic comparison includes only the
common layer shifts.

每层 shift_pixels 平移两种模型的材料。overrides 仅修改有限片，
用 at 指定单元横纵号和层号，提供整层替换矩阵或附加平移量，
也可同时指定。各偏移分量在 ±128 像素内，乘 subdivision 后须为
整数。有限片不回绕、不裁切、不取整。拒绝重复编辑、与缺片冲突
或占用格重叠。相位原点、投影面积、单元归属和边界仍以标称矩形
为准，实际位置用 sites 中的 center_nm。上例替换后的吸收格位于
[−67.5,45,22.5] nm。

## Suspended above glass / 透明基底上方的悬空图案

```python
from os_photonics import solve
q = dict(task="array_patch", source="synthetic", pixel_nm=45,
         wavelength_nm=532, indices=[[[1.4,.04]]], periods=[1,1],
         irradiance_W_m2=1000, export_models=True,
         support=dict(n=1.5, gap_nm=60, collection=dict(na=1.4)))
p = solve(q)["result"]
if p["status"] == "computed":
    print(p["periodic"]["A"], p["finite"]["absorption_W"],
          p["finite"]["collection"]["status"])
```

Use support with transparent n (including material names, 1–4 times
the host) and nonnegative gap_nm between the nominal exit and half-space.
The periodic model appends a positive host gap when present and uses glass as substrate.
Its transmitted phase plane is interface_z_nm. At most 11 pattern layers
in compare leave one layer for the gap. For gap_nm=0 all 12 layers are available. The finite solve switches to [subvoxel](subvoxel.md),
with point dipoles and reflected interaction. Its height, lateral span
and feedback restrictions apply to the occupied sites. support.max_cells
defaults to 64 and allows up to 256. The tile limit is the larger of
64 and this budget.
Use support controls panels, azimuth_nodes, feedback_steps, feedback_rtol,
quadrature_rtol, rtol, max_iterations, restart and collection as needed.
No cubewave receivers or iterative options. The direct voxel_model
is null because it omits glass.

The patch still uses +z incidence. In finite_model, finite.illumination,
finite.jones and finite.collection use the subvoxel frame
(x′,y′,z′)=(x,−y,D−z), D=interface_z_nm. Its incident Jones vector in
transported x′,y′ includes the phase exp(i k D cos θ), with k in the host.
The same transformation takes moments between frames by reversing the
y and z components. finite.sites stays in the original patch frame.
work_W uses the incident plus specular background. Scattered powers
exclude the glass background. Inspect the collection status separately.
Empty patches have zero scattered power and omit the collection report.

设 support.n 为透明基底折射率，gap_nm 为末层与基底间的非负间隙。
正间隙时周期模型追加背景层，透射参考面移至界面。有限片采用 subvoxel
点偶极与界面反馈，support.max_cells 默认 64 格，最多 256 格，另受高度和横向跨度限制。零间隙时
周期模型可用满 12 层。出射收集用 support.collection，另查其状态。有限模型、
入射参数与收集使用上式坐标系，入射相位已按界面位置换算。sites
坐标仍属原阵列。work_W 含镜面背景场对散射体做功，散射不含背景。

## Common detector geometry / 同一接收面几何

In compare, periodic.apertures[i] uses the rectangle of receivers[i].
For each order direction u facing the plane, the hits entry gives
xy_m = D (u·X,u·Y)/(u·axis) with Y = axis × X. Opposite, parallel
or unrepresentable intersections have null xy_m and margin_m.
The smaller signed axis margin is nonnegative for accepted orders,
including the boundary. Check sensitivity near zero. This geometrical
test assumes a point origin and resolves no angular width of an order.

Periodic collected_W sums accepted power fractions times the nominal
projected incident footprint_W, before analyzer or reference.
specular_W includes accepted (0,0) orders and diffracted_W all other
accepted orders. Finite collected_W uses scattered light alone.
Even a completely empty patch gives forward periodic transmission
and zero finite scattering. No subtraction of these quantities estimates
edge loss. See `python -I examples/patch_spectrum.py` after installation.

比较模式中，periodic.apertures 和 receivers 按序使用同一矩形接收面。
hits 给出逐级交点与带符号边距，边界计入，背向、平行或交点超出数值
范围时为空。周期功率按标称投影面积给定，未加检偏或本振。specular_W
为收入的零级，diffracted_W 为收入的其余级。有限片只收散射光，
空片仍有周期透射而无有限散射。两者直接相减不能代表边缘损耗。

## Portable polarization response / 可移植偏振响应

From the checkout after installation, use a new output path.

```sh
python -I -m os_photonics --python-example cubepolar | python -I -m os_photonics.cubepolar > patch.json
echo '{"ensemble":[[1,[0.6,0],[0,0.8]]]}' | python -I -S os_photonics/cubepolar.py patch.json
python -I tests/patch_polar.py
```

In Python use `os_photonics.cubepolar.build(request=case)` on a default
cubewave array_patch with exactly one receiver. Omit jones, operation,
iterative, support and reference phase uncertainty. The builder uses
only the finite geometry. It probes p,s inputs, checks a held-out complex
polarization and retains the original patch, including its source and recipe.
Store it privately if needed. For archives use a request with
utility="cubepolar" and arguments={"request": case}.

Transfer the JSON and cubepolar.py alone for standard-library replay.
Use only computed packets. Input ensemble rows are probability and
two unit-Jones components as [real,imag] in incident p,s order.
For incomplete polarization information see the
[coherency and aperture queries](cubereceiver.md). Rebuild for changed
wavelength, direction, receiver, irradiance or geometry. The holdout tests
polarization reduction at the same discretization. Check spatial error
separately.

默认完整立方体阵列只设一个接收面，省略入射 jones、operation、
iterative、support 及参考相位不确定度。构建时只求有限片，保留原
请求与配方。标准库单文件可离线读取 computed 响应。每行按概率、
入射 p 和 s 复分量输入。独立留出只查同一离散下的偏振降阶，另验
网格误差。波长、角度、接收面、辐照度或结构变化均需重建。

## Portable glass-side spectrum / 便携基底光谱

```python
import json
from os_photonics.cubepolar import build, read_spectrum
case = dict(task="array_patch", source="synthetic doublet", pixel_nm=30, periods=[2,1],
            indices=[["film"]], irradiance_W_m2=1000, angle_deg=17, azimuth_deg=26,
            materials=dict(film=dict(source="synthetic", samples=[[500,1.5,.03],[600,1.4,.04]])),
            support=dict(n=1.5, gap_nm=60, collection=dict(na=1.3, analyzer=[0,1,0],
                receive=dict(source="synthetic", irradiance_W_m2=1000,
                             reference_sqrt_W=[1e-8,2e-9], phase_rad=[0,1]))))
packet = build(case, wavelengths_nm=[532,620,600])
print(packet["valid_wavelengths_nm"])
print(read_spectrum(packet, 532, 17, 26, [[1,[.6,0],[0,.8]]]))
with open("glass.json","x") as out:
    json.dump(packet, out, allow_nan=False)
```

```sh
echo '{"wavelength_nm":532,"angle_deg":17,"azimuth_deg":26,"ensemble":[[1,[0.6,0],[0,0.8]]]}' | python -I -S os_photonics/cubepolar.py glass.json
python -I tests/support_spectrum.py
```

For utility cubepolar supply request and wavelengths_nm as arguments.
Omit fixed wavelength_nm, jones, operation and collection.stokes. Use
support.collection.receive in the rotated frame above. Input p,s phases
refer to the patch origin. Each wavelength has its own dispersive solve,
four polarization probes and a fifth holdout. Check rows for failures,
holdout errors and solver, aperture and port diagnostics. The valid domain
is discrete. No interpolation or angular extrapolation. Rebuild for any
change in geometry, reference, illumination power or materials.

The synthetic model covers 532 and 600 nm with signal powers
5.77811e-16 and 2.65687e-16 W. The 620 nm material error remains in the
partial table. An unsampled 570 nm gives outside_domain. Only signal_W
in the matched mode interferes with the reference in frames. The rest
of selected_W is excluded from both ports. Each spectral query is a
separate exposure. Grid and point-dipole bias remain unchecked.

归档工具 cubepolar 的参数为 request 和 wavelengths_nm。省略固定波长、
jones、operation 与 collection.stokes。接收端用上述旋转坐标，入射 p,s
相位在片首原点定义。每个波长按色散独立求解，四个偏振探针加一个留出，
rows 保留误差和源、收集、端口诊断。只在原角度及有效离散波长读取。
改变结构、参考、辐照度或材料须重算。合成例 532 与 600 nm 可用，620 nm
材料越界保留错误，570 nm 未采样返回域外。两端口只接收模式匹配部分，
各波长独立曝光。未验证格距及点偶极近似误差。

## Direct contact / 直接贴合

Set support.gap_nm=0. For a synthetic check use the suspended example
above with pixel_nm=30, operation="finite", support={"n":1.5,"gap_nm":0,
"panels":6,"feedback_steps":24}. Keep the physical cube fixed.

| subdivision | absorption_W | scattering_W |
| --- | --- | --- |
| 1 | 1.42708e-14 | 3.44571e-16 |
| 2 | 1.47756e-14 | 3.45515e-16 |
| 3 | 1.50596e-14 | 3.48813e-16 |

The periodic model ends directly on glass. The finite model indexes
z′ from the last nominal row, with the nearest possible center half
a pitch above glass. Missing cells remain empty. The reflected Green
tensor is finite at these points. It samples the center and omits
variation within each voxel, which can be large near the interface.
No interfacial film, chemical modification or penetration is modeled.
A computed status does not establish mesh convergence. Check the
[height and lateral limits](subvoxel.md) at each subdivision.

设 support.gap_nm=0，周期模型末层直接接基底。有限模型从标称末排起算
z′ 格号，最近格心在半个格距处，缺片仍为空。反射格林张量在格心有限，
点采样忽略贴面体素内可能很大的场变化。无界面膜、化学改性或嵌入。
上表按悬空例改为 30 nm 立方体，固定尺寸加密，吸收仍在变化。每阶另查
高度、横跨限制和网格收敛性。

For the glass-side spectrum example changing only gap_nm to zero leaves
600 nm unresolved at the default feedback tolerance. With
support.feedback_rtol=1e-11 both modeled wavelengths pass the same
polarization holdout. The 620 nm gap in material data remains.
上方光谱例仅把间隙改零，默认反馈容差下 600 nm 留出未过。
设 support.feedback_rtol=1e-11 后两点均通过原判据，620 nm 仍缺材料数据。

## Angular scan with coverage / 角度扫描与覆盖

```python
from os_photonics.cubepolar import build, read_beam
device = {k:v for k,v in case.items() if k not in ("angle_deg","azimuth_deg")}
beam = build(device, wavelengths_nm=[532,600], incidence_deg=[[17,26],[-18,45]])
query = dict(angle_deg=17, azimuth_deg=26, ensemble=[[1,[.6,0],[0,.8]]])
rays = [dict(query, weight=.3, wavelength_nm=532),
        dict(query, weight=.5, angle_deg=-18, azimuth_deg=45, wavelength_nm=600),
        dict(query, weight=.2, angle_deg=-19, wavelength_nm=600)]
print(read_beam(beam, rays))
```

Use case from the portable glass-side example with gap_nm=60.
Build the Cartesian product of wavelengths and [angle_deg,azimuth_deg]
pairs. For standalone replay pass {"rays": rays} in JSON. Each weight
is a fraction of exposure time at fixed irradiance with the same
reference settings. Polarization is in the local incident p,s basis.
Powers and balanced differences add across exposures. No coherent
sum of fields across directions or wavelengths. The −19° direction
is absent. covered_contribution uses the original 0.3 and 0.5
weights and is omitted if nothing is covered.

沿用间隙 60 nm 的便携光谱例，建立各波长与角度对的组合。
独立回读传入含 rays 的 JSON 对象。weight 为固定辐照度和参考设置下
的曝光时间占比，偏振采用各自入射 p,s 基。跨方向和波长累加功率与
差分读数，不能解释为相干照明。−19° 未覆盖，已覆盖贡献保留原权重
0.3 和 0.5，全部缺失时省略该项。

For volume and surface transfer of finite absorption see
[patch to bench](voxelheat.md#patch-to-bench--有限阵列到仪器台架).
有限片吸收的体热源与表面投影见上述接口。

### Offline energy balance / 离线功率闭合

Read ledger on each computed spectral query and inside
covered_contribution for a scan. work_W is the work by the incident
and reflected background. Subtract scattering_W into both half spaces
and absorption_W summed from layer_W to obtain balance_error_W.
The receiver collects part of the scattering. Never subtract that
power again. In the preceding scan, the covered exposures contribute
3.1227468e−14 W of absorption with a signed residual of −2.0841e−23 W.

Check ledger.status separately. Packet rows store holdout_error_W
in work, scattering, then nominal layer order. The bound on absolute
holdout differences is 1e−9 times the larger basis work. The minimum
eigenvalue of each form must exceed or equal −1e−10 times this scale.
The probe balances are independent diagnostics. No layer-relative
accuracy is implied. Older packets retain the receiver and report
an unavailable ledger. No ledger is aggregated if any covered
positive-weight exposure lacks a computed balance.

各有效光谱查询和扫描 covered_contribution 内均可读取 ledger。
背景场做功减上下半空间总散射与逐层吸收之和为闭合残差。接收功率
已含在总散射中。单独检查 ledger.status。留出误差按做功、散射、
标称层序排列，以两基态较大做功为尺度，绝对差限为其十亿分之一，
各矩阵最小特征值不得低于该尺度的 −1e−10。另保留探针闭合差，
不保证各弱吸收层的相对精度。旧档案仍可读取接收机，功率账缺失时
标为 unavailable。已覆盖的正权曝光中若有功率账未通过，则不汇总。

## Common glass-side pupil / 基底共用孔径

```python
from os_photonics import solve
sample = dict(task="array_patch", source="synthetic", wavelength_nm=532,
              pixel_nm=30, indices=[[[1.4,.04]]], periods=[1,1], irradiance_W_m2=1000,
              angle_deg=30, azimuth_deg=40, support=dict(n=1.5,gap_nm=0,
              collection=dict(na=1.3,span_deg=50,azimuth_deg=-40,analyzer=[1,0,0])))
r = solve(sample)["result"]
print(r["periodic"]["collection"])
if r["finite"]["collection"]["status"] == "computed":
    print(r["finite"]["collection"]["selected_nm2"]*1e-18*sample["irradiance_W_m2"])
```

In compare, support.collection also gates discrete periodic orders on
the requested side. Each hit uses substrate coordinates (x,−y,D−z),
radial_na = exit index times transverse direction norm and signed
margins to both aperture edges. Boundaries are included. An axial order
belongs to every closed sector with inner_na zero. Avoid counting it
twice when combining sectors. The power-normalized Jones vector rotates
with the ray to the nearest normal before applying the same analyzer as
subvoxel. selected_W sums accepted analyzed powers. collected_W,
specular_W, diffracted_W and supercritical_W precede the analyzer.
Supercritical orders exceed host NA. The periodic calculation includes
background orders and excludes the finite receiver reference and mode
overlap. The finite signal excludes background. Their difference cannot
isolate edge scattering.

比较模式用 support.collection 同时筛选所选侧的周期级次。逐级用基底
坐标系，出射折射率乘方向横向模长给出 NA，保留径向和方位边距。
边界计入，中心级属于所有内径为零的闭扇区，合并时勿重复计数。
功率归一偏振随出射方向转到同侧法线，再用与 subvoxel 相同的检偏器。
selected_W 合计入孔检偏功率，其余功率在检偏前。超临界级次 NA
超过背景折射率。周期模型含背景级次，不计模式重叠或参考光，有限
模型只算散射，两者之差不能直接代表边缘散射。

### Several glass-side objectives / 多个基底接收孔径

Starting from the preceding sample, replace the single aperture.

```python
sample["support"].pop("collection")
sample["support"]["collections"] = [
    dict(side="upper",na=1), dict(na=1), dict(inner_na=1,na=1.5)]
r = solve(sample)["result"]
for p,f in zip(r["periodic"]["collections"],r["finite"]["collections"]):
    print(p["collected_W"], f["status"], f["collected_nm2"])
```

One solve provides upper, ordinary and supercritical collection.
Use up to 16 [subvoxel](subvoxel.md) apertures, each with independent
optional analyzer and receive settings. For cubepolar export provide receive
on each channel. Empty finite patches omit the finite collections.
Check for shared boundaries before summing discrete periodic orders.

上例一次求解上侧、普通透射和超临界收集，最多 16 个独立孔径，可各自设置
检偏器和接收端。cubepolar 导出时逐个设置 receive。有限片为空时省略
有限收集结果。周期离散级次求和前须检查是否重复包含边界。

### Portable receiver bank / 多接收机便携模型

Use the portable glass-side spectrum case with gap_nm=60.

```python
from os_photonics.cubepolar import build, read_bank
lower = case["support"].pop("collection")
upper = dict(lower,side="upper",na=.8,analyzer=[1,0,0])
case["support"].update(collections=[lower,upper],feedback_rtol=1e-11)
bank = build(case, wavelengths_nm=[532,600])
print(read_bank(bank, wavelength_nm=532, angle_deg=17, azimuth_deg=26,
                ensemble=[[1,[.6,0],[0,.8]]]))
```

Each objective requires its own receive specification. Pass the same
single-spectrum query to the isolated reader. For incidence_deg scans
omit the fixed angles and use read_bank(bank, rays=rays). Each channels
entry is an independently readable packet in request order. When a
wavelength fails the joint solve, the builder retries each receiver
separately to preserve valid channels. Check individual statuses and
coverage. The energy ledger is shared physical power. Never sum it
across objectives. See tests/patch_bank.py for a mixed-validity example.

逐个孔径设置 receive。独立读取脚本沿用单光谱查询。多角扫描去掉固定角度，
传入 rays。channels 按原顺序保存可独立读取的模型。联合求解遇到参数越界
时在该波长分开重算，保留有效接收机。逐项检查状态与覆盖。各端口的物理
总功率账对应同一器件，不能跨端口累加。

## Focus through the substrate / 从基底聚焦入射

```python
from os_photonics import solve
pupil = dict(source="synthetic", power_W=.001, na=1.4, inner_na=.8, origin_xy_nm=[9,15])
port = dict(source="synthetic", reference_sqrt_W=[1e-4,0], phase_rad=[0,1])
objective = dict(na=1.4, inner_na=.8, analyzer=[1,0,0], receive=port)
device = dict(task="array_patch", source="synthetic", operation="finite",
              wavelength_nm=532, periods=[2,1], indices=[[[1.4,.04]]], pixel_nm=30,
              support=dict(n=1.5,gap_nm=0,feedback_rtol=1e-11,glass_pupil=pupil,
                           polarization="y",collection=objective))
r = solve(device)["result"]
if r["status"] == "computed":
    print(r["finite"]["absorption_W"],r["finite"]["beam"]["receive"])
```

Use an occupied finite patch. Omit plane-wave angles, jones and
irradiance. The [focused illumination](subvoxel.md) travels from
glass toward decreasing patch z. The pupil origin and polarization
use x′=x and y′=−y at the interface. Default polarization is x′.
The incident reference scale P/(λvac/n_glass)² converts normalized
areas to watts. No projected plane-wave footprint or periodic
comparison exists. Inspect finite.beam for coherent total powers,
including the interface background, and finite.collection for
scattered light. Check port status separately. Multiple objectives
use support.collections. Pass device directly to voxelheat to export
absorption in the original patch coordinates. See below for portable replay.

有限片必须非空。省略平面波角度、jones 与辐照度。光从玻璃沿原片
负 z 方向入射。焦点与偏振用界面坐标 x′=x、y′=−y，默认偏振 x′。
面积按上述参考尺度换算为瓦，无平面波投影面积及周期比较。
finite.beam 含背景相干总功率，finite.collection 仅给散射，端口
状态另查。多路接收用 support.collections。直接把 device 交给
voxelheat 可按原片坐标导出吸收。便携读出见下。

### Focused spectral replay / 聚焦多谱线复算

Starting with the device above / 沿用上例的 device

```python
from os_photonics.cubepolar import build, read_focus
case = {k:v for k,v in device.items() if k not in ("wavelength_nm","operation")}
case["support"] = {k:v for k,v in device["support"].items() if k != "polarization"}
packet = build(case, wavelengths_nm=[532,550])
exposures = [dict(weight=p,wavelength_nm=w,ensemble=[[1,[.6,0],[0,.8]]])
             for p,w in [(.3,532),(.5,550),(.2,561)]]
result = read_focus(packet, exposures)
print(result["flux"], result["channels"][0])
```

The isolated cubepolar.py reader accepts {"exposures":[...]} on stdin.
Use unit Jones draws in the transported x′,y′ basis. Each objective retains
one setup across wavelengths. Draws and dwells
mix incoherently. Only within each draw do the empty interface,
scattered mode and phase-stepped reference interfere. signal_W includes
the interface, scattered_collected_W excludes it. Check flux and each
channel's coverage separately. Missing contributions stay unknown.
Use collection, collections with receive, or neither for flux alone.
Each line stores four probes' reduced forms, fifth-draw discrepancies
and solver diagnostics. These check polarization reuse within the
same discretization. Repeat with finer cells before inferring accuracy.

独立脚本从标准输入读 exposures。每个波长沿用各路的接收设置，偏振取输运后的 x′、y′ 单位 Jones 向量。空界面、散射模与
参考仅在同一偏振样本内相干，样本间、曝光间按功率混合。signal_W
含空界面，scattered_collected_W 仅算散射。逐项检查总通量及各路覆盖，
缺测不重新归一。可不设接收机，若设置则每路需给 receive。四组偏振
生成模型，第五组检查复用偏差，不能代替网格加密。

For site absorption and bench transfer inspect result["device"] and
[voxelheat](voxelheat.md). The local holdout reports the sum of absolute
site errors in W. See device.status before using the covered subtotal.

逐体元吸收和台架映射见 result["device"] 与 [voxelheat](voxelheat.md)。
局部留出报告各位置绝对误差之和，单位瓦。检查状态后再使用已覆盖小计。

### Variable source power / 曝光功率

```python
variable = [dict(exposures[0],weight=.25,power_W=.004),
            dict(exposures[1],weight=.5,power_W=0),
            dict(exposures[2],weight=.25,power_W=.002)]
print(read_focus(packet,variable)["flux"])
```

Each exposure may override glass_pupil.power_W with nonnegative incident
watts. Under linear response, empty and scattered fields scale with the
square root of power. Reference fields stay fixed, even for a dark dwell.
For both flux and individual channels compare dwell fractions with
covered_input_W and missing_input_W. This example covers 75% of the
time and 1 mW of the 1.5 mW time-averaged incident power. No interpolation
or nonlinear material response is implied.

每次曝光可给非负入射功率，默认使用建表值。空界面场和散射场按功率平方根
缩放，参考臂在暗曝光时仍保留。总通量与各接收机分列曝光覆盖和入射功率
覆盖。上例覆盖 75% 时间，平均入射 1.5 mW 中覆盖 1 mW。
限线性响应，不进行波长插值。

### Return a bench temperature / 台架温度回传

With the focused spectral packet above and prescribed temperatures,
run the following after installing OS Photonics. See
[volumegrid](volumegrid.md) for the bench grid and optional rotate flag.

```python
from os_photonics.cubepolar import return_focus
optical = dict(source="synthetic",origin_m=[0,0,0],axes_bench=[[0,1,0],[-1,0,0],[0,0,1]])
grid = dict(frame="bench",shape=[1,2,2],origin_m=[-15e-9,-30e-9,0],
            spacing_m=[30e-9,30e-9,15e-9])
args = dict(packet=packet,exposures=[dict(exposures[0],weight=1)],optical=optical,
            grid=grid,temperature_K=[300,304,302,310],source="synthetic",
            reference_K=300,valid_K=[290,320],slopes_per_K=[[.001,.002]])
returned = return_focus(**args)
if returned["status"] == "mapped":
    hot = build(returned["request"],wavelengths_nm=[532,550])
    print(returned["pairing_error_W_K"],hot["rows"][0]["thermal_sites"])
```

The installed cubepolar CLI also accepts {"return_focus": args}.
Supply cell kelvin, x fastest, registered to exactly this grid. Overlap
fractions return each cube's mean and standard deviation. The power
pairing compares sums of heat watts times temperature rise before
and after mapping. Only means in valid_K produce an updated request.
The update adds [dn/dK,dk/dK] times the temperature increment to each
cold dispersive index, with one slope pair per layer. The heated sites
must stay passive and occupied at each rebuilt wavelength. Read line
status again. Reapplying a temperature field replaces the previous
field. Geometry, support, host and slopes remain fixed. No thermal
equilibrium or expansion follows from a prescribed field.

给定相同台架网格的绝对温度，x 方向变化最快。按体积交叠回传每个光学
立方体的均温与标准差，用转热瓦数乘相对参考温升核对离散配对。
覆盖不全或均温越界不提供更新请求。每层一对折射率、消光系数温度
斜率，在各波长的冷态色散值上加一次修正。热态必须保留无源性和原有
占用格，重建时逐波长查状态。几何、基底和背景不变，未求自热平衡。
运行 python -I tests/focus_temperature.py 核对手工构造的热态器件。

### Steady focused self-heating / 聚焦稳态自热

Install OS Physics alongside OS Photonics. Run
`python -I examples/focus_feedback.py` with OS Physics commit
75c4726aafc966117f1e15f44cba35accc5d8328. The example checks one
uniform thermal cell with a single cold face, giving a center rise of
P/(2 k L) for heat P, conductivity k and edge L. This synthetic check
validates the discrete coupling, not the continuous temperature field.

Use the return_focus arguments above, remove temperature_K and start
with a cold packet. Supply grid.faces and grid.k_W_mK.

```python
from os_photonics.cubepolar import steady_focus
args.pop("temperature_K")
args["grid"] = dict(grid,k_W_mK=1,faces={"z-":dict(temperature_K=300)})
result = steady_focus(**args,max_steps=10,tolerance_K=1e-6,
                      power_tolerance_W=1e-13,relaxation=.8)
print(result["status"],result["history"])
```

The installed cubepolar CLI accepts {"steady_focus": args} with the
iteration controls included. Use time-averaged generation for a thermal
response slow compared with the exposure cycle. Rebuild the optical
table each step. Test the undamped temperature residual and external
power imbalance independently. The last packet and reading correspond
to the last optical solve and can lag the thermal return by the residual.
Receiver validity remains per channel. A converged thermal iteration
alone says nothing about optical sampling, uniqueness or stability.

安装上述 Physics 版本后运行合成例。均匀单格仅底面定温，中心温升按
半格热阻核对。限热响应慢于曝光周期的时间平均发热，迭代逐次重建光学表。
从冷态开始，单独检查松弛前温差与环境功率差。末次光学读出和热回传
仍相差所报残差，逐路接收状态另查。收敛不能证明光学精度、唯一性或稳定性。

### Chromatic registration / 逐波长配准

Use focus_lines instead of wavelengths_nm to supply a separate pupil
and ordered receiver slots at each wavelength. Starting from the
focused spectral replay case above, use the same device geometry.

```python
common = dict(case,support={k:v for k,v in case["support"].items()
                            if k not in ("collection","glass_pupil")})
lines = [dict(wavelength_nm=532,glass_pupil=pupil,objectives=[objective]),
         dict(wavelength_nm=550,glass_pupil=dict(pupil,origin_xy_nm=[20,3]),
              objectives=[None])]
table = build(common,focus_lines=lines)
print(read_focus(table,[dict(exposures[0],weight=.5),exposures[1]]))
```

Use null for an absent receiver and [] on every line for flux only.
Each slot may vary NA, analyzer, phase origin and reference amplitude.
Matching phase schedules give summed frames. When schedules differ
within a receiver, frame_groups retains one dwell-weighted sum per
exact sequence and its contributing weight, without renormalization.
Optionally override receiver phase steps during offline replay by adding
`phase_program={"source":"synthetic","steps_rad":[[0,1,1],None]}`
to a two-channel exposure. Use null to retain the saved steps for a
channel. Repeated phases keep separate step numbers. A missing receiver
stays missing. Holdout checks use the exposure's actual program.
Unlisted wavelengths need explicit power_W for the missing
input tally. steady_focus retains all line settings. After return_focus,
use build(returned["request"],focus_lines=returned["focus_lines"]).

保留各谱线共用的器件几何，按波长逐条指定入射瞳和接收机。缺失接收机
留空位，无接收机则各行均用空数组。每路允许孔径、检偏、相位原点和
参考复幅和相移采样变化。离线曝光可用 phase_program 指定逐通道参考
相移序列，空值保留原设置。相同序列逐帧加权，不同序列分列 frame_groups，
不重归一化，重复相移保留步号。表外谱线须显式给功率以统计未覆盖输入。
稳态反馈保留逐线设置。详见 tests/chromatic_focus.py。

### Independent detector holdout / 双端口独立留出

```python
from os_photonics.cubepolar import check_focus
shots = dict(green=dict(wavelength_nm=532,ensemble=[[1,[.6,0],[0,.8]]]))
holdout = dict(kind="synthetic",source="illustrative saturated reading",rows=[
    dict(exposure="green",wavelength_nm=532,channel=0,step=0,phase_rad=0,
         plus_W=[1e-6,None],minus_W=[0,2e-5])])
print(check_focus(packet,shots,holdout))
```

Pass {"exposures": shots, "holdout": holdout} to the isolated reader.
Each named shot specifies one independent dwell, without a weight.
Use externally calibrated power intervals at the two detector outputs
in W. Provide kind synthetic or measured and the data source. Use
zero-based receiver and step numbers and exact phase in radians.
A null upper endpoint means a lower limit from saturation. If either
prediction falls outside its interval, the result is inconsistent.
Missing steps, unavailable channels and compatible censored readings
alone cannot confirm consistency. Measurements without a prediction
remain in unmatched. The caller ensures independent acquisition,
registration and calibration. No fitting or uncertainty propagation
from the forward model is performed.

独立脚本按预声明的曝光、端口、相移序号与弧度值核对两臂标定后瓦数
区间。曝光无需权重，序号从零开始。上界空值表示饱和下限。任一臂
越界即不一致。缺测、缺预测或只满足饱和下限仍未决。无预测的观测
保留在 unmatched。采集独立性、配准与标定由调用者保证，未拟合或传播
正向模型的不确定度。详见 tests/focus_holdout.py。

### Complex far fields on demand / 按需读取复远场

Set export_models=True on the focused case before building. Use the
isolated cubepolar.py reader with the same keyword arguments.

```python
from os_photonics.cubepolar import focus_far
table = build(dict(case,export_models=True),wavelengths_nm=[532])
query = dict(wavelength_nm=532,jones=[[.6,0],[0,.8]],directions=[
    dict(side="upper",na=.9,azimuth_deg=10),
    dict(side="substrate",na=1.25,azimuth_deg=30)])
print(focus_far(table,**query))
```

Store two dipole vectors per occupied cell in substrate axes. The reader
reports the maximum component discrepancy from a fifth polarization in
normalized nm³. For one unit Jones state and optional power_W, empty,
scattered and total are complex pairs along transported x′,y′ in √(W/sr).
Use the same outgoing spherical phase as the coherent receiver at
interface origin (0,0,0) in substrate coordinates. NA is exit index
times sine from the local outgoing normal. Azimuth runs from x′ to y′.
Exclude grazing. Include both pupil edges in point evaluations.
The glass side includes supercritical radiation. No new optical solve
or direction interpolation is involved. Integrating over solid angle
requires caller-controlled quadrature. See tests/focus_far.py for
an independent comparison with both hemisphere fluxes and cross terms.

建表时显式开启 export_models，按占用格保存两组基底坐标偶极矩。
第五组偏振给出最大分量复用偏差。复振幅按输运 x′、y′ 分量输出，
单位为瓦每球面度的平方根，沿用界面原点的相干接收球面波相位。
出射 NA 从本侧法线计算，方位角由 x′ 向 y′ 增加。排除掠射，
点采样包含入射瞳两边界。基底侧允许超临界辐射。积分需自行选取角度求积。

### Complex pupil apodization / 非均匀复入瞳

For subvoxel or array_patch set glass_pupil.profile_na to knots such as
`[[0.8,0,1],[1,1,0],[1.4,2,-1]]` for the annulus above. Supply 2–32
ascending [NA, real, imaginary] triples including both rims. The common
Jones amplitude multiplier is linear in glass cos θ between successive
knots. Its RMS over the incident solid angle is divided out, preserving
the declared power_W **after** shaping. Set optional integer vortex to
multiply by exp(i vortex φ) about +z′ from +x′ toward +y′. Resolve the
phase with azimuth > 2|vortex| and check refinement. Supercritical
fraction now weights incident power. Both inputs default to unity
amplitude and zero phase. Use tests/focus_far.py to compare integrated
background plus scattering and interference, and reverse the phase
against a fixed coherent reference. The uniform-mode reciprocity check
in subvoxel applies to the default illumination.

玻璃侧环带在内外沿及中间各节点给出 NA、实部、虚部，按玻璃内极角
余弦分段线性插值。用立体角均方根归一，功率指调制后入瞳瓦数。
整数 vortex 给出绕正 z′ 轴的相位绕数，超临界比例按功率加权。
仅支持共同复振幅，未包含随角变化的偏振图或真实物镜标定。

### Host near field / 基底附近复近场

Set support.near_nm to e.g. `[[12,3,6],[0,0,0]]` for a focused patch
with adequate clearance. Supply 1–256 points in interface coordinates
[x,−y,interface_z_nm−z] nm, on the host side including its limit at
zero and strictly outside all occupied closed cubes. Existing subvoxel
height and lateral span restrictions apply per reflected pair. Read
finite.near or use cubepolar.build then
`cubepolar.focus_near(packet,532,[[.6,0],[0,.8]])`.
The isolated reader takes wavelength_nm and jones. Check near.status
separately from power. Each electric phasor (exp(−iωt), pupil origin)
has three complex components in the same rotated frame, normalized to
a host plane wave at reference_W_m2. Multiply by
√(2 Z₀ reference_W_m2 / background_n) for peak V/m. The empty-interface
drive plus the direct and substrate-reflected dipole fields gives total.
green_change accumulates reflected dyadic refinement diagnostics.
Inspect nearest_nm and refine the grid, especially near a cube.
Run tests/focus_near.py for matched-index dipole checks and Jones replay.

给出界面坐标系中的外部点，包含从上方趋近界面的极限。电场用同一旋转基，
按参考辐照度对应的背景平面波幅值归一。保存后可按波长和偏振重读。
分别核对空界面、直接、反射、合成复场及积分状态。玻璃内部场见下文，
不能由局部电场模方直接推断净功率。近格点仍须另做网格检验。

### Site-specific optical tables / 逐点温变光学常数

Set thermal_tables=True on the focused array_patch request before
building the cold packet. Assign each distinct coating a named
[temperature model](materials.md) with temperature_K equal to
reference_K. For return_focus or steady_focus, use [0,0] slopes for
each layer containing these models. At each occupied site rebuild,
evaluate its two bracketing spectra at the vacuum wavelength and
interpolate in kelvin. Inspect thermal_sites for material name, source,
kind, bracket and weight. Missing table coverage blocks that line.
Other materials retain layer slopes. Background and support stay
fixed. With thermal_tables omitted, all sites retain the old slope
behavior. See tests/focus_temperature.py for synthetic spectra with
coincident cold indices and distinct hot losses.

冷态建表前设置 thermal_tables=True，材料名称关联温变模型，冷态温度
须等于参考温度，该层斜率设为零。热态按各格点温度重新查询光谱并
保留插值依据，不外推。未开启时沿用原有分层斜率。合成数据仅核对
读回过程，真实温变材料谱与有效范围需外部提供。

### Displaced dipoles / 位移回读

For one-way structural feedback add displacement_m to return_focus,
one [dx,dy,dz] in bench metres per thermal cell, same order and
registration as temperature_K. Use a common source identifying both.
The same volume weights average each component, then project onto
patch axes. Build the returned request to recompute both the drive
and the interactions at the displaced centers. The glass plane,
pupil, receiver and near probes remain fixed. Read optical_center_nm
and center_nm separately. The latter retains the reference lattice
for voxelheat and material registration. Displacements are absolute
from this reference. They replace any prior displacement field.
Omitting displacement_m preserves existing offsets.

仅平移各体元，保持体积、方向与材料编号。位移与温度共用台架网格，
按原位置交叠体积平均；不支持体元重叠、穿入基底、连续应变或基底弯曲。
热源仍回传至参考构型。tests/focus_temperature.py 将合成位移的两颗
偶极与改变间隙、移除中间单元的独立静态布局比较。未求结构平衡。

### Glass near field / 玻璃内部复近场

Use negative z′ in support.near_nm for probes inside the glass, e.g.
`[[7,4,0],[7,4,-0.01],[0,0,-60]]`. Zero retains the upper limit.
Use the **same host** electric reference on both sides. At the glass
probes empty = incident + returning (bare interface), and
total = empty + transmitted. The latter scattered amplitude sums three
Weyl integrals, grouped by transverse wavenumber divided by the host
wavenumber k. The ordinary sector lies below one, supercritical runs
from one to m = glass index / host index, and evanescent lies above m.
Only the last decays on the glass side. These are complex fields,
not power fractions. Check beam separately for total watts.

For host longitudinal cosine w and glass vertical wave number kv,
the transmitted p dyad has factors (v eᵣ + q e_z)(w eᵣ + q e_z)
times (1 + rₚ)/m², where q is normalized transverse wavenumber.
Propagate each plane wave through both positive distances. Keep
k times source height ≥0.005, combined depth ≤24/k and horizontal
distance ≤min(6/k,4 source heights). Check near.status. Glass
green_change compares coarse and refined fields per source and
sector, normalized by 1 plus the refined norm. This diagnostic
excludes the finite tail and dipole model error.

负 z′ 的探针在玻璃内部，零仍取上方极限。两侧采用相同的背景电场标度。
空界面场含入射和反射，偶极透射散射场分普通、超临界及双侧倏逝三部分。
各项保留复相位，求功率另查 beam。tests/focus_glass.py 在非均匀涡旋
光瞳下检验界面切向电场和法向电位移连续，并在折射率匹配时与解析偶极场
比较。仅支持无损、半无限、各向同性玻璃。

### Immersed plates and coatings / 浸没平板及膜系

In a focused patch set `support.n=1.5` and
`support.support_layers=[dict(n=1.25,thickness_nm=110),dict(n=1.45,thickness_nm=40)]`.
Order runs from the patch-facing plane z′=0 to the pupil-facing plane
z′=−150 nm. The incident pupil and lower outgoing waves reference the
rear face, upper waves the front face. Supply real positive indices or
named transparent materials. Use a pupil medium denser than the host
and at least as dense as every layer. For guiding layers above the pupil index use [guided stacks](stack_modes.md) to
include guided power outside the two exterior hemispheres.
External probes may lie at z′≥0 or z′≤−150 nm in this example.

At every transverse frequency the solver transfers tangential fields,
scaling out evanescent growth. Coherent front and rear reflections enter
the dipole interaction, empty field, both hemispheres, collected signals
and saved radiation. Check pupil and Green quadratures for thick plates
or sharp resonances. No layer absorption, roughness or incoherent paths.
Run `python -I tests/focus_stack.py` for a synthetic 1 mW input, gap
translation and balanced detection, and `python -I tests/focus_far.py`
for separate Simpson integrations over both exterior hemispheres.

聚焦阵列按前表面到入瞳侧背面的顺序给出透明平行层。上例前表面为零，
背面为 −150 nm，入瞳与下半球相位参考背面。上下外部均可读场，层内
探针见下文。每一角谱分量的相干多次反射参与偶极反馈、空场、远场和
相干接收。浸没时入瞳折射率高于背景且不低于任何一层。存在更高折射率导波层时另计
受限导模。厚板需另查采样，未计吸收、粗糙和非相干返回。上列均为合成验证。

### Plate response / 基底热形变和光弹回读

For initially isotropic finite layers, pass one `support_response` entry
per layer to cubepolar.return_focus or steady_focus. See
`python -I tests/focus_support.py` for a synthetic return and a prescribed
thermal solver. For example, `dict(cells=[[1,1]],dn_per_K=.001,
strain=[0,.002],p11=.1,p12=.3)` takes the entire mean temperature
from flat thermal cell 1. Supply positive [cell,weight] pairs summing to
one under the same source and grid registration. Verify the footprint
and depth averaging independently. The transparent plate contributes
no heat. Include plate means in the unrelaxed convergence check.

Supply imposed small strains [x,z] (x equal in-plane normals, z axial)
or replace strain with expansion_per_K for free isotropic expansion.
From the cold spectral index use B=1/(n+dn_per_K ΔT)², then inverse
squared indices B+(p11+p12)x+p12 z transverse and B+p11 z+2 p12 x
axial. Use fixed-strain thermal slopes to avoid double counting.
Thickness scales by 1+z with the front fixed and the pupil following
the rear. Read support_field and the solved line's support_layers.
For fixed uniaxial layers specify n and numeric n_z directly instead.
The TM normal wave number divided by k₀ is n√(1−NA²/n_z²).

逐层给热网格扁平编号与归一权重，配准和均温假设由调用者提供。strain
给定等双轴面内应变及轴向应变，也可用自由热膨胀系数。固定应变下的温变
折射率与无量纲光弹系数分开，前面不动，入瞳跟随后表面。稳态残差含各层
均温。无剪切、弯曲和约束求解。示例用合成温度回读，对照独立斜入射
Berreman 求解器的两偏振复反射，包含全反射工况。

### Internal plate fields / 板内近场

Use support.near_nm for interior points too. In cubepolar.focus_near,
support_layer counts from zero at the patch end. At exact internal
interfaces take the layer toward the pupil. At the two exterior
interfaces use the exterior limits. Coordinates always refer to the
current front face, so check layer registration after thickness changes.
Internal empty includes the standing wave. There are no separate incident
and returning keys inside a layer. The transmitted contribution sums
the three dipole spectra with the original exterior light lines.
No pointwise power follows from electric intensity alone.

层内采样按前表面向入瞳方向从零编号，内界面取靠近入瞳的一层，
两外界面均取外侧。形变后复核探针所在层。层内空场已含驻波，不拆分
入射与返回。偶极贡献按外部光线划分，不能用电场模方直接代替净通量。
用 `python -I tests/focus_inside.py` 检查合成单轴双层的三个界面，
分别核对切向电场和法向电位移连续性。
