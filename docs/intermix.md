# Mixed film interfaces / 膜间混合过渡层

Run `node tests/intermix.cjs` with Node 18+ in the checkout.
在仓库根目录用 Node 18+ 运行上述测试。以下为合成算例。
The following process example uses synthetic inputs.

```js
const solve = require('./os_photonics/intermix.cjs')
const input = {
  task:'intermix',wavelengths_nm:[532],profile:'linear',transition_nm:[20],
  stack:{polarization:'s',substrate_n:1.5,layers:[
    {n:1.45,thickness_nm:90},{n:[2.1,0.02],thickness_nm:60}]}
}
const r = solve(input)
console.log(r.status,r.history,r.geometry.represented_nm)
const row = r.results[0]
console.log(row.nominal.R,row.R,row.delta,row.transition_A,row.material_A)
```

## Physical interpretation / 物理含义

Model a laterally uniform concentration gradient at buried interfaces.
Use the existing [film](../os_photonics/film.cjs) geometry, angle_deg,
s or p polarization, exp(−iωt), and [materials](materials.md) indices
evaluated at every requested vacuum wavelength. All lengths are nm.
Specify the incident and exit media in stack using incident_n (default 1)
and substrate_n. Keep deposition assumptions, optical constants and their
provenance with the inputs. This calculation supplies no measured profile.

本模型表示埋藏界面处横向均匀的组分梯度。沿用 film 的几何、angle_deg、
s 或 p 偏振和 exp(−iωt)，在每个真空波长按 materials 计算折射率。长度
单位 nm。stack 的 incident_n（默认 1）和 substrate_n 指定入射与出射
介质。应保留沉积假设、光学常数及其来源。这里没有实测组分剖面。

Supply one nonnegative transition_nm value per neighboring pair of
finite films. Zero keeps a sharp interface. For width w around a nominal
interface at z₀, replace w/2 on each side. The incident and substrate
boundaries remain fixed. The core of film j has thickness
dⱼ − (wⱼ₋₁ + wⱼ)/2 with exterior widths zero. Cores may vanish, but
overlapping transitions are rejected. Forcing a fit by shrinking
neighboring zones would change the requested geometry.

每对相邻有限膜指定一个非负 transition_nm，零表示突变界面。名义
界面 z₀ 处宽度 w 的过渡带向两侧各占 w/2，最外侧两个边界固定。
第 j 层纯膜剩余厚度 dⱼ − (wⱼ₋₁ + wⱼ)/2，外侧宽度取零。允许纯膜
厚度为零，拒绝互相重叠的过渡带。程序不会自动缩减输入宽度。

Let u = (z−z₀)/w + 1/2 inside a transition. The right fraction f(u)
equals u for linear (default) or (1−cos πu)/2 for cosine. Both give
mean 1/2. Integrate f exactly on each slice and set

令 u = (z−z₀)/w + 1/2。右侧组分体积分数 f(u) 在线性剖面 linear
（默认）下为 u，在 cosine 下为 (1−cos πu)/2。两者平均值均为 1/2。
对每个切片精确积分 f，使用下式计算介电常数。

```text
ε_slice = (1−f_mean) N_left² + f_mean N_right²
N_slice = passive square root of ε_slice
```

This is a specified local isotropic permittivity interpolation. It assumes
a common effective electric field and additive constituent volumes. Verify
that model against the particular interface chemistry and scale before
use. It does not model porosity evolution, density change, individual
inclusions, anisotropic lamellae or transverse roughness. A transition
width is not an RMS height. No surface power spectral density, haze or
diffuse scattering is inferred. diffuse_scatter is null.

这是局部各向同性介电常数插值，假设各组分共享有效电场且体积可加。
应结合实际材料反应及尺度另行验证。不描述孔隙演变、密度变化、独立
夹杂、各向异性片层或横向粗糙面。过渡带宽度不能解释为均方根高度，
也不能由此反推表面功率谱密度、雾度或漫散射。diffuse_scatter 为 null。

## Output and accuracy / 输出与精度

geometry.cells lists the left edge, thickness, zero-based parent layer
indices and mean right fraction. Both indices coincide in a core.
represented_nm is integrated constituent volume per unit area.
volume_error_nm compares each inventory to nominal thickness.
thickness_error_nm checks total thickness. Both checks run on every grid.

geometry.cells 列出切片起点、厚度、从零开始的两侧原膜序号及右侧平均
体积分数。纯膜两序号相同。represented_nm 为各组分单位面积积分体积，
volume_error_nm 给出相对名义厚度的差，thickness_error_nm 核对总厚度。
每级网格都执行两项检查。

Each results entry contains resolved indices, cell_n, complex tangential
r,t, specular R,T, material absorption A, the nominal sharp response
and signed power changes delta (mixed minus nominal). All powers are
relative to incident normal flux. cell_A uses boundary flux differences.
core_A and transition_A partition by position. material_A assigns each
cell loss between parent films in proportion to their contributions to
Im ε_slice. These are two views of the same absorption. Do not add
them together. Lossless roundoff stays in loss_partition_error.

每个波长的 results 给出原膜折射率、切片 cell_n、复切向振幅 r,t、
镜面功率 R,T、膜吸收 A、突变界面 nominal 及带符号差值 delta（混合
减名义）。功率均按入射法向通量归一。cell_A 来自边界通量差。core_A
和 transition_A 按空间分区，material_A 按两侧对介电虚部的贡献分配
切片耗散。两套划分描述同一吸收，不可相加。无损切片的舍入误差保留
在 loss_partition_error 中。

For 2…64 layers and 1…256 wavelengths, double slices per active interface
from one through max_slices (power of two, 4…512, default 128). Require
two consecutive passes across all wavelengths with absolute tolerance
(default 1e−5) on complex r,t distance, R,T,A, component losses, regional
losses and both balance residuals. An all-sharp stack needs one pass.
The combined final cell and wavelength budget is 131072. unresolved
keeps the last result for diagnosis. Passing tests discretization changes
only. It does not bound effective-medium modeling error.

支持 2 至 64 层、1 至 256 个波长。每个活动界面从一片起逐次加倍至
max_slices（4 至 512 的二次幂，默认 128）。要求所有波长连续两次
通过绝对容差 tolerance（默认 1e−5），核对复 r,t 距离、R,T,A、组分
与空间分区损耗变化及两种平衡残差。全突变情况只需一次。最终网格
单元数与波长数乘积上限 131072。unresolved 保留末次结果以便诊断。
通过判据仅说明离散变化满足要求，不提供混合模型误差上界。

The example keeps 90 and 60 nm inventories. At 128 slices ΔR ≈ −0.00161314,
ΔT ≈ +0.00156471 and ΔA ≈ +0.00004843. The missing reflection is mostly
redistributed to transmission. An additional independent [Yee](yee.md)
check uses four 10 nm plateaus in a lossless 40 nm ramp at 500 nm.
It gives R = 0.041531 against the refined R = 0.041906. Their difference
includes both the coarser profile and time-domain discretization.

示例保留 90 与 60 nm 的组分等效厚度。128 片时 ΔR 约 −0.00161314，
ΔT 约 +0.00156471，ΔA 约 +0.00004843，反射减少主要对应透射增加。
另用独立 Yee 时域网格对照 500 nm 波长、40 nm 无损过渡带，将梯度
近似为四个 10 nm 平台，所得 R 为 0.041531，加密模型为 0.041906。
差异同时包含剖面近似与时域离散误差。
