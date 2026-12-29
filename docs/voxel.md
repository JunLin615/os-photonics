# Cubic discrete dipoles / 立方体离散偶极

Run `node tests/voxel.cjs` from the repository root with Node 18+.
在仓库根目录使用 Node 18+ 运行上述测试。以下均为合成算例。
The examples use synthetic materials.

```js
const voxel = require('./os_photonics/voxel.cjs')
const result = voxel({
  wavelength_nm:532, pitch_nm:20,
  cells:[{ijk:[0,0,0],n:1.5},{ijk:[1,0,0],n:[1.4,0.01]}]
})
console.log(result.scattering_nm2,result.absorption_nm2,result.diagnostics)
```

## Input and meaning / 输入和物理量

List 1–64 occupied cubes in a homogeneous lossless background. Missing
cells are background. Use one pitch_nm d and distinct signed integer
triplets ijk along right-handed xyz. The center is origin_nm + d ijk,
with origin_nm defaulting to [0,0,0]. Supply absolute index n or [n,κ]
for n + iκ at the vacuum wavelength for each cube. Keep material sources
with the full input.

在均匀无损背景中列出 1 至 64 个占用的立方体，未列出位置视为背景。
统一边长 pitch_nm 为 d。沿右手 xyz 方向使用不重复的有符号整数坐标
ijk，中心为 origin_nm + d ijk，origin_nm 默认 [0,0,0]。每格输入真空
波长处的绝对折射率 n 或 [n,κ]，表示 n + iκ。保留完整输入和材料来源。

Use the [dipole](dipoles.md) illumination and output conventions.
Lengths are nm. The default plane wave travels along +z, polarized
along +x, with exp(−iωt) and unit amplitude at the origin in air.
Optional background_n, direction, polarization, polar_nodes,
azimuth_nodes and fields follow that model. The vector exciting field
at each center excludes its own contribution. It is not the microscopic
field inside a material. moments includes the original grid coordinates
and absorption_nm2 for each cell. The integrated cross sections are
areas in nm². Multiply by 1e−18 and irradiance in W/m² for W.

照明和输出沿用[偶极模型](dipoles.md)。长度单位 nm。默认平面波在空气中
沿 +z 传播，偏振沿 +x，在原点为单位振幅，时间约定 exp(−iωt)。可选
background_n、direction、polarization、polar_nodes、azimuth_nodes
和 fields 约定相同。格心激励场去掉本格贡献，不能当作材料内部微观场。
moments 包含原网格坐标及各格 absorption_nm2。截面单位为 nm²，乘
1e−18 和辐照度（W/m²）得到瓦数。

## Polarizability / 极化率

For relative dielectric permittivity ε and background wave number k,
the cubic Clausius–Mossotti and radiation-corrected volume polarizabilities
are given below. The electric Green tensor couples all cells.

ε 为相对背景的介电常数，k 为背景波数。立方格 Clausius–Mossotti 体积
极化率及其辐射修正如下。电场格林张量耦合全部格点。

```text
α₀ = 3 d³ (ε−1) / (4π (ε+2))
α  = α₀ / (1 − i (2/3) k³ α₀)
```

The existing dipole kernel takes a radius b and relative permittivity
ε′. Only b³(ε′−1)/(ε′+2) enters the static response. For isolated sites
use the equal-volume radius. For face neighbors use b = 0.499 d and
solve algebraically for ε′ to keep this product exactly α₀. Radiation
reaction and dissipation depend on the same α₀. The parameterization
leaves the positions, cell volume and requested material loss intact.
It requires a representable passive index. For touching lossless cells,
the sphere-index parameterization limits the actual cell-to-host index
ratio to approximately (0.617, 2.063). Unsupported contrasts are rejected.
This is a numerical representation limit.

现有内核使用半径 b 和相对介电常数 ε′。静态响应仅由 b³(ε′−1)/(ε′+2)
决定。孤立格采用等体积半径，共面相邻时取 b = 0.499 d，代数求出 ε′，
使乘积仍等于 α₀。辐射反作用与耗散也由同一 α₀ 决定。该参数化保留
格心位置、实际体积和指定材料损耗。内核必须能表示相应的无源折射率。
对共面相邻无损格，实际格点与背景折射率之比约需位于 (0.617, 2.063)。
超出可表示范围会报错，这是数值参数化的限制。

## Refinement evidence / 加密对照

Compare to a [Mie sphere](mie.md) of radius 50 nm in air with
n = 1.5 + 0.01i at 532 nm. For each integer shell limit s, include
all triples with i² + j² + k² ≤ s, count them as N and set
d = 50 (4π/(3N))^(1/3) nm. This preserves volume while changing the
staircase boundary. Mie scattering and absorption are 222.25353 and
109.44973 nm². Errors are 100 × (voxel / Mie − 1).

对照空气中半径 50 nm、折射率 1.5 + 0.01i 的 [Mie 球](mie.md)，真空
波长 532 nm。每个整数 s 取满足 i² + j² + k² ≤ s 的全部格点，个数
为 N，设置 d = 50 (4π/(3N))^(1/3) nm。这样保持体积，阶梯边界随网格
变化。Mie 散射与吸收截面为 222.25353 和 109.44973 nm²。表中误差为
100 × (体素结果 / Mie − 1)。

| s | N | d (nm) | Scattering / 散射 (%) | Absorption / 吸收 (%) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1 | 80.60 | −1.13 | −15.80 |
| 1 | 7 | 42.13 | −0.62 | −0.88 |
| 2 | 19 | 30.21 | +0.80 | +0.51 |
| 3 | 27 | 26.87 | +0.60 | +0.59 |
| 4 | 33 | 25.13 | +1.32 | +1.31 |
| 5 | 57 | 20.94 | +1.70 | +2.03 |

Require small host_kd and max_internal_kd (wave number magnitudes
times pitch). Resolve boundaries and increase angular nodes independently
as phase_span increases. These errors do not decrease monotonically.
Optical balance cannot bound discretization or shape errors. The dense
3N system costs O(N³) time and O(N²) storage. Angular sampling costs
O(N × polar_nodes × azimuth_nodes). Large structures, strong resonances
and narrow gaps may need a larger solver or independent reference.

host_kd 与 max_internal_kd（背景与材料内部波数模乘格距）应足够小。
需分辨边界，并随 phase_span 增大独立增加角积分节点。上表误差没有
单调下降，能量平衡无法给出离散和几何误差上界。3N 阶稠密系统耗时
O(N³)，存储量 O(N²)，角采样耗时 O(N × polar_nodes × azimuth_nodes)。
大型结构、强共振和窄缝可能需要更大规模求解器或独立对照。
