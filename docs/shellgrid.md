# Core–shell grid convergence / 核壳球体素收敛

Synthetic example / 合成算例

```js
const shellgrid = require("./os_photonics/shellgrid.cjs")
const sample = {"task":"shellgrid","wavelength_nm":532,"radius_nm":60,"core_radius_nm":32,"core_n":[1.7,0.03],"shell_n":[1.3,0.01],"diameter_cells":4}
const result = shellgrid(sample)
console.log(result.status, result.geometry, result.differences)
```

Use a plane wave along +z, x-polarized, exp(−iωt), in a real host
(`background_n` defaults to 1). Wavelength is in vacuum. Both nonmagnetic materials
use positive real indices or [n,κ] with κ ≥ 0 and n² > κ². The two concentric
radii satisfy 0 < core < outer. [Coated sphere](coatedsphere.md) radial limits apply.
The centered grid spans 2–11 pitches across the outer diameter. The origin is the
center of cell [0,0,0] in nm, indices run xyz, x fastest. Only nonempty cells remain.
Each fraction multiplies pitch³. Both ball–box overlaps use analytic planar areas and
spherical solid angles via the divergence theorem, as in the sphere volume grid.
Shell volume is the outer overlap minus the inner one.

真空波长与两半径均用 nm。固定沿 +z 入射、x 线偏振、时间因子 exp(−iωt)，背景折射率为正实数，
默认 1。核壳均非磁，输入正实折射率或 [n,κ]，κ ≥ 0 且 n² > κ²。核半径大于零且小于外半径，
沿用 coatedsphere 径向函数的适用范围。球心在原点，直径跨 2 到 11 格，origin_nm 对应
[0,0,0] 格心。按 xyz 编号，x 最快，略去空格。散度定理结合平面截面积和球面立体角计算两球
与立方格的交体积，相减得壳体积。每个分数均以完整格体积为分母。

## Two local models / 两种局域模型

Let c,s denote the cell fractions and p,q the corresponding relative permittivities
normalized by the host. For f=c/(c+s), A=p+2q, B=p−q and D=(q+2)A+2f(q−1)B,
electrostatic potential and normal displacement matching on a local concentric sphere
give the following dipole response and volume-weighted losses. The shell average
includes a uniform field and a dipole, whose cross term vanishes on angular integration.

```
ordered   g = (c+s) [(q−1)A + f(2q+1)B] / D
          wc = c Im(p) |9q/D|²
          ws = s Im(q) 9 (|A|² + 2f|B|²) / |D|²
separate  g = c(p−1)/(p+2) + s(q−1)/(q+2)
          wc = c Im(p) |3/(p+2)|²
          ws = s Im(q) |3/(q+2)|²
```

In both cases 3 Im(g)=wc+ws. Feed (1+2g)/(1−g) as the relative permittivity of
a full numerical cube to [voxeliter](voxeliter.md). `ordered.device` is a reusable
solver request. For host wavenumber k and pitch h the loss cross section of each
constituent is k h³ w |E_exc|² / |1−i(kh)³g/(2π)|² for unit incident amplitude.
`partition_l1_nm2` sums absolute differences of the two-loss sum from each moment's
absorption. Multiply nm² by 1e−18 and incident W/m² for W. `forward_error` compares
complex forward S2 with the radial solver by absolute distance.

c,s 为格内核、壳占比，p,q 为相对背景的介电率。ordered 把每格材料视为局域同心球，由静电势与
法向位移连续得到上式。壳内均匀场和偶极场交叉项角积分为零。separate 叠加两个独立小球的
静态极化率。两者在相同格心上求解相互作用。ordered.device 可交给 voxeliter 重算，使用等效
整格。几何 cells 则保留真实分数和 ordered 分区吸收，不可把等效整格当成实际热源占据体积。
格内吸收分配是静电近似，未解析格内热源位置。k 为背景波数，h 为格距，分区截面乘以 1e−18
和入射辐照度 W/m² 后得到 W。partition_l1_nm2 逐格累计分区吸收之和与偶极吸收差的绝对值。

## Error accounting / 误差分解

With T = analytic target, V = analytic sphere reconstructed from integrated volumes,
O = ordered and S = separate, the signed cross-section differences in nm² obey

```
total (O−T) = volume (V−T) + mixing (O−S) + control_remainder (S−V)
```

The volume term measures only radius changes from integrated volume. Mixing is a
sensitivity to the local model. The remainder includes baseline mixing, interface
shape, point dipole and numerical errors. Neither closure nor matched volumes certify
local fields. Both solves must converge and both analytic checks must be warning-free
to report differences. For `unresolved`, inspect statuses and warnings. Above
`max_cells` (default 256, max 1024) the control is skipped. Solver parameters follow
voxeliter except default angular quadrature is 8×16. Two dense-interaction solves
are required, so start small.

T 为解析目标，V 为积分体积反推半径后的解析值，O 和 S 分别为上述两种模型。volume 只计总体积
变化，mixing 刻画对混合规则的敏感性，剩余项仍含基准混合、界面形状、点偶极和数值误差。
功率闭合和体积匹配不能证明局域场准确。仅当两次求解均收敛且解析对照无警告时给出差值。
若 unresolved，请查看求解状态和警告。超出 max_cells（默认 256，最高 1024）跳过对照组。
默认角积分 8×16，其余迭代参数沿用 voxeliter。两次求解都需要全体偶极相互作用，宜从小网格开始。

Run `node tests/shellgrid.cjs` or add `--table` for the last two rows.
运行上述测试可重算前三行，追加 --table 可重算全部。下表为合成结果，截面均为 nm²，
Δ 表示 O−T，末列为无量纲前向复振幅差的模。

| D | cells | Δ scattering | Δ core loss | Δ shell loss | scattering O−S | forward error |
|---|---|---|---|---|---|---|
| 2 | 8 | −57.772 | −13.599 | −14.187 | 5.184 | 0.004261 |
| 3 | 27 | −24.538 | −7.137 | −5.684 | 3.199 | 0.002034 |
| 4 | 64 | −13.312 | −4.894 | −2.029 | 3.173 | 0.001118 |
| 5 | 117 | −8.002 | −2.724 | −0.692 | 3.422 | 0.000628 |
| 6 | 184 | −3.981 | −1.183 | +0.093 | 2.840 | 0.000300 |

At D=4, rtol 1e−12 and angular nodes 12×24 shift O scattering by less than
1e−7 nm². The mixing difference is nonmonotone. No universal convergence rate follows.
D=4 时收紧迭代相对容差至 1e−12 且角积分改为 12×24，O 散射变化小于 1e−7 nm²。
混合差异并非单调，无法据此推断普适收敛阶。

## Geometry-only control / 单独输出几何

```json
{"task":"shellgrid","radius_nm":150,"core_radius_nm":75,"diameter_cells":4,"geometry_only":true}
```

Return status geometry_only with geometry and cells. No material
or illumination is required. Only positive nested radii and the grid
are used. core_fraction + shell_fraction gives the occupied fraction
of a homogeneous sphere. Use `python examples/sphere_momentum.py`
for a force sensitivity experiment with the exact same overlaps.

At 532 nm, n=1.5+0.01i and counter amplitude i, [the sphere](mie.md)
gives −7.9965×10⁻²⁰ N. Compare three independent changes.

* Keep the same homogeneous outer cube with the sphere's volume.
  Splitting it into 8, 27 and 64 cells gives −1.235, −1.506 and
  −1.628 ×10⁻¹⁹ N. The internal discretization matters even at fixed
  shape. A cube has no obligation to reproduce the sphere.
* Select centers and rescale pitch to the same volume. At 32 cells
  the stepped shape gives +4.612×10⁻²⁰ N.
* Hold the 64 spherical overlap cells and 75 nm pitch fixed. For fill f
  and χ=n²−1, compare ε=1+fχ and ε=1+3fχ/[3+(1−f)χ].
  The pressure area is signed extinction difference minus the first
  moment. The linear rule gives −29969.23 − (−15751.48) nm², the
  dipole rule −16135.06 − (−15448.46) nm². The latter nearly cancels.

No local mixing rule is validated here. Check [the open discrepancy](https://github.com/JunLin615/os-photonics/issues/903).
Only the fixed-cube series isolates field discretization at one shape.
The synthetic models have different boundary approximations.

只取几何时不需要折射率或波长。两个分区使用相同材料，分数相加恢复
整球占比。固定体积且改变外形不等于同一几何加密。即使精确知道
每格占比，不同局部介电混合规律得到的力也相差约二十倍。该合成
对照不支持根据单一粗网格判断受力方向。

## A weak-contrast sign test / 弱反差符号检验

The same script includes a separate analytical control. Keep 532 nm
illumination, counter amplitude i and take real susceptibility χ→0.
Use radius 195 nm. With k in inverse nm and volume V in nm³,
divide the axial force by 2 k V χ I·10⁻¹⁸/c.
To first order, the polarization follows the incident field, and
scattered momentum is quadratic. The difference between the two
extinction terms leaves the material average of cos(2kz).

* For a sphere integrate the circular sections, giving
  3 (sin u−u cos u)/u³ with u=2kR.
* For a union of equal cubes of pitch d, average cos(2kz) over
  centers then multiply by sinc(kd), with sinc(x)=sin(x)/x.
* Testing and driving with constant cells replaces this factor by
  sinc²(kd/2), from two separate plane-wave averages.

Normalized values are −0.015524, +0.046961 and +0.053161.
At χ=10⁻⁵ the multipole and cube solutions approach the first and
third values within 3×10⁻⁶. Here the stair-step shape alone reverses
the sign. This low-contrast control cannot allocate the discrepancy
at n=1.5+0.01i or validate a mixing law at that index.

该对照把总力除以共同的正比例因子。弱反差下，连续球体与等体积
阶梯形状的解析积分已异号，因此本例仅边界形状就足以改变方向。
再把单元内真实入射相位改为两次平均，得到常量基函数极限。
另检查两档实际小反差。此结论只限本例，不能外推到强散射案例。

## Cut-surface direction / 切割球面法向

In geometry-only output, `outer_vector_area_nm2` integrates the outward
unit normal over the outer sphere patch in each cell. Each component
equals the occupied area on the low cube face minus that on the high
face, from zero vector area of the closed cut volume. Its magnitude can
be smaller than patch area. Interior cells have no preferred normal.
For the 4³ mesh the six signed hemisphere projections recover ±πR².

Run `python examples/sphere_momentum.py` for the 150 nm example above.
For a synthetic local plane interface of occupied fraction f in vacuum,
continuity of tangential E and normal D motivates εt=1+f(ε−1) and
εn=1/(1−f+f/ε). Use passive square roots in [principal cells](cubewave.md).
Using center radii for normals gives −4.10435 × 10⁻²⁰ N. Using the
normalized area vectors gives −4.16821 × 10⁻²⁰ N. Both remain far
from the sphere reference −7.99650 × 10⁻²⁰ N. The two prescriptions
share their field basis and local mixing approximation. Agreement
between them cannot bound either error.

有向面积由相对两面的圆盘截面积之差求出。仅在部分填充格内采用
平面层状介质近似。两种法向定义得到接近的力，球体参考值与面积
法向方案仍相差约 48%（以球体为分母）。这不能证明局域近似已收敛。
