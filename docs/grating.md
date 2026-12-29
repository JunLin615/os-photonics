# Periodic TE diffraction

From the checkout root use Node 18+ and run `node tests/grating.cjs`.
This synthetic example has no external data or dependencies.

```js
const grating = require('./os_photonics/grating.cjs')
const input = {
  wavelength_nm:532, period_nm:800, thickness_nm:180,
  fill:0.5, ridge_n:1.8, groove_n:1,
  incident_n:1, substrate_n:1.5, angle_deg:0,
  harmonics:4, slices:80, fields:true
}
const {R, T, A, orders, balance_error, Ey} = grating(input)
console.table(orders)
console.log({R,T,A,balance_error})
```

## Geometry and normalization

An infinite nonmagnetic rectangular grating is invariant along y and
periodic along x with period P. By default the ridge occupies |x| < fill P/2 in
the centered cell for 0 < z < thickness. Elsewhere in the layer the
index is groove_n. Both indices can be positive reals or [n,k] for
n + i k, k ≥ 0. Supply indices evaluated at the vacuum wavelength.
The front and back are semi-infinite lossless positive-index media
(defaults 1). All lengths are nm. The incident unit Ey plane wave
travels in +z with angle_deg from the normal toward +x (default 0).
Time dependence is exp(−iωt). Only TE illumination in the xz plane
is supported. There is no polarization conversion in this geometry.

The signed orders m = −M … M appear in ascending order. Each has
kx_over_k0 = incident_n sin(angle) + m wavelength_nm/period_nm.
q_front and q_back are outgoing normal propagation constants divided
by k0 = 2π/wavelength_nm, with nonnegative real and imaginary parts.
The reflected field uses exp(−i k0 q_front z), the transmitted field
exp(i k0 q_back (z − thickness)). Their Ey amplitudes r,t refer to
the front and back faces respectively. Complex numbers are [real,imag].
Order powers R,T multiply squared amplitudes by Re(q) divided by the
incident normal propagation constant in the same units. Evanescent
orders carry zero normal power. Top-level R,T sum the orders.

For a single flat request with fields:true (default false), Ey[j][m+M] is the complex Fourier
coefficient at z = j dz_nm including the two faces. Sum these coefficients
times exp(i k0 kx_over_k0 x) to reconstruct Ey. The array absorption
gives dimensionless fractions of incident power per period and unit
y length, integrated over x and weighted by the z trapezoid rule
(half weight at each face). Its sum A is computed from Im(εr)|Ey|²
independently of the outgoing powers. balance_error = 1 − R − T − A.
Keep the inputs with the results to reproduce the calculation.

## Method and checks

Project the TE Helmholtz equation onto the retained harmonics. In units
of 1/k0 this gives E″ + Q E = 0, with Q the analytic Fourier convolution
of relative permittivity minus the diagonal squared transverse wave
numbers. Linear elements with lumped mass in z give a three-point
stencil and half weights at the faces. Exterior plane waves supply
outgoing derivative conditions including the incident source. A block
tridiagonal sweep solves for all nodes. No transfer of growing waves
across a thick slab is required.

The tests compare complex amplitudes against a quarter-wave film
and first-order weak-contrast diffraction, then check symmetry,
evanescence and loss balance. For the example above, changing one
discretization at a time gave the following calculated total reflectance.

| M (harmonics) | slices | R |
| ---: | ---: | ---: |
| 4 | 80 | 0.05957341 |
| 8 | 80 | 0.06027977 |
| 12 | 80 | 0.06034108 |
| 8 | 40 | 0.06024535 |
| 8 | 160 | 0.06028832 |

At M=8, doubling slices changes R by about 0.00000855 while adding
four harmonics changes it by about 0.0000613. These differences are
diagnostics for this sample only. Energy balance alone cannot establish
accuracy. Retain every propagating order on both sides and extra
evanescent orders. Refine both axes for the actual observable, especially
near cutoffs, sharp edges and resonances. A coarse z mesh can produce
spurious reflection even in a uniform medium. M=0 suppresses diffraction.
Defaults are M=4, slices=80. This small-grid solver accepts M=0…16 and
1…1024 slices, with work proportional to slices × (2M+1)³ and storage
proportional to slices × (2M+1)². Near-singular block pivots may fail.
Cases that do not converge within these limits need a larger solver.

## Shifted and stacked TE profiles / 错位与多层 TE 光栅

Use this synthetic example from the repository root. Run the expanded
tests with `node tests/grating.cjs`. Python callers pass the same JSON
object to `os_photonics.solve` and read its result field.

在仓库根目录运行以下合成算例和 `node tests/grating.cjs`。Python 调用
`os_photonics.solve` 时传入同一 JSON 对象并读取 result 字段。

```js
const solveTE = require('./os_photonics/grating.cjs')
const layer = {thickness_nm:90,fill:0.5,ridge_n:1.8,groove_n:1}
const stack = {
  task:'grating', wavelength_nm:532, period_nm:800,
  harmonics:4, slices:80, fields:true,
  layers:[layer,{...layer,shift_nm:200}]
}
const solution = solveTE(stack)
console.log(solution.layer_absorption,solution.layer_slices,solution.balance_error)
console.table(solution.orders)
```

Supply either the original flat profile or layers in incident-to-exit
order. In both cases shift_nm defaults to zero. Positive shift moves
the ridge toward +x, wrapping modulo the shared period_nm. Each offset
is absolute in a common coordinate system. Each layer has its own
thickness_nm, fill, ridge_n, groove_n. Set both indices equal for a
uniform spacer. Indices are passive n or [n,κ] at the specified vacuum
wavelength. Use a single incident_n and substrate_n. All lengths are nm.
The incident wave travels toward +z and angle_deg is measured toward +x.
Time dependence is exp(−iωt). Reflection and transmission reference
the first and last interfaces, respectively.

原有单层参数与 layers 数组二选一。按从入射侧到出射侧排列各层。
两种模式下 shift_nm 默认为零，正值表示凸条沿 +x 平移，按各层共用的
period_nm 取模。各层相对于同一原点给出独立绝对位移。每层设置
thickness_nm、fill、ridge_n、groove_n。均匀间隔层可将两种折射率
设为相同值。折射率为指定真空波长处的无源 n 或 [n,κ]。入射介质
incident_n 和基底 substrate_n 各指定一次。长度单位 nm。光沿 +z
传播，angle_deg 朝 +x 为正，采用 exp(−iωt)。反射和透射分别参考最前
和最后界面。

The total slices count is shared. Round cumulative thickness fractions
to allocate layer_slices, reserving at least one slice per layer.
Every interface is a mesh node. In layers mode with fields:true, z_nm
gives the node positions from the incident face instead of a single
dz_nm. Ey[j][m+M] is the complex electric Fourier coefficient there.
The input zeroth order has unit Ey. A uniform lateral translation Δx
of the entire stack multiplies order m by exp(−2π i m Δx/P), leaving
powers unchanged. A relative translation changes the coupled fields.

切片总数 slices 按累计厚度占比取整分配，每层至少一片，实际分配数为
layer_slices，界面恰在网格节点上。在 layers 模式及 fields:true 时，
z_nm 给出各节点到入射面的距离，取代单一 dz_nm。Ey[j][m+M] 为相应
位置的复电场傅里叶系数，零级入射 Ey 为 1。整体平移 Δx 会使第 m 级
振幅乘 exp(−2π i m Δx/P)，功率不变。层间相对平移则改变耦合场。

At an interface each adjacent half-element contributes with its own
permittivity and spacing. The density integral uses the Fourier
convolution of material loss Im(ε), including translation phase.
Taking the imaginary parts of individual translated matrix entries
would conflate loss with phase. layer_absorption and the per-node
absorption both sum to A, normalized by incident normal power.

界面两侧的半单元分别按其介电常数和步长计入。损耗积分使用材料
Im(ε) 的傅里叶卷积并保留平移相位。若对平移后矩阵逐项取虚部，会把
相位误计为损耗。逐层 layer_absorption 与逐节点 absorption 各自之和
均为 A，以法向入射功率归一化。

### Evidence / 对照

| M | slices | R | T(−1) | T(+1) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 80 | 0.231357 | 0.152864 | 0.032120 |
| 4 | 80 | 0.129991 | 0.130711 | 0.001833 |
| 8 | 80 | 0.114215 | 0.126318 | 0.001130 |
| 4 | 160 | 0.130029 | 0.130670 | 0.001825 |

At 200 nm relative displacement the example shows substantial order
asymmetry. Reversing the displacement swaps ±1 at normal incidence.
The Fourier dependence of R and weak-order power remains significant.
Refine both dimensions and inspect the allocated slices of thin layers.
The shared TE/TM convergence task applies to the original single profile.
Stacked or shifted profiles here are TE only. Use repeated grating calls
for independent grid checks. The collect task can wrap the stacked
grating request when all propagating orders are included.

相对位移 200 nm 时，样例中两级功率明显不对称。正入射下反转位移会
交换 ±1 级。R 和弱级次功率仍明显依赖傅里叶截断。需分别加密两方向，
检查薄层切片数。共用 TE/TM 的 convergence 任务适用于原有单层剖面。
此处多层和位移功能仅支持 TE，可多次调用 grating 比较网格。
覆盖全部传播级时，collect 可接收多层 grating 请求。

Tests compare a split and unsplit profile, the complex translation law,
and a uniform absorbing stack to coherent film recursion. At 29°,
532 nm, 43.1 nm of 1.7+0.03i followed by 112.4 nm of 1.3+0.04i from
air to index 1.4, 256 slices give A = 0.12650863 versus 0.12650700
by film recursion. These are numerical comparisons without measurements.

测试包括单层拆分一致性、复振幅平移关系、均匀有损膜与相干膜系递推
对照。532 nm、29°、空气入射至 1.4 基底，依次为 43.1 nm 的 1.7+0.03i
和 112.4 nm 的 1.3+0.04i 两层。256 片得到 A = 0.12650863，膜系递推
结果为 0.12650700。均为数值对照，未使用实测数据。
