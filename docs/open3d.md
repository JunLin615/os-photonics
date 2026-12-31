# Open 3D Yee lattice / 三维非周期频域网格

~~~sh
python -I -m os_photonics --python-example open3d | python -I -m os_photonics.open3d
OPENBLAS_NUM_THREADS=1 python -I tests/open3d.py
~~~

Install with NumPy. Call open3d.solve with source provenance, vacuum
wavelength_nm, pitch_nm and cells. Each cube has center pitch_nm × ijk
(integer xyz) and isotropic absolute n or [n,k] for n+ik with n positive
and k nonnegative. Nonmagnetic, vacuum outside. No repeated cell, periodic
image, substrate or truncation layer. The default dense solver uses 1–128 complete cubes in a box
of up to ten pitches per axis, at most 640 distinct electric edges.
Require 0.15 ≤ t = 2π pitch_nm / wavelength_nm ≤ 1. Dense solve cost grows
cubically in edge count. Green quadrature work grows at least cubically
in nodes (8–48, default 24, doubled internally).

Use exp(−iωt), direction a real unit vector d (default +z), polarization
a transverse xyz electric vector normalized internally (default +x,
components real or [real,imag]). For lattice momentum p = 2 sin(q/2)
componentwise, the incident wave has p = t d and phase q·x / pitch_nm,
zero at the coordinate origin. Thus d is transverse to incident E but
generally differs from the phase and group directions. edge_E gives the
total complex electric component along edge_axis (0,1,2) at edge_xyz_nm.

For contrast χ = n²−1 averaged over the four cubes touching each edge,
solve E = Einc + G χ E. The infinite staggered curl-curl inverse times t²
has symbol (t²I − ppᵀ)/(p·p − t² − i0). Compute the scalar denominator
inverse first by tensor midpoint integration on q = u − i d sin u (d = 0.65 for kernel radius ≤15 pitches, 8/radius otherwise)
over the Brillouin zone with the complex Jacobian. This outgoing
deformation makes the denominator imaginary part negative away from
stationary corners, which are off shell for these t. Apply staggered
second differences at the edge offsets. No dipole self term is added.

Cross sections in nm² use incident unit electric amplitude and the
continuum vacuum reference intensity. Extinction is t h² Im(Einc†χE),
h = pitch_nm. Each cube absorbs t h² Im(n²) times the sum of |E|² on
its twelve edges divided by four. For each unit vector u in rays
(default ±z), differential_nm2_sr uses the solid angle of p/t = u,
not physical group angle. Project the Fourier sum of χE transverse
to u, square its norm and multiply by (h t²/4π)² divided by the product
of cos(qᵢ/2) at p = t u. Integrate this exact discrete shell using
Gauss polar cosine and uniform azimuth. balance_nm2 is extinction
minus absorption and scattering. The reported max_change checks maximum
absolute edge change, fine residual, changes in all three total cross
sections and fine imbalance (last four relative to fine absorption plus
scattering when nonzero). rtol defaults to 0.001. Individual rays and
local losses are outside this check. Grid refinement is always unverified.

安装 NumPy 后用上述命令复算。真空背景，沿 xyz 输入完整立方格中心整数坐标
和被动复折射率。默认稠密求解每轴至多十格，最多 128 格和 640 条电场边。采用负时间相位，
坐标原点相位为零。默认沿 +z、+x 电偏振，复偏振向量归一后与格点动量正交。
以无限网格出射格林张量求解所有电场边，复积分路径下移避开传播极点。
输出各边位置、分量号与归一复电场，逐格损耗按相邻四分之一电场对偶体分配。
截面以真空连续参考强度归一。方向样本及每球面度微分截面使用离散动量方向，
与相速和群速方向可能不同。求积加倍核验总截面、功率闭合、场变化与线性残差，
不保证局部吸收、方向样本或空间离散已收敛。

## Independent comparison / 独立计算

Synthetic 80 × 40 × 40 nm rod, n = 1.8+0.02i, 532 nm, +z incidence.
Use nodes = 16m, pitch 40/m nm and the same subdivision for independent
[cubewave](cubewave.md) Galerkin volume integration. Entries in nm² give
Yee / Galerkin. Each passes its own quadrature test. The remaining
spatial differences are substantial, especially for y polarization.

| m | x scatter | x absorb | y scatter | y absorb |
|---|---|---|---|---|
| 1 | 60.81 / 43.30 | 85.58 / 57.18 | 41.31 / 23.85 | 60.27 / 31.85 |
| 2 | 53.47 / 45.26 | 74.16 / 61.60 | 31.97 / 24.54 | 46.17 / 34.04 |
| 3 | 50.77 / 46.07 | 70.40 / 63.26 | 29.13 / 25.00 | 42.00 / 35.13 |

合成介质条保持总体积逐级加密，每栏左为出射格点计算，右为独立体积分法。
两者各自求积达标，但空间偏差仍大，尤其是 y 偏振。未作实测验证。

## Exterior field probes / 外部近场接收

~~~python
from os_photonics import open3d
from os_photonics.utilities import guide
case = guide("open3d")["example"]
out = open3d.solve(**case, probes=[[1,1,2],[2,-1,1],[0,0,-2]])
print(out["fine"]["receiver"]["total"], out["receiver_change"])
~~~

Supply 1–256 empty cube centers as integer xyz triples. Each coordinate
must lie within 20 pitches of the corresponding coordinate of every source
center. The probes do not scatter. Both grids of quadrature return xyz_nm
and complex E and Z0H in xyz order as [real, imaginary] pairs for incident,
scattered and coherent total fields. The phase origin is unchanged.
Use the same outgoing resolvent on all twelve electric edges of each
empty cell. Average parallel edges to the center. For magnetic fields,
take the oriented electric circulation on each face divided by i t and
average opposite faces. flux is Re(E × (Z0H)*) relative to the reference
incident intensity. This local estimate includes interference for total
fields. It can point backward. It is neither integrated detector power
nor an exact discrete energy balance. Even the +z direct wave has
centered flux cos(q_z/2) due to interpolation. receiver_change is the
largest absolute scattered E or Z0H component change across quadrature
orders and enters max_change.

用 probes 指定 1–256 个未占用整数格心，各轴距任一源格心不超过 20 格。
接收无反作用，返回入射、散射及相干总场的 xyz 复电场、真空阻抗乘磁场，
相位仍参考原点。电场取四条平行边平均，磁场由各面电场环流求得再对
相对面平均。flux 为相对参考入射强度的局部能流估计，可能反向，包含
交叉项，不作为积分接收功率或严格离散守恒量。正入射直达波经插值后
亦有余弦因子。散射电磁分量求积加倍最大绝对变化计入 max_change。

Run `OPENBLAS_NUM_THREADS=1 python -I tests/open3d_receiver.py`.
For a synthetic 40 nm cube at the origin, n = 1.15+0.02i, λ = 532 nm,
sample [40,40,80], [80,−40,40], [0,0,−80] nm. Compare scattered E
and Z0H with independent cubewave polarization moments integrated using
the continuum electric and magnetic Green functions (5³ Gauss nodes per
cube). At 40 and 40/3 nm pitches the joint relative Euclidean differences
are 0.3490 and 0.05732. Both lattice quadrature checks pass at 0.001.
Spatial accuracy remains unresolved. 同一合成立方体、固定三个采样点，
独立体积分对照联合相对差随加密下降，未验证空间收敛。

## Absorbing receiver / 有限吸收接收体

~~~python
from os_photonics import open3d
from os_photonics.utilities import guide
receiver = dict(cells=[dict(ijk=[i,0,z], n=[1.5,.15]) for z in (2,3) for i in (0,1)],
                normal=[0,0,1], irradiance_W_m2=1e6)
out = open3d.detect(**guide("open3d")["example"], receiver=receiver)
print(out["fine"]["detection"], out["power_change_W"])
~~~

Pass the same receiver to solve for JSON or archive use. All size and
edge budgets apply to the combined object and receiver. Use the same
frame and pitch, disjoint cells and a signed coordinate axis normal.
The coupled solve lists object cells then receiver cells for cross
sections. Irradiance uses the continuum vacuum reference above. Optional
probes see the combined system. No responsivity or charge transport is
assumed. received_W sums **absorbed** power over the receiver volume.

Let A and B be the object and receiver contrast operators, including
their separate quarter-volume contributions on shared edges. Compare

* Blank field F = (I−GA)⁻¹ Einc. Remove all receiver material. Integrate
  signed normal flux at the centers of the foremost receiver slice
  (minimum projection onto normal) with area h² each. pixel_ijk identifies
  these samples. blank_plane separates direct, scattered and interference
  terms. The midpoint estimate inherits the probe interpolation error.
* Bare receiver (I−GB)⁻¹ Einc and one-way (I−GB)⁻¹ F. The object field
  stays fixed in the latter. Each includes all internal receiver scattering.
* Coupled field (I−G(A+B))⁻¹ Einc. feedback_W is coupled minus one-way
  absorption in the receiver. object_change_W is coupled minus isolated
  object absorption. Inspect cell_received_W and cell_one_way_W in receiver
  order. A strong plane signal can coexist with zero material absorption.

The convergence metric also includes control residuals and the maximum
power change divided by irradiance times sampled area. A small feedback
difference may still have large relative error. Run
`OPENBLAS_NUM_THREADS=1 python -I tests/open3d_detector.py`.
The synthetic example gives 3.18680 nW blank flux, 1.09096 nW bare,
1.09821 nW one-way and 1.09975 nW coupled absorption. Object absorption
changes by −3.16 pW. At pitches 40 and 20 nm, coupled receiver power is
1.09975 and 1.00082 nW versus independent cubewave 0.86761 and 0.90381 nW.
Refinement preserves relative geometry with one common translation.
Spatial accuracy and the physical sign of weak feedback remain unverified.

物体和接收体共用网距与坐标，不得重叠，预算按两者合计。法向取带符号坐标轴。
输入辐照度采用真空参考强度。移除接收体材料，在沿法向投影最小的一层格心
按每格面积累加有符号能流，区分直达、散射和干涉。另算仅有接收体、固定物体场
单向照射和全耦合三种情况。返回逐格吸收功率、接收体回返影响及物体吸收变化，
共边按各自体积分摊。可选外部探针观察全耦合场。穿面功率与体积吸收须分别解读，
未计电荷输运或仪器响应。加倍求积的功率变化以辐照度乘采样面积归一。
上述合成算例与独立体积分法仍有空间偏差，弱反馈符号未获物理验证。

## Matrix-free arrays / 矩阵自由求解与列读出

~~~python
from os_photonics import open3d
from os_photonics.utilities import guide
receiver = dict(normal=[0,0,1], irradiance_W_m2=1e6, columns=True, cells=[
    dict(ijk=[i,j,z], n=[1.5,.15]) for i in range(-4,4) for j in range(-4,5) for z in (2,3,4)])
out = open3d.detect(**guide("open3d")["example"], receiver=receiver, backend="fft")
print(out["status"], out["fine"]["linear_solves"])
print(list(zip(out["column_ijk"], out["fine"]["detection"]["column_received_W"])))
~~~

With NumPy and SciPy ≥1.12 select backend="fft" in solve or detect for up to
20 pitches per axis, 8000 combined cells and 26460 electric edges. This
retains the same outgoing Green tensor. Store three staggered components
by integer address plus component offset. For address span L along each
axis, padding to 2L+1 separates every signed offset. Each GMRES step
uses a 3×3 Fourier multiplier on this padded volume without constructing
an edge-by-edge matrix. Probes and requested rays use direct sums in batches.

Restart after 32 inner iterations. max_iterations (1–4096, default 256)
counts inner iterations per right-hand side. linear_rtol (default 1e−10)
controls relative Euclidean residual. Check linear_solves on both grids.
An exhausted solve missing its target forces unresolved regardless of
the quadrature score. Its fields and powers are diagnostic iterates.
Strong contrasts may need more iterations. Neither residuals nor
quadrature differences certify spatial accuracy.

On either backend, receiver.columns=True sums absorbed powers along
the normal, including gaps and recessed columns. column_ijk gives the
first occupied cell along the signed normal per column in transverse
site encounter order. column_received_W and column_one_way_W enter the
power drift test. The blank plane still samples only one front slice.

Run OPENBLAS_NUM_THREADS=1 python -I tests/open3d_fft.py. The synthetic
case above has 934 edges, 72 columns and 44.828 nW coupled absorption.
A separate touching, oblique complex-polarization case matches dense
edge real and imaginary parts to 2.88e−11 absolute. This compares two
implementations of the same lattice. Weak feedback sign remains open.

安装 NumPy 与 SciPy ≥1.12，指定 backend="fft" 可算每轴至多 20 格、
合计 8000 格和 26460 条电场边。按分量保留交错偏移，整数地址跨度
L 的轴补零至 2L+1，以三乘三傅里叶乘子实现无限网格张量的线性卷积。
不组装完整边矩阵。外部探针与指定方向分批直接求和。GMRES 每 32 步重启，
每个右端项总内迭代上限 max_iterations 默认 256，取 1 至 4096。
相对二范数残差 linear_rtol 默认 1e−10。两档求积均须检查 linear_solves，
未达到线性目标时只保留诊断迭代值，状态未决。

两种后端均可在接收体中启用 columns。按横向位置首次出现顺序，
沿指定法向汇总各列已占格的耦合及单向吸收，含缺格与后退列。
column_ijk 标注各列迎光方向的首格，列功率变化计入求积检查。
移除接收体后的穿面通量仍只取全局最前层。合成算例 934 边、72 列、
耦合吸收 44.828 nW。另一个共边斜入射复偏振算例与稠密解的电场
实虚分量差至多 2.88e−11。仅验证同网格实现，空间精度及弱反馈符号未决。

## Nonuniform lossy support and thermal feedback / 有限有损环境热反馈

~~~sh
python -I -m os_photonics --python-example open_heat | python -I -m os_photonics.open_heat
OPENBLAS_NUM_THREADS=1 python -I tests/open_heat.py
~~~

Use open_heat.solve with NumPy. Supply ijk in thermal node order for
all object, support and optional receiver cubes. Set receiver_start to
the first zero-based receiver index to include open3d detection controls
for the suffix. The finite support is part of the scattering object.
Every line uses the same geometry and its own open3d wavelength, direction,
polarization, irradiance_W_m2, optional probes and quadrature settings.
Give n at bath_K and dn_dK per cell per line, each real or [real,imag].
Indices vary linearly inside valid_K. Each line solves all material
returns together. Add incoherent line powers. Only coupled cell losses
heat the network, with unit thermalization.

Provide bath_W_K per node and links [i,j,W/K] with zero-based indices.
Every component needs a bath connection. Starting at the common bath,
solve the fixed conductance network with updated heat each iteration.
The maximum unrelaxed change must meet tolerance_K. Use relaxation in
(0,1] to update. Stop at max_iterations. temperature_K is the state used
for optics. target_K is the last thermal solve. residual_W gives net
outflow minus supplied heat at temperature_K. Check optical and thermal
diagnostics separately. No mechanical motion, infinite absorbing host,
thermal stability test or spatial accuracy guarantee.

按 ijk 顺序逐格输入有限支撑、物体与可选接收体，各谱线独立给出浴温复折射率和温度
斜率。光场共解全部回返，非相干逐线相加，联合损耗全部就地转热。热导单位 W/K，
连边按零基编号。温差未松弛残差及末次求积均需通过。合成 532 nm 例接收体温度
302.66908 K，另加 620 nm 后为 303.41398 K。测试单独消去热路节点并重新求解
合并体逐格吸收。此处为固定有限几何和指定热导，未核空间精度与微弱反馈符号。

### Array thermal readout / 阵列热反馈

Use `open_heat.solve(...,backend="fft",columns=True)` with receiver_start.
The FFT geometry and SciPy requirements above apply. Factor the fixed
sparse conductance matrix once. Set GMRES max_iterations and linear_rtol
inside each line. Top-level max_iterations counts thermal updates.
Check each line's linear_converged. The returned column_received_W and
column_one_way_W sum lines at the same trial temperature. Only the
joint powers enter the thermal circuit. Run
`OPENBLAS_NUM_THREADS=1 python -I tests/open_heat_fft.py`.

按光谱线设置线性迭代预算，外层另设热迭代预算。稀疏热导矩阵分解一次复用。
合成 145 格、675 条边，72 列接收 31.98688 nW，最高 303.48478 K。
逐列核对后层散热、前后温差和吸收之和。小模型与稠密求解对照。
这些结果仍限同一空间网格与指定热路。

## Larger volumes / 较大体积

~~~python
from itertools import product
from os_photonics import open3d
cells = [dict(ijk=list(p), n=[1.04,.005]) for p in product(range(20), repeat=3)]
out = open3d.solve(source="synthetic", wavelength_nm=532, pitch_nm=40,
                   nodes=32, backend="fft", cells=cells)
print(len(out["edge_E"]), out["max_change"], out["fine"]["linear_solves"])
~~~

On the FFT path, angular integration factors the edge sum into a z
transform shared across each latitude, followed by x and y factors for
each azimuth and the three distinct half-cell phases. This avoids a
ray-by-edge phase matrix for the spherical quadrature. The shallower
contour at large distances limits cosine growth at the cost of slower
quadrature convergence. Check both orders. Larger boxes can exhaust
the node budget, especially near the low end of the pitch range.

The synthetic cube above has 26,460 edges, fine relative residual
2.47e−11 and max_change 1.56e−5. Run
`OPENBLAS_NUM_THREADS=1 python -I tests/open3d_volume.py` for a 20×12×9
block with mirror-related exterior probes and a sparse oblique control
matching explicit angular summation to relative 1e−12. Spatial accuracy
and the sign of weak feedback remain unverified.

FFT 路径在同一纬圈共用 z 变换，再按方位叠加横向因子和各分量半格相位，
避免球面积分逐边逐方向构造相位矩阵。核半径超过 15 格时复路径下移系数
改为 8 除以半径，减少余弦增长，但求积收敛可能变慢。长跨度、小格距尤其
要查两阶结果。上例为合成立方体，26460 边，细阶相对残差 2.47e−11，
综合变化 1.56e−5。另测长方体镜像探针与稀疏斜入射逐方向求和。
空间精度及弱反馈符号仍未验证。
