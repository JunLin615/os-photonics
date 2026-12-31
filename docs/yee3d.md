# Finite vector transients / 三维瞬态场

Install NumPy. Run a synthetic conductive inclusion in a closed cavity.

~~~sh
python -I -m os_photonics --python-example yee3d | python -I -m os_photonics.yee3d
python -I tests/yee3d.py
~~~

Call yee3d.solve with a rectangular shape in cells along x,y,z, cubic
pitch_nm and courant = c dt / dx strictly between zero and 1/√3.
The origin is the low corner. All six walls are perfect electric conductors.
Fields start at zero. Vacuum surrounds distinct cells at zero-based ijk
with real epsilon_r >= 1, sigma_S_m >= 0 and vacuum permeability. Use
material data valid over the drive bandwidth. No optical constants
are inferred from a single complex index. The vacuum convention here uses
c = 299792458 m/s and μ₀ = 4π × 10⁻⁷ H/m.

Each drive supplies a real J_A_m2 array of length steps at times
(j+1/2) dt, j starting at zero. The current enters Ampère's law as −J.
Currents add. Supply axis x, y or z and the lower node ijk of the electric
edge. Tangential boundary drives and probes are excluded. A pulse can
leave static charge. Probes return E_V_m at times (j+1) dt. For save_fields
the final Cartesian component arrays use [component][x][y][z], E on edges
at steps dt and H on faces at (steps−1/2) dt. Component i of E shifts by
half a pitch along i, H by half a pitch along both other axes.

Use centred Ohmic current and the arithmetic mean of four adjacent cells
at each free edge. Each cell integrates σ times the sum over axes of the
mean squared midpoint E on its four parallel edges, times volume and dt.
dissipated_J assumes local Ohmic loss. work_J integrates −J·E with the
same midpoint. stored_J uses εE²/2 plus μ times the product of magnetic
samples bracketing E divided by two. This discrete invariant makes
balance_J sensitive to time staggering and material assignment. It cannot
test spatial accuracy. Vary resolution, time step and run length. A time
trace includes wall echoes. See the finite-time vacuum option below.

安装 NumPy 后按示例运行。以低角点为原点，xyz 等距立方格，六面理想导电壁。
真空中按零起算 ijk 指定非色散介电常数与电导率。Courant 数严格介于零与
1/√3。零初场，逐边输入半时间步实电流密度，按轴名和边起点定位，电流叠加，
脉冲可留静电荷。探针返回每步结束时的边电场。可选末场按分量、x、y、z 排列，
磁场落后半步，位于面心。每体元按平行四边的中点场平方平均积分欧姆损耗。
源功、焦耳损耗和交错储能的差额仅核算法，不能替代加密检查。时序含壁面
回波，短时开放选项见下，色散模型见下。

## Finite-time open vacuum / 有限时窗开放真空

Add vacuum_padding in cells on every side. The original shape and indices
still define the region of interest. Keep drives and probes off its tangential
boundaries. Allocate enough room before starting. Memory scales with the
product of the three padded dimensions. A pad of steps+1 always suffices.
For each drive let t be the zero-based first nonzero current sample (steps
for a dark drive). The distance in indices from its padded lower node to
each box wall must be at least steps−t+1. Otherwise the request is refused.

A pair of staggered curls can expand edge support by at most one index
per axis per step. This conservative condition keeps even the terminal
magnetic update away from the wall. Thus the finite record agrees with
the unbounded discrete lattice for zero initial fields. Compare with
larger padding in tests/yee3d.py. For long histories the required volume
can be impractical. This is not a compact absorbing boundary.

Saved fields are cropped to the original box. The global invariant includes
the surrounding vacuum. region_stored_J averages edge squares over the four
parallel edges in each cell and magnetic products over opposite faces.
outside_stored_J is the remainder, including reactive fields. It does not
measure asymptotic radiation or irreversible loss.

每侧添加 vacuum_padding 格真空，仍按原域编号并裁回末场。每步交错旋度
沿各轴最多扩展一个格号。首个非零样本序号为 t 的源边起点到各外壁至少
留 steps−t+1 格，包含末次磁场更新余量。不足则拒绝。零初场下保证有限
时窗内与无限离散格一致。内存随扩展后三维体积增长，长时需另用吸收边界。
域内按四条平行边及相对两面分配离散储能，域外差额含反应场，不能当作
远场辐射或不可逆耗散。

## Lorentz oscillators / 洛伦兹振子

Give each cell an optional lorentz list. For example a synthetic pole with
omega_rad_s=2.5e15, gamma_s_inv=4e13 and delta_epsilon=1.5 obeys

    P″ + γ P′ + ω₀² P = ε₀ Δε ω₀² E

Use positive angular frequency and strength, nonnegative damping and
epsilon_r for the instantaneous background. The implicit midpoint rule
couples each pole to its edge. Sum currents from all sharing cells with
one-quarter weights. Damping integrates γ P′²/(ε₀ Δε ω₀²) using midpoint
velocity. Each oscillator stores (P′² + ω₀² P²)/(2 ε₀ Δε ω₀²).
stored_J includes oscillator_J. Only ohmic_J and damping_J contribute to
dissipated_J. Fields alone cannot restart a dispersive solve. Check time
resolution against the poles separately from the Courant condition.
Run python -I tests/yee3d_material.py to compare the first step to an
independent linear system and lossless storage to damped neighbours.

可逐体元指定多个极点。背景介电常数表示瞬时项，频率用正角频率，强度
为正，阻尼非负。隐式中点法联立边电场与振子，共边四格各占四分之一。
总储能已含振子可逆储能，耗散只含欧姆损耗与阻尼。单存电磁场不足以续算。
需按极点时间尺度独立检验步长。上述测试含首步独立线性系统及无损储能对照。

## Compact open approximation / 紧凑开放近似

Instead of vacuum_padding set `absorber={"layers":7,"strength":12}`.
Extend each side by L layers of vacuum terminated by PEC. Add equal
electric and magnetic decay rates at their respective staggered sites,
summed over axes. At fractional depth u use strength × c u³/(L dx).
Both updates use midpoint damping. absorber_J integrates the two squared
midpoint fields times their respective vacuum coefficients and rates.
It enters balance_J separately from dissipated_J. Magnetic storage uses
the loss-free prediction of the next half step in its cross product.
Storage for fields scales as the padded volume independent of duration,
plus one time series per drive and probe and local pole states.

This isotropic graded layer reflects oblique waves and can disturb
reactive fields. Leave a vacuum gap and vary it, thickness, strength,
pitch and duration. The absorbed energy is an algorithm diagnostic.
In tests/yee3d_open.py the two-probe relative trace difference against
14 layers changes from 1.267 (closed) to 0.0468 and 0.00758 (3 and 7).
These differences do not bound the error against infinite space.

与真空外扩二选一。每侧 L 格等阻抗渐变层，按电磁各自交错位置取三次
衰减率，各轴相加。中点耗散 absorber_J 独立记账，不作材料热源或远场功率。
磁储能交叉项用无阻尼预测。场内存只随扩展体积增长，另存探针、源时序和
局部振子。斜入射仍反射，近场可能受扰。需改变真空间隔、层数、强度、
步长和时窗对照。上述合成探针差值仅比较有限厚度，不保证无限域精度。

## Infinite-lattice check / 无限格点频域对照

With either open option add wavelengths_nm=[420,600] and nodes=24.
The optional spectrum compares each probe's rectangular Fourier integral
(dt times sum with exp(+iωt), origin at zero) to an outgoing open3d
Green solve with the same current histories at half steps. Complex pairs
are real then imaginary in V s/m. Relative L2 uses the infinite result
across probes and is null for zero norm. Vary duration until transients
decay. Residual charge, undamped modes and spectral zeros can invalidate
this comparison. Check the absolute differences too.

Use Ω = 2 sin(ω dt/2)/dt for staggered curls and iJ/(ε₀ Ω) as impressed
polarization in electric-field units. Evaluate conductivity and Lorentz
susceptibilities at Ω/cos(ω dt/2) from their midpoint updates. The origin
shift to open3d puts voxel zero at the origin. Refine quadrature from
nodes to twice nodes. Limit to 640 distinct edges spanning ten pitches,
8–48 starting nodes, below Nyquist and 0.15 ≤ Ω dx/c ≤ 1.

两种开放选项可加波长列表。按实际交错时刻积分复探针及源，保持同一离散
材料、网格和时间差分符号，独立解无限格点出射格林函数。复数按实虚部，
单位 V s/m。相对差分母为零返回空。检查尾场、残余电荷、未衰减模式及
谱零点。tests/yee_spectrum.py 合成 200 步九层的两波长相对差约 0.00649
和 0.01296，含截窗和吸收边界影响，不能验证连续介质空间离散精度。

## Pulse heat history / 脉冲热源时序

Add heat with origin_m (bench coordinates of the low optical corner,
aligned axes), fractions in cells order (local instantaneous fraction
of Ohmic plus oscillator dissipation) and increasing positive end_steps
ending at steps. The first interval starts at zero. The returned heat.grid
bounds all declared material cells. Supply thermal properties throughout
this box including gaps, and pass heat.generation_history as a top-level
OS Physics argument. Each row holds interval mean W/m³ with x fastest.
Budget one dense thermal grid per interval. The solver excludes boundary
loss and reversible storage. Check decay after the pulse and refine the
time bins. Local equilibrium at optical time scales needs separate evidence.

按 cells 顺序指定就地转热比例 fractions，origin_m 为原光域低角点的台架
坐标，坐标轴平行同向。end_steps 从零后逐段给出结束步，末项等于总步数。
对全部材料格的最小包围盒按段输出体积平均热源，x 最快，每段需一份稠密
网格。空隙也需自行指定热物性。排除吸收边界耗散与可逆储能，另查尾场、
时间加密与热化模型。安装 Physics 92f75eb 后运行 tests/yee_heat.py 核对
合成绝热盒逐格转热和总储能，不能据此认定飞秒尺度局部热平衡成立。

## Resume across jobs / 跨作业续算

Use Python with the same complete JSON request and numerical environment
for every segment. Write to fresh binary files, keep the last good copy
until the next write closes successfully. Supply only trusted archives.

~~~python
from os_photonics.yee3d import advance
with open("first.npz","xb") as f:
    progress = advance(request,stop_step=12,output=f)
with open("first.npz","rb") as f:
    result = advance(request,resume=f)
~~~

An intermediate stop counts completed steps, strictly before the end.
Pass both resume and a separate output for further segments. The final
call returns the regular solve result including the entire probe history,
spectrum and heat when requested. Versioned NumPy archives store padded
fields, oscillator states, histories and cumulative losses. A request
digest guards against changing the discretization or source. Allow disk
for all six fields, loss volume and histories. Material coefficients
are rebuilt per job. Splitting in time limits job duration only.

每段使用完全相同的 JSON 输入和计算环境。仅加载可信存档，使用新的二进制
文件保存，写完后再替换旧档。中途停止步为已算步数，须小于总步数。续段
可同时传入旧档和新输出，末段省略停止步和输出，返回完整结果。存档含扩展
场、振子状态、历史和累计损耗，需预留磁盘，材料系数逐次重建。分时段只能
限制单次作业时长。tests/yee_restart.py 验证跨热源分段、脉冲和边界的精确续算。

Set block_x to a positive number of x planes to tile both curl sweeps
and energy diagnostics. Read one extra plane for x differences and
averages. Complete the magnetic sweep before the electric one. This
reduces temporary array sizes. Fields, coefficients, cumulative loss
and one component of midpoint E remain resident. Small tiles add loop
overhead and change rounding in energy reductions. Use the same block_x
on restart. tests/yee_restart.py compares full fields and thermal histories
at widths 1, 4 and 19 with an unblocked three-current solve.

block_x 为正整数，按 x 向分块计算两次旋度及能量，差分和平均多读一面。
先更新全域磁场再更新电场。缩小临时数组，场、系数、累计损耗和单个中点
电场分量仍常驻。小块增加循环开销且改变能量求和舍入。续算须保持分块宽度。

## Directional matching / 方向匹配

Use absorber={"method":"pml","layers":9,"strength":12} for a
convolutional perfectly matched layer around the vacuum box. The
default remains graded. For each partial derivative D in a curl,
stretch only its own coordinate using D + ψ, with
ψ′ = −a(ψ + D), a = strength × c u³/(L dx) at the target Yee site
and u the fractional depth along that axis. Use implicit midpoint
for ψ with D fixed at the incoming field time. The resulting
continuous coordinate stretch s/(s+a) matches propagating waves
at arbitrary incidence in the continuum. Memory arrays live in
boundary strips and are included in checkpoints. absorber_J now
integrates signed work of the equivalent magnetic and electric
currents against midpoint fields, including reversible exchanges.
Keep it separate from heat.

Finite thickness, PEC termination, discretization and grazing or
evanescent components still require convergence checks. For the
synthetic localized pulse in tests/yee_pml.py, 3 and 7 layers change
the relative trace difference against 14 PML layers from 0.0467 and
0.00773 (graded) to 0.0187 and 0.00312. With 9 PML layers, extending
200 to 400 steps changes relative differences against the infinite
lattice at 420 and 600 nm from 0.00539 and 0.00759 to 0.00182 and
0.00248. No uniform discrete reflection bound follows.

选择 pml 时，每个旋度偏导按自己的坐标拉伸，在目标交错点按轴取三次
剖面，隐式中点推进卷积记忆。连续真空理论对任意传播入射角匹配，有限
离散层仍需检查厚度、外壁、掠入射和倏逝成分。仅边带存记忆，续算档含
此状态。absorber_J 为等效电磁流对中点场所做有符号功，含可逆交换，不能
转热。上列局域脉冲对照包括截窗效应，不保证所有入射角的离散反射上界。

## Independent pulse train / 独立脉冲列

Optionally set heat.clock with increasing times_s (thermal interval
edges) and pulse_starts_s (starts of identical, nonoverlapping
single-pulse records in seconds). The clock must contain each entire
record. Integrate the piecewise constant optical heat bins by overlap,
using time relative to each start. Set generation to zero elsewhere.
The heat log and heat_J cover the train, single_pulse_J gives its unit
energy. Optical fields and work still describe one pulse. This assumes
fields have decayed between pulses and material properties are unchanged.
Refine thermal bins to resolve temperature peaks. Do not superpose
coherent excitations this way.

heat.clock 内用 times_s 给热学时间分段边界，pulse_starts_s 给每个相同脉冲
的开始秒数。要求记录完整、不重叠。按相对脉冲时间积分各段重合部分，
间隙补零。热源日志和 heat_J 对应全列，single_pulse_J 和光学结果对应单次。
仅适用场已衰减且材料不变的独立脉冲，峰温仍需热时钟加密。tests/yee_heat.py
用 Physics 6a50c6a 逐格核对合成双脉冲，第二次延迟十秒，保留飞秒段能量。

## Disk-backed slabs / 外存分块

Use disk=True with explicit block_x in solve or advance. Set TMPDIR to
local disk before starting Python. Temporary mappings hold E, H, three
midpoints, cell and edge coefficients, loss and absorber volumes (allow
roughly 18 doubles per padded voxel plus boundary state and staggering).
Coefficient averaging and checkpoint restore also run by slab. The OS
controls page residency. Allow RAM for material and pole lists, histories,
probe records, optional spectrum and JSON output. Keep save_fields=False
for large grids. Checkpoint files require separate space. Scratch is
disposable and disk I/O can dominate repeated sweeps.

启动前设置 TMPDIR 指向本地磁盘，使用 disk=True 和明确的 block_x。
扩展网格每格约需 18 个双精度数，另计吸收层、交错边界和续算文件。
场、系数、损耗和吸收状态临时映射，按块构造系数和恢复存档。操作系统
管理常驻页面，材料和振子列表、历史、频谱及 JSON 仍需内存，大网格
避免导出全场。tests/yee_restart.py 合成三源对照 PEC、渐变层与 PML，
同宽 3 时外存与内存完整结果一致，包括第 1、12、25 步分段续算。

## Temperature-dependent trains / 逐脉冲材料反馈

Install OS Physics locally. Pass a regular one-pulse solve request with
heat bins and **without** heat.clock to this Python entry. For one cell:

~~~python
from os_photonics.yee3d import train
pulse = dict(current_scale=1., cooling_s=[0.,1e-9])
out = train(request=case, reference_K=300., valid_K=[290.,500.],
            initial_K=[300.], pulses=[pulse,pulse],
            slopes=[dict(epsilon_r_K_inv=.01,sigma_S_m_K=500.)],
            thermal=dict(k_W_mK=1.,capacity_J_m3K=1e6,
                         faces={"x-":dict(temperature_K=300.)}),
            integrator="exponential")
~~~

The slopes follow optical cell order. At each pulse start add slope ×
(T − reference_K) to relative permittivity and conductivity (S/m).
Freeze them for the record, keeping Lorentz poles and thermal fractions
fixed. Scale all prescribed currents by current_scale and rerun Maxwell
from zero. Only use isolated pulses, checking residual stored_J and probe
tails before neglecting optical memory. The thermal grid spans the material
bounding box including holes. Supply initial_K and spatial thermal data in
x-fastest order. Use static OS Physics grid properties and optional faces
and contacts. The default integrator is backward_euler.

Each pulse returns optical, heating and optional cooling results. Integrate
thermal generation at optical bin endpoints. Start a separate clock at
the end of that record with zero optical power and relative cooling_s
times ([0.] skips cooling). Keep the final temperature for the next pulse.
An out-of-range thermal sample stops the sequence with
temperature_out_of_range. sampled_peak_K includes initial and all recorded
thermal states. Refine heat.end_steps and cooling times to test peaks.
No continuous peak bound or within-pulse feedback is implied.

本地另装 OS Physics。单脉冲输入须给 heat 分段并省略 clock。按光学材料顺序
给相对介电率和电导率对温度的斜率，脉冲开始按各格温差更新，脉冲内冻结，
洛伦兹极点及转热比例固定。统一缩放驱动电流，从零场重算，须用储能及探针
尾迹核实独立脉冲近似。热网格含材料包围盒内空缺，初温和空间热参数按 x
最快排列，使用静态热边界。热学按光学分段推进，再以记录终点为零时刻按
cooling_s 冷却（[0.] 跳过）。末温传下一脉冲，越界停止。采样峰温含初态，
须加密两种时间分段检查连续峰值。

tests/yee_train.py with Physics ad36bc7 compares synthetic three-pulse
heating (2.81705, 3.31224, 0.897087 fJ) and cooling with an independent
one-cell exponential recurrence. The sampled peak is 336.624 K.
A single 10 ns bin preserves first-pulse energy to 1e−12 relative yet
predicts 302.816 K versus 322.536 K at the resolved record end.
合成三脉冲与单格解析递推对照，并核对两格材料映射。首脉冲用 10 ns 平均
热源仍保留区间能量，但严重低估采样峰温。此结果不代表实测材料。

### Separate substrate grid / 独立基底网格

Pass substrate=dict(frame="bench", origin_m=[112.5e-9,75e-9,100e-9],
shape=[2,2,2], spacing_m=[50e-9,50e-9,100e-9]) to train for the
single voxel in tests/yee_train.py. This optional axis-aligned grid
uses its lower corner in the same frame as heat.origin_m. Give initial_K
and thermal fields, faces and contacts on the substrate. All optical
material voxels must be covered (fraction error at most 1e−12).
Assume uniform dissipation in each optical voxel and uniform temperature
in each thermal cell. Use the same sparse overlap fractions for returning
material_K in optical cell order and for splitting joules before dividing
by receiving volumes and durations. The optical record keeps its native
heat grid. Read received cell_J in heating.generation_history.optical.

可为 train 指定同一 bench 系下独立的轴对齐基底网格，原点为下角点。
初温、热参数、边界和接触均按基底网格提供，必须覆盖每个光学材料格。
光学格内均匀发热，热格内温度均匀。用同一稀疏交叠比例分配热量并回传
各材料均温。光学记录保留原网格，接收端另列逐格焦耳。上述错位合成例
热量按 1:3:1:3 分配（相对总能误差小于 1e−12），含接触热阻，第二脉冲
前均温从 301.75 K 升至 304.913 K，绝热总储能与两次输入相符。

## Offline plane spectra / 离线截面复场

~~~python
from os_photonics.yee3d import record, project
with open("planes.bin","xb") as stream:
    result = record(case, planes=[dict(axis="y",index=1)], output=stream)
with open("planes.bin","rb") as stream:
    maps = project(stream,wavelengths_nm=[450.,600.])
~~~

record performs a complete solve. Use a fresh binary file and keep it
only on success. For trusted local data only. The first NumPy .npy
array contains a JSON string with schema yee-planes-1, full request
(including drives), planes and dt_s. Then one float64 .npy per step
per plane, in that order, shape [4,nu,nv] with components Eu, Ev, Hu,
Hv. Allow 32 bytes per sampled cell per step plus headers. Planes span
the physical box at cell index + ½ pitch along the positive normal.
Axes (u,v,normal) are cyclic xyz. Average the four parallel E edges
and two H faces to each cell centre. Average consecutive E levels
(initially zero) to H time (j+½)dt. This filters high spatial and
temporal frequencies.

Reopen to change wavelengths without a new solve. project integrates
each finite record against exp(+i 2π f t) dt at strict positive
sub-Nyquist frequencies. E_V_s_m and H_A_s_m use [line][u or v
component][u index][v index][real,imaginary]. Storage in RAM scales
with planes times requested lines. flux_J integrates signed normal
Poynting over time and area. One-sided flux_J_Hz uses twice the real
part of the area integral of Ẽ × H̃* along the normal. This includes
interference and backward waves. It is an interpolated diagnostic,
without any separation of incident and scattered fields. Compare
time windows and spatial resolution independently.

record 从零场完整计算，使用新文件，仅保留成功结果。首个 .npy 含版本、
完整输入（含驱动）、平面及时间步长的 JSON 字符串。随后按时间步、平面
顺序写入四分量，每格每步 32 字节另计头部。仅加载可信档案。按正法向
格号取整片格心，(u,v,法向) 为 xyz 循环排列。四边电场、两面磁场各自
平均至格心，电场再平均到磁场半步，高频会衰减。可重新打开档案，在
正频率奈奎斯特限内任选波长，按初始零时刻正指数积分。输出依次按谱线、
切向分量、u、v、实虚对排列。通量有正负，单边谱含因子二，未分离入射、
散射和反向波。tests/yee_planes.py 三轴合成外存 PML 截面与逐步全场插值
及逆 FFT 的复场相对差小于 1e−13，补直流项后有符号通量满足 Parseval
对照。仍需单独检查插值、离散及时间窗。

### Segments and directional spectra / 分段与方向谱

~~~python
from os_photonics.yee3d import record, project, directions
planes = [dict(axis="z",index=1)]
with open("a.bin","xb") as a, open("start.npz","xb") as state:
    record(case, planes=planes, output=a, stop_step=5, checkpoint=state)
with open("b.bin","xb") as b, open("start.npz","rb") as state:
    result = record(case, planes=planes, output=b, resume=state)
with open("a.bin","rb") as a, open("b.bin","rb") as b:
    maps = project([a,b], wavelengths_nm=[600.])
split = directions(maps, index=1.)
~~~

Use separate new files and the same request, planes and environment.
Intermediate jobs take both resume and a fresh checkpoint. Schema
yee-planes-2 adds zero-based start (inclusive) and stop (exclusive).
Project requires all contiguous segments in order. The restored E level
enters the first midpoint of each segment. Old complete files still work.

Use a homogeneous isotropic lossless nonmagnetic region with the given
constant real index. The periodic window uses an orthonormal negative-sign
2D FFT in native order (cycles/m), referenced to the first sampled centre.
For each propagating bin let t be the transverse wavevector unit direction
(u at normal incidence), s = normal × t. E_V_s_m gives complex tangential
amplitudes in [s,t] order for both directions. Split using half the sum
or difference of E and (H × normal) divided by wave admittance
n/(μ₀c) times cosθ for s or secθ for t. bins_J_Hz and total_J_Hz are
positive magnitudes including area. Forward minus backward plus signed
unresolved_J_Hz reconstructs the line flux. Outside the strict propagating
mask (including grazing) directional arrays are placeholders of zero.
This continuum estimate on averaged samples is sensitive to finite windows,
aliasing, Yee dispersion and near grazing. It does not identify sources.

每段独立新文件，输入与截面不变，中间段同时读旧断点并写新断点。
新版头含从零起始的半开区间，必须按序给齐，恢复的电场参与首个中点。
仅对均匀无损非磁介质使用常数折射率。周期窗正交归一负指数二维 FFT，
以首格心为参考，空间频率单位周/米。取切向波矢单位向量 t（正入射取 u），
s 为法向叉乘 t，正反向切向电场均按 s、t 排列。双向通量取幅值，正减反
加未分离有符号项还原净通量。掠射及倏逝格点以掩码排除，零为占位。
连续介质近似仍受截窗、插值、混叠及数值色散影响。tests/yee_planes.py
三段合成 PML 记录与连续结果逐值一致，另用双向斜平面波核对两偏振与功率。

### Within-pulse feedback / 脉冲内材料更新

For train above add feedback=True and optionally sample_s=[1e-16,1e-15]
(increasing seconds strictly inside each pulse). Keep all heat.end_steps
as mandatory thermal boundaries. Extra samples subdivide the thermal
integration only. Each heat bin drives Physics with its own mean power,
including substrate overlap when present. Read pulse-relative times_s
and local-time thermal responses under pulses[].updates instead of
heating. sampled_peak_K includes extra samples and cooling. Refine
both clocks independently. The power hold still loses sub-bin detail.

At each internal boundary, refresh the next interval's conductivity
and permittivity from end_material_K, keeping displacement, pole
states and staggered H continuous. Probe E reports the post-switch
value. optical.cells lists starting properties and cumulative losses.
optical.changes lists subsequent properties and signed modulation_J
added to field storage (including the leapfrog magnetic cross term).
Balance uses drive plus modulation work. This ideal externally controlled
jump exchanges work with an unspecified reservoir. Only irreversible
dissipation times the specified fractions heats the grid. A validity
failure returns partial progress through the offending bin. The
stationary Green comparison is unavailable for changing materials.

train 增加 feedback=True，每个热源段末由格温重建下一段电导率和介电率。
可给每脉冲内额外严格递增时刻 sample_s（秒），保留全部热源段边界。
updates 含脉冲相对时刻和从本段零点起的热响应，采样峰温含额外点及冷却。
热源按段均值保持，两种时钟均需加密。跳变时电位移、极点状态与交错磁场
连续，探针取跳后电场。cells 给起始物性和累计损耗，changes 列后续物性。
外部调制功含磁交叉项，参与收支，不转热。仅耗散按比例加热。越界时返回
截至该段的部分结果。不适用定常格林对照。介质瞬时响应与局部热平衡需另证。

tests/yee_train.py (Physics 51155b9) checks a two-step analytic switch,
constant-law Lorentz fields on disk and a one-cell exponential recurrence.
Synthetic first-pulse heating changes from 2.81705 to 3.10799 fJ and the
three-pulse sampled peak from 336.624 to 340.585 K with feedback.
合成两步解析跳变、恒物性外存色散场和逐段解析温升已比对，非实测。

### Source resolution / 段内热源

With train feedback=True, pass increasing integer source_steps inside
the record to subdivide heat.end_steps for source integration only.
At each new endpoint Physics sees a new mean irreversible power. Only
original internal end_steps switch materials. sample_s still samples a
held source. Inspect heat_J and sampled_peak_K independently.

热源细分按步号与原分段取并集，不改变材料更新时刻。任一子段温度越界
即停止。用 python -BI tests/yee_sources.py 复算合成快速散热单格对照。
同为 2.81371 fJ，整段均值和逐步供热的采样峰温分别为 307.850 和
316.175 K。解析热递推只验证所选离散源，未证连续峰温或材料可实现性。

### Thermal dispersion / 温变极点

In train, each slopes row may also specify lorentz in the same pole order
and with the same keys as the material. Values are additive slopes per
kelvin from reference_K. Keep frequency and strength positive and damping
nonnegative. Each switch preserves polarization P and its velocity V.
With S = ε₀ Δε ω² the jump in (V² + ω² P²)/(2 S) enters modulation_J,
weighted by the edge volume share. Damping heats only during integration.

温度斜率按原极点次序给出，每开尔文的绝对增量。省略 lorentz 表示极点固定。
换段保持极化及其速度，储能跳变计入外部调制功。合成两步解析核对
python -BI tests/yee_poles.py 得调制功 4.20144e−19 J、热量 7.17000e−16 J、
采样峰温 305.736 K，另查双极点收支。实际材料温变关系需外部依据。

### Absolute thermal tables / 温变材料表

In train, replace any one slopes entry by a source string and table array
in the same object. Each row gives temperature_K, epsilon_r, sigma_S_m and
the same ordered lorentz poles as the cell, with absolute parameters.
Include the exact reference cell at reference_K. Use increasing positive
kelvin knots spanning valid_K. Parameters interpolate linearly between
knots on the material clock, keeping each pole identity through crossings.
No extrapolation or change of pole count. Inspect material_tables and
each pulse's initial_cells, then optical.changes for within-pulse jumps.

可逐格混用斜率和绝对材料表。表项含 source、table，每行给温度和上述全部
绝对参数，按固定极点顺序逐段线性插值。温度严格递增并覆盖有效区间，必须
包含与输入材料相同的参考点。运行 python -BI tests/yee_table.py 联用
Physics a403e35a8b0c92edafcd54cd4e042b11e58c1270。合成两步算例首段升温
4.544 K，跨过 301 K 转折，调制功约 −4.248 fJ，另核对等效跳变电场。
采样峰值不能保证连续峰值，表格来源和拟合误差由调用方核实。

### Conditional peak over continuous time / 连续时间条件峰温界

Pass peak_limit to train with or without feedback, for example

    dict(source="synthetic endpoint assumption",sample_error_K=.01,max_K=500.)

Assume every computed thermal sample in every cell is within sample_error_K
of the continuous time solution of the **same** finite network with the
recorded piecewise constant sources. Justify this separately. Use fixed
conductivities, positive capacities, passive links and insulated faces or
constant temperature or convection baths. At a hottest node above the
hottest bath, conduction and bath exchange cannot increase temperature.
On each interval bound the peak by the larger of that bath and the
starting sampled maximum plus its error, then add duration times the
largest nonnegative generation / volumetric capacity ratio. Use zero
generation for cooling. peak_upper_K covers one pulse and its cooling.
conditional_peak.range_K starts at the sampled maximum minus its error
and ends at the largest interval cap. Pass requires the upper endpoint
at or below max_K. Fail requires the lower endpoint above it. Otherwise
retain unresolved. Incomplete trains carry no overall decision.

This does not certify the integrator, rounding, optical feedback, material
laws, heat binning or spatial discretization. A hot bath can make the bound
loose. See tests/yee_peak.py with OS Physics.

给出所有单元各采样时刻的统一误差假设及来源。仅对相同热网格、相同分段
恒定体热源的连续时间解成立。固定导热系数，允许绝热、恒温或定常对流。
当最热节点超过全部热浴时，导热和换热不能使该节点升温。每段以起始采样
最大值加误差和最热浴温中较高者为基准，另加段长乘最大非负体热源与体热容
之比。冷却段热源取零。全程上界不超门限才通过，采样峰值减误差超限则失败，
其余未决。未完成序列不给总判定。未证明采样误差、源分段或空间离散误差。

### Spatial source uncertainty / 空间热源误差

With peak_limit, pass train a spatial_error dictionary containing a
nonempty source and two arrays, each with one row per pulse. Give
absolute generation density error limits in W/m³ throughout that
pulse. voxel_W_m3 follows request.cells order after thermalization.
grid_W_m3 is an additional error on the thermal grid, x fastest.
Use zeros for absent terms. The first array is transferred with the
same positive overlap fractions and volume ratio as optical heating.
The second can include independently estimated registration residuals.

For the same passive thermal network, initial state and baths, the
absolute temperature difference at a worst node grows no faster than
the largest combined density error divided locally by volumetric
capacity. Integrate this bound for each pulse, retaining it on cooling.
The cumulative_K budget widens both endpoints of nominal_range_K before
the decision. Individual peak_upper_K values still describe nominal
forcing. The bounds must already cover changes to generation from hot
optical feedback. This does not estimate that change or cover errors
in conductance, capacity or bath temperature.

每脉冲给出全时段有效的逐光学体素和逐热格附加体热源绝对误差，
包含热态重算导致的源变化。按实际交叠转移后，逐格除体热容取最大值，
乘脉宽累加，冷却不扣减。仅总判定扩展上下界，各脉冲原峰温上界仍按
标称源。tests/yee_spatial.py 用错位格和两次脉冲核对 3 K 与累计 5 K
的假设预算，不能据此推断实机误差。

### Hot pulse spectra / 热态脉冲读谱

    options = dict(wavelengths_nm=[400, 2000/3], gates=[[0,80],[0,10],[10,80]])
    trace = yee3d.probe_spectrum(optical=run["optical"], **options)

Use any completed solve with probes, or pass probe_readout=options
to train for each pulse, including feedback=True. The default gate
uses the whole record. Gates are zero-based half-open sample indices.
At index j use the recorded E after any material switch at (j+1)dt.
Sum E exp(+iωt) dt from that pulse's own time origin. Each line returns
[real,imaginary] in V s/m in probe order. Keep sub-Nyquist frequencies.
Read overlapping gates independently. These windowed spectra include
transient mixing and boundary returns. They provide neither stationary
Green functions nor power normalized transfer coefficients.

脉冲内热反馈可直接计算任意亚奈奎斯特频率复谱。每个脉冲起点为相位零点，
分窗不重置时钟。按从零编号的左闭右开样本区间读出，单位 V s/m。
未计脉冲之间的相位关系。tests/yee_readout.py 核对解析正余弦和热态双探针
两条谱线，分窗复数相加与整段逆 FFT 比较。稳态格林对照仍限固定介质。

### In-memory hot planes / 热态整面接收

~~~python
from os_photonics import yee3d
# case has at least 12 steps and a z extent of at least 4 cells
options = dict(planes=[dict(axis="z",index=3)], wavelengths_nm=[450.,600.],
               gates=[[0,12],[0,2],[2,12]])
request = dict(case,plane_readout=options)
maps = yee3d.solve(**request)["plane_spectrum"]["gates"][0]
# Only in a uniform vacuum receiver region
split = yee3d.directions(maps,index=1.)
# With thermal options as above
hot = yee3d.train(request=request,feedback=True,**thermal_options)
maps = hot["pulses"][0]["optical"]["plane_spectrum"]["gates"][0]
~~~

Pass plane_readout in the solve JSON or the train optical request. Keep
the original inputs with the result. Each complete pulse reports a project
map per gate with just source and geometry in request. Use the same plane
positions, units, signs and array axes as the offline projection. Each
half-open gate contains midpoint samples (j+½)dt relative to pulse start.
Omit gates for the entire pulse. Average E within each step using its own
material, ending before any switch and starting the next step after it.
Complex integrals add over disjoint partitions. Spectral flux generally
does not, due to interference. Signed time-integrated flux does add.
A material jump can mix frequencies. Use directions only on stationary,
homogeneous lossless receiver regions. No incident subtraction is implied.

Budget four complex arrays per plane, gate and line plus output conversion.
Use advance for fixed-material checkpoints including the accumulators, or
record without plane_readout for fixed-material raw archives.

在 solve 或 train 的光学输入中给 plane_readout。保存原始输入，返回的
request 仅保留来源与几何、步数。每个完整脉冲按半开区间分窗，不给则取
整段。沿用离线截面位置、单位与符号。以脉冲起点为相位零点，取半步磁场
及同一步两端电场均值。切换步末取跳变前值，下一步初取跳变后值。分段
复场及有符号时域能量可相加，谱通量含干涉项。仅在定常均匀无损区做方向
分解，未扣入射。每截面每窗每谱线需四张复数图及输出转换内存，定常材料可用
advance 保存断点。tests/yee_plane_hot.py 联用 OS Physics e719253b，三轴冷态与外存一致。
合成两脉冲以四边探针和电位移连续独立核对切换前后两条谱线，z 截面
有符号能量分别为 4.489 和 2.196 fJ。此为离散插值诊断，非实测。

### Two electric source sheets / 双向电流片

~~~python
from os_photonics.yee3d import sheet_drives
geometry = dict(shape=[6,7,8],pitch_nm=40,courant=.5,steps=60)
line = dict(wavelength_nm=600.,angle_deg=20.,azimuth_deg=30.,
            forward_V_m=[[1,.3],[.1,-.5]],backward_V_m=[[0,-.4],[.3,.8]])
drives = sheet_drives(**geometry,axis="z",indices=[2,4],lines=[line])
~~~

Use the returned drives in solve or train with the same geometry. Specify
two interior **node** planes, ordered along the positive normal. Each
line targets two independent outgoing tangential peak E phasors (s,t)
in infinite continuous vacuum, real/imaginary pairs at time zero. In
the cyclic u,v frame, t points along azimuth from u toward v and s is
normal cross t. Both directions have the same transverse wavevector.
Use angle from each propagation normal. Reference forward at the upper
sheet and backward at the lower, both at transverse origin.

Each sheet emits −K/(2Y) to both sides, with surface current K and
admittance Y as in directions. Superpose the waves after propagation
between sheets. Change spacing if the absolute sine of the normal phase
advance is below 1e−12. Nearby spacings can amplify cancellation errors.
Sample K/pitch at staggered edge centres and half steps. Optional window
multiplies the summed real currents at each step. Drive memory scales
with sheet area times duration. Finite aperture, start and stop, window,
grid dispersion, boundaries and scatterers alter the realized waves.
Check empty and loaded runs. This is a prescribed source with no
enforced incoming field or one-way boundary.

以正法向递增的两张内部节点面为源。每谱线按 s、t 给切向峰值复电场实虚对，
方位角从 u 朝 v 量取，t 沿此方向，s 为正法向叉乘 t。正反波横向波矢相同，
极角相对各自传播法线。相位零点取时间零、横向原点，正向参考上片，反向
参考下片。按无限连续真空分解双片电流，近半波间隔可能病态。实际在交错
边心半步注入，window 可逐步乘实数窗。有限孔径、时窗及散射会改变实场，
不保证单向。tests/yee_plane_source.py 合成双谱三轴反解两侧偏振，另验有限
格两面净通量方向与离散收支。不能据此确认实物照明精度。

### Hot checkpoints and streamed replay / 热态断点与流式重读

~~~python
from os_photonics.yee3d import train, project_train
# args includes feedback=True and request.plane_readout, with > 2 steps
with open("first.npy","wb") as a, open("hot.npz","wb") as out:
    paused = train(**args,stop_at=(0,2),output=out,plane_stream=a)
if paused["status"] == "paused":
    with open("rest.npy","wb") as b, open("hot.npz","rb") as saved:
        result = train(**args,resume=saved,plane_stream=b)
    if result["status"] == "computed":
        with open("first.npy","rb") as a, open("rest.npy","rb") as b:
            for pulse in project_train([a,b],readouts=dict(
                    blue=dict(wavelengths_nm=[450.]),
                    early=dict(wavelengths_nm=[525.,600.],gates=[[0,2]]))):
                print(pulse["pulse_index"],pulse["readouts"]["blue"]["gates"][0]["planes"][0]["flux_J"])
~~~

Use the same JSON-compatible inputs throughout. Stop inside a pulse at a
zero-based pulse index and a completed step count in [1, steps−1]. For
intermediate jobs supply both a seekable input and a separate new output.
The train checkpoint (yee3d-train-1) stores the optical state, receiver
sums, temperature and result history including prior pulses. Large
save_fields outputs therefore increase checkpoint size and JSON memory.
The last switched coefficients are restored without another displacement
jump, even if the heat source has since advanced on a finer clock.

Optional plane_stream writes a fresh binary segment per job. The first
NPY scalar is a JSON header (yee-train-planes-1) giving schedule and
half-open absolute optical step range excluding cooling. Then one float64
array per step and plane follows the record conventions. Stream all
segments in order. Exhaust the iterator to check completeness. Each
pulse resets the phase clock and yields its own named gate maps with a
shared schedule. Additional readouts reuse samples in one pass, keeping
only the current pulse's accumulators and output in the reader. Changing
illumination or material needs a new simulation. Discard partial files
after failure. These archives contain input designs and assume trusted
storage.

反馈模式下固定整份可序列化输入。stop_at 依次为从零计的脉冲序号与脉冲内
已走步数（至少一步，未到末步）。中段同时读可定位的旧断点、写新断点。
保存场、接收累积、温度及此前结果，导出全场将增加断点与 JSON 内存。
恢复最近切换的系数，不重复改变电位移。可选 plane_stream 每段写新文件，
首项为含完整工况、跳过冷却的全局半开步区间的 JSON，随后按步、截面依次
写与 record 同约定的数组。按序读完才能检查完整性，失败时弃用残档。
每脉冲独立相位，一遍流读多组谱窗，仅累积当前脉冲。改变入射或介质须重算。
tests/yee_train_restart.py 以合成双脉冲、色散、PML、分块外存及更细热源时钟
七次暂停，续算全结果对照连续解，独立核对绝热热容收支，换谱窗重读对照重算。

### Custom mode receivers / 自定义多模接收

~~~python
from os_photonics.yee_modes import receive, transfer
# gate from plane_spectrum.gates, project, or one project_train readout
# first plane normal z, shape 4 by 5 in x,y
x = [[[1,0]]*5]*4
zero = [[[0,0]]*5]*4
modes = dict(launch=dict(plane=0,direction="forward",E=[x,zero]),
             return_y=dict(plane=0,direction="backward",E=[zero,x]))
data = receive(maps=gate,index=1.,modes=modes)
ratios = transfer(signal=data,reference=data,incident="launch",floor=0.)
~~~

Use the homogeneous lossless domain and periodic FFT aperture of directions.
Each named E is an arbitrarily scaled complex tangential spatial template
on that plane, [2,nu,nv,2] in cyclic axes with real/imaginary pairs.
Optionally prepend a wavelength dimension. Zero pixels can shape a window.
Keep the phase of each template. In propagating s,t bins multiply E by
pitch in metres times sqrt(2Y) for positive-frequency pulse transforms,
or sqrt(Y/2) for peak phasors. Normalize each template to unit norm there.
With phasor=True supply colocated E_V_m and H_A_m in place of E_V_s_m
and H_A_s_m using the same shapes, exp(−iωt), spatial origin and basis.

The conjugated unit template dotted into the directional wave gives
amplitude. Its squared modulus gives power in W or spectral energy
in J/Hz. Overlapping channels are alternative observations. Do not add
their powers. Each direction reports a least-squares span projection,
orthogonal remainder, and singular values for requested channels.
Dependent modes have no unique coefficient. The signed nonpropagating
term stays separate. Budget one gate of spectral maps plus one plane
and line of templates and dense least-squares workspace.

Normalize each study separately with the corresponding matched incident
wave, optionally from an independent empty run. Match exact wavelengths.
Missing or weak references at or below floor in the study unit give no
ratio. Compare dimensionless complex ratios across domains only after
matching source, mode phases, planes, and gates. A ratio can exceed one
with multiple drives or a weak reference. A finite pulse may still include
transients. Keep inputs with results to reproduce template and phase choices.

限同一均匀无损介质、周期窗和传播谱。模板按截面循环切向轴、两维网格、
实虚对排列，可在最前加谱线维，零值可定义接收窗。保留模板相位，按导纳
加权归一。脉冲正频复谱取两倍通量，峰值相量取半倍。后者给 phasor=True
并换成同位置的 E_V_m、H_A_m。重叠模逐项匹配功率不可相加，每方向另报
子空间捕获、余量和奇异值，线性相关时不报唯一系数。非传播有符号项另列。
逐窗流读，仅需当前窗组及单截面单谱线模板、最小二乘工作区。分别用同域
入射参考按相同波长归一，参考缺失或功率不超过 floor 不给比值。核对源、
参考面、窗与相位后比较无量纲复比值，保留原始输入。tests/yee_modes.py
以合成正反波、整周期实载波和 Yee 原始流复核。多源下比值可超过一。

### Ordered local materials / 三维局部材料

~~~python
from os_photonics.yee_geometry import build, spectrum
grid = dict(shape=[5,6,7],pitch_nm=50)
glass = dict(source="synthetic",valid_nm=[400,800],epsilon_r=2.25,sigma_S_m=0.)
body = dict(kind="cylinder",center_nm=[125,150,175],size_nm=[150,180,200],material="g")
hole = dict(body,kind="ellipsoid",size_nm=[100,80,75],material=None)
geometry = build(**grid,materials={"g":glass},regions=[body,hole],samples=4)
lines = spectrum(geometry=geometry,wavelengths_nm=[550,850])
# Pass **grid, cells=geometry["cells"] and a source label to solve.
~~~

Use nm from the lower grid corner and full local xyz sizes. Optional rotation
is a proper orthogonal matrix with local axes as columns. A box uses
half-open intervals, an ellipsoid includes its surface, a cylinder has an
elliptical cross section with included rim and half-open local z. Last hit
wins at each midpoint, null cuts vacuum. Outside the box is discarded.
Budget samples cubed per intersected voxel. Thin structures can disappear.
Refine both samples and grid before interpreting the volume or fields.

Report occupied volume by material. Fractions align with cells and exclude
vacuum. Approximate each voxel by an arithmetic volume average of local
isotropic susceptibility, conductivity and individual Lorentz strengths.
Use solve's pole format. This assumes a common electric field in the voxel
and loses interface orientation. It cannot recover tensor boundary
conditions or per-constituent heating from aggregate cell energy.

Keep the build result with the study. The occupied materials' common
valid_nm is caller-declared. Empty or disjoint sets give null. Spectrum
reports continuous exp(−iωt) relative permittivity including conductivity
in cell order, with unsupported lines and undamped singularities flagged.
A broadband solve does not enforce this band or remove time-step dispersion.

以网格下角为原点，长度为 nm，给局部全宽，旋转矩阵各列为局部轴。
长方体各轴和椭圆柱轴向左闭右开，椭球面、柱侧面包含边界。按顺序覆盖
每个体元内 samples 三次方个中点，空值挖去，格外裁去。分别细化采样和
网格，薄层可能漏采。逐材料体积和逐格非真空份额按实际覆盖报告。局部
各向同性、同电场近似下按体积平均极化率、电导和各极点强度，不能保留
界面张量或从总热耗推断各成分发热。随算例保存几何清单及来源。共同有效
波段由实际占用材料声明，无材料或不相交时为空。连续频域复介电常数
含电导，按格序给出，越界及无阻尼奇点单列。宽带时域仍需核对带外激励和
步长色散。tests/yee_geometry.py 核对合成旋转双材料、解析共振、手工赋值
全场和挖孔体积。

## Open lattice comparison / 开放频域对照

With NumPy and one installed package, use

```sh
python -I -m os_photonics.workflow --frequency-example > both.json
OPENBLAS_NUM_THREADS=1 python -I -m os_photonics.workflow < both.json
```

workflow.pulse_example(frequency=True) extends the [cavity job](workflow.md)
with yee_frequency.solve. For each vacuum wavelength the same solids supply
the continuous complex permittivity. [open3d](open3d.md) uses its passive
square root and illuminates the object on an infinite lattice. A unit peak
electric phasor (1 V/m) has zero incident phase at cell 0,0,0, a half pitch
from each geometry boundary. Cartesian cells, cyclic transverse axes and
plane cell index match the transient grid. Each probe must be empty.
Use at most 256 cells across the full plane and fixed spatial templates
for plane 0. Z0H is converted to A/m. The periodic receiver projection
on this finite window can mix angular components. The solver itself has
open boundaries. Use yee_frequency.lines to iterate one line at a time
and fields=True for fine incident and total complex maps. Set floor in W.

Each coarse and fine ratio divides by the matching incident mode at that
plane. Optional pulse is a separately normalized yee_modes.transfer result.
Match mode templates, registration, source and reference choices yourself.
pulse_minus_open subtracts dimensionless complex ratios by wavelength
and channel name. Unavailable channels give null or a reason. Always check
status even when an amplitude is available. max_change is a solver diagnostic,
not a modal error bound. The example deliberately contrasts a finite cavity
impulse with a plane wave. Differences include boundary, drive, gate and
discretization effects. At 12 vs 24 nodes and rtol 0.001, 450 nm lies outside
the supplied material band, 550 nm meets the internal check and 600 nm remains
unresolved (#1990). No grid convergence or measured validation is implied.

上例把相同几何的被动复折射率送入无限格点频域求解。峰值入射电场
1 V/m，零相位在首体元中心，距三轴起点各半格。接收面限 256 个空体元，
采用相同循环轴和固定模式模板，有限窗周期投影可能混角。lines 逐波长输出，
fields=True 保留细算的入射和总复场。每次以同面入射模归一，门限单位 W。
脉冲另作归一，按波长和通道名求复差。请另核配准、模式、驱动和边界。
算例腔体脉冲与开放平面波条件不同，复差不能直接当数值误差。450 nm 超材料域，
550 nm 满足内部判据，600 nm 仍未决。读取振幅时须同时检查状态。

## Finite current comparison / 有限电流同源对照

With NumPy installed, run from any directory

```sh
python -I -m os_photonics.yee_current --example > sheet.json
OPENBLAS_NUM_THREADS=1 python -I -m os_photonics.yee_current < sheet.json
```

Use `yee_current.solve(**yee_current.example())` or supply a new request.
Set method to open, pulse or both (default). Pass the same finite drives as
yee3d.solve, including the output of sheet_drives. The real J_A_m2 samples
at each edge include all spatial and temporal tapering. Supply shape,
pitch_nm, cells and valid_nm from yee_geometry.build or provide these
directly. Use a common vacuum wavelength band for all constitutive data.
The source label should identify the input provenance. Each voxel accepts
scalar or real symmetric 3×3 epsilon_r and sigma_S_m in global xyz axes,
with minimum eigenvalues 1 and 0 respectively. Isotropic Lorentz poles
may coexist with both tensors. Each corner contributes one eighth of
the constitutive quadratic form on its three incident edges. This preserves
the scalar four-cell edge average. The pulse solver inverts the coupled
electric mass including midpoint loss and pole response. cell_dissipated_J
integrates Ohmic and oscillator loss in input order over the record.

Use planes in vacuum and fixed yee_modes templates, one common incident
name and a floor in J/Hz. fields=true returns [empty, loaded] maps.
Both calculations integrate J at (m+½)dt from pulse start against
exp(+iωt)dt. For a vacuum wavelength λ, let ω=2πc/λ and θ=ωdt/2.
The infinite solver uses Ω=2sin(θ)/dt for the curl equations,
Ω/cos(θ) for midpoint materials and iJ/(ε₀Ω) for the impressed moment.
Both solvers centre E and H on the same voxel centres and half steps,
so the harmonic E receiver includes cos(θ). The empty reference includes
finite aperture diffraction. Every channel divides by the same empty
incident mode in its own solve. A ratio above unity can result from
redistribution. Check absolute reference and signal channels as well.

The source record and spatial receiver windows match. The transient
record ends at steps, while the outgoing lattice includes the full decay.
Inspect pulse_minus_open, vary absorber and record length, and check
fine_minus_coarse (nodes vs twice nodes). These differences are diagnostics.
Computed means a value is available. Grid convergence and physical accuracy
require separate evidence. The synthetic example at 550 and 600 nm gives
x transfer differences of magnitude about 0.00069 and 0.00073. The earlier
600 nm cavity comparison above remains unresolved. The dense material
solve supports 640 edges. For open, require 8–48 nodes, 0.15 ≤ ΩΔx/c ≤ 1,
at most 2048 source and material edges spanning 20 pitches per axis,
and 21 pitches including the receiver. Use separate wavelength batches
to limit retained field sizes.

用上例生成可改写的 JSON。method 选 open、pulse 或默认 both。两法直接
共用 yee3d 的有限边电流序列（含面源及加窗），从脉冲起点计时，电流在
半步取样。shape、pitch_nm、cells、valid_nm 可由 yee_geometry.build
提供，也可直接输入。各体元允许全局 xyz 下实对称介电张量和电导率张量，
最小本征值分别不低于 1 和 0，可加各向同性洛伦兹极点。八个角点各取
三条边的二次型等权组装，时域解耦合质量矩阵。cell_dissipated_J 按体元
次序给出记录期间的欧姆及振子耗散。频域使用离散角频率及中点材料响应，
电场乘半步余弦，电磁场在相同体元中心与半步配准。真空接收面、固定模式、
相位原点和空间窗共用，各法用自身空场入射模归一，floor 单位 J/Hz。
fields=true 保留空场和样品场。源时间窗一致，接收时域有截断，无限格点
计入完整衰减。请改变吸收层、记录长度与积分节点检查复差，复差并非误差界。
新合成输入不改变旧例 600 nm 未决状态。稠密材料上限 640 条边，频域
源和材料合计最多 2048 条边，各轴跨度 20 格，含接收窗 21 格。

### Crystal orientation in solids / 实体晶轴

For `yee_geometry.tensors`, use the build arguments with scalar or symmetric
matrix epsilon_r and sigma_S_m in material coordinates. An optional proper
rotation material_rotation on each region takes material axes into the
solid. Its usual rotation takes solid axes into bench xyz. Both default to
identity. With R their ordered product (solid rotation on the left), use
R A Rᵀ for each tensor. Last-hit samples separate different orientations
of the same material before volume averaging with vacuum. A diagonal
roundoff correction restores the passive boundary if a rotated positive
sum falls below it numerically. Scalar Lorentz strengths scale with
occupied fraction. This is a voxel average, with no interface-field
correction. Use the resulting matrices with yee_current, keeping build
and spectrum for scalar studies.

```python
from os_photonics import yee_geometry, yee_current
case = yee_current.example()
crystal = dict(source="synthetic", valid_nm=[500,700], sigma_S_m=0,
               epsilon_r=[[3,0,0],[0,2,0],[0,0,1.5]])
c = 2**-.5
region = dict(kind="box", center_nm=[75,75,175], size_nm=[50]*3,
              material="a", material_rotation=[[c,-c,0],[c,c,0],[0,0,1]])
grid = yee_geometry.tensors(shape=case["shape"], pitch_nm=case["pitch_nm"],
                            materials={"a":crystal}, regions=[region], samples=4)
case.update(cells=grid["cells"], valid_nm=grid["valid_nm"])
result = yee_current.solve(**case)
```

tensors 沿用 build 参数，材料坐标下的介电及电导率可用标量或实对称矩阵。
每个区域的 material_rotation 将晶轴映到实体坐标，再经 rotation 转入
台架坐标。后写覆盖后，区分同种材料的不同取向，连同真空按体积分数
平均，标量洛伦兹强度按占比分配。若旋转求和的舍入误差使本征值越过
被动边界，对角线作浮点修正。尚无界面场修正。矩阵输出交给 yee_current，
原 build 和 spectrum 继续用于标量。

### Matrix-free currents and finite observation / 矩阵自由电流与有限接收

With NumPy and SciPy ≥1.12, use `backend="fft"` for either method in
`yee_current.solve`. The dense limits above still apply to the default
backend. FFT assembles neither the material matrix nor the interaction
matrix. It gathers the three edge values at each corner, multiplies by
the local tensor and sums back to shared edges. The transient mass step
uses CG. The infinite lattice uses restarted GMRES with zero-padded dyadic
convolution on the union of source, material and observation edges. The
20-pitch source/material span and common 21-pitch span including receivers
still apply. The padded grid can cost more than a dense solve for a few
distant edges. Set linear_rtol (default 1e-10) and max_iterations (200
per solve). Failed frequency iterations retain diagnostics with unresolved
status. A failed transient correction raises ArithmeticError before the
next step. These residuals measure linear solves only.

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.yee_current --example | python -c '
import json,sys
a=json.load(sys.stdin)
for d in a["drives"]:
    d["J_A_m2"]=d["J_A_m2"][10:28]
a.update(backend="fft",steps=18,gate=[6,17],contour_samples=64,
         absorber=dict(vacuum_padding=19),rays=[[0,0,1]])
json.dump(a,sys.stdout)' | python -BI -m os_photonics.yee_current
```

gate is a half-open pair of step indices, defaulting to all recorded
steps. It applies to the pulse receiver and optional window result.
cell_dissipated_J still covers the entire transient. For short records
vacuum_padding > steps keeps all edges isolated from terminal walls.
Otherwise use the absorber above and check boundary sensitivity.

Set contour_samples N even and at least twice steps to compute window.
On the discrete frequency circle evaluate the complete current history
and outgoing response at ωdt = 2πj/N + 22i/N. Sum the inverse transform
directly against the requested half-step Fourier weights over the gate.
The negative frequencies follow by conjugacy of real fields. Each
wrapped period has factor exp(-22), with no guaranteed relative bound
near cancellations. Cost is N/2+1 extra solves at twice nodes. Increase
nodes and N separately and inspect pulse_minus_window. This uses the
supplied constitutive law throughout the discrete spectrum, so a finite
gate can mix frequencies outside valid_nm. Band checks concern reported
wavelengths only. The original fine, coarse and pulse_minus_open retain
the infinite-decay frequency reference. No contour result replaces it.

The full-decay energy object in coarse and fine gives one-sided J/Hz.
For total edge field E before midpoint averaging and direct moment D,
source work is 2 cos(θ) t Δx² Im(D†E)/Z₀ with t=ΩΔx/c. Cell heat uses
the same factor with Im(E†χ_cell E) including conductivity and poles.
radiated_J_Hz integrates the **total** direct plus induced field on
the lattice shell. residual_J_Hz is work minus radiation minus heat.
The optional rays are unit vectors u in the shell coordinate
2 sin(q/2)=t u, not group directions. shell_V_s gives xyz complex
transverse Fourier amplitude Δx t²/(4π) times the projected moment sum,
phase exp(-iq·r) for positions r in pitches from cell [0,0,0] centre.
differential_J_Hz_sr multiplies its squared norm by
2 cos(θ)/(Z₀ ∏ cos(qᵢ/2)). Finite-plane modes sample the same solution.
They are not additional sinks. Use captured in each plane and direction
for the joint projection of overlapping templates. Do not sum across
overlapping planes or add their powers to the shell integral.

Run `python -BI tests/yee_fft.py` after installation. The synthetic
567-voxel tensor solid uses 2140 material edges at 550 nm and gives
a fine energy residual about −9.61e−13 times source work. The 18-step
test adds a Lorentz pole to the CLI example above. Its isolated window
agrees with leapfrog E and H to relative map norms 7.49e−12 and 1.84e−12.
With the example six-layer absorber instead, the observed differences
were about 1.75e−4 and 1.05e−4. These test discretized equations, without
subcell interface corrections or any revision of the 600 nm unresolved
comparison.

安装 NumPy 和 SciPy ≥1.12 后，按上例或用 yee_current.solve 指定
backend="fft"。逐角点张量乘加，瞬态用 CG，开放域用零填充并集格点
卷积及重启 GMRES。无 640、2048 边限制，保留源及材料跨度 20 格、
含接收面共 21 格。linear_rtol 和 max_iterations 控制每次线性求解，
频域不收敛标未决，瞬态失败抛出异常。短记录可令 vacuum_padding 大于
总步数隔离边界。gate 为左闭右开接收步窗，耗散焦耳数仍含整段。
contour_samples 为至少两倍步数的偶数 N，在带指数衰减的复频率上做
N/2+1 次细网格求解，反变换与有限窗同源卷积，输出 window 和
pulse_minus_window。每绕一周期衰减 exp(-22)，另需检查节点和 N，
有限时窗混入带外，材料全频延拓仅为给定模型。粗细频域仍含完整衰减。

energy 在各频点按单边 J/Hz 列源功、逐体元热、总辐射及剩余。rays
为格点色散壳单位坐标，不是群速度方向。复振幅以首体元中心为相位原点，
微分能量含壳坐标雅可比。各面同方向重叠模看联合 captured，不重复加到
总辐射。合成 567 体元、2140 材料边的 550 nm 细解相对能量残差约
−9.61e−13。18 步含极点隔离窗与瞬态电磁场相对差约 7.49e−12 和
1.84e−12，换六层吸收边界约 1.75e−4 和 1.05e−4。未修正亚格界面，
原 600 nm 仍未决。

### Independent open receiver windows / 开放域独立接收窗

For a single vacuum wavelength and the full current decay, install NumPy
and SciPy as above. The example has a finite current sheet near z=1,
two synthetic material cells at z=32 and two independent rectangles.
It includes both direct and total complex fields, signed spectral flux,
cell heat and shell radiation.

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.yee_remote --example | python -BI -m os_photonics.yee_remote
python -BI tests/yee_remote.py
```

```python
from os_photonics import yee_remote
case = yee_remote.example()
windows = case.pop("windows")
summary, read = yee_remote.prepare(**case)
if summary["status"] == "computed":
    for spec in windows:
        w = read(**spec)
        print(yee_remote.receive(window=w, pitch_nm=case["pitch_nm"],
                                 ports={"empty": w["reference"]}))
```

Use yee_remote.solve(**case) with windows for the CLI result. For larger
planes use prepare once and call read separately for each rectangle.
A domain or dependency failure returns read=None. Unresolved linear
iterations still return a reader for diagnostics. Check the residuals.
Use the same finite real half-step drives, tensor cells, scalar poles,
pitch_nm and courant as yee_current. Shape bounds source and material
registration only (2 to 2³¹ cells per axis, zero based). Use valid_nm
for their common validity band. Sub-Nyquist and 0.15 ≤ ΩΔx/c ≤ 1
still apply. The exterior is infinite vacuum. No PML, finite gate or
periodic extension is implied. All material and source edges must be
within 256 pitches per axis of each other, and each window centre
sample within that distance of every edge. This bounds quadrature
workspace. Window cells must be empty and cannot touch a driven edge.

axis and index locate the normal cell coordinate, first and shape
give the start and sample counts on the two cyclic transverse axes
(e.g. y,z for normal x). Negative indices are valid. E_V_s_m and
H_A_s_m use [component,u,v,real/imaginary] at the same midpoints with
the pulse convention above. Each optional named ports entry in a
window spec supplies both fields in this format on the same coordinates
and with the same clock. receive integrates signed one-sided flux
P = 2 Δx² Re Σ(E × H*)·n. For a template a with nonzero signed Pₐ,
the amplitude is sign(Pₐ) Δx² Σ(E × Hₐ* + Eₐ* × H)·n / √|Pₐ|.
These are individual reciprocal overlaps. The finite signed metric
is indefinite. Overlaps need not sum to the flux, and near-zero
template flux is ill-conditioned. No FFT periodic port model is used.

Only material edges enter the linear solve (FFT GMRES by default,
dense up to 640 material edges). Occupied 12-pitch blocks exchange
zero-padded dyadic convolutions without sampling the empty distance
between them. Cost grows with block pairs. Different window partitions
can change floating roundoff. Keep each window within available memory.
For scalar Green offsets below 24 cells in every coordinate, use the
3D contour with max(64, 2 nodes, floor(24/t)) points per dimension.
Otherwise take the outgoing residue in a longest axis z. In transverse
symbol coordinates p=2sin(q/2), integrate over azimuth and p_z=s
from 0 to t plus p_z=i s from s=0 to min(1.6,2 sinh(16/L)), with
L the axial offset rounded down to a multiple of eight. The omitted
evanescent tail decays exponentially with distance. Use nodes plus
floor(t (L+8)) Gauss points per coordinate. nodes (8–96) also sets
the shell azimuth count, with floor(nodes/2) polar samples. Refine
separately from lattice pitch. Separated sources can require many
shell samples even if individual complex fields look stable.

The synthetic example at 550 nm gives signed signal fluxes
1.36330e−38 and −2.04259e−39 J/Hz. The relative energy residual
changes from 9.68e−7 to −8.96e−16 at 24 and 48 nodes. A separate
15 nm pitch single current comparison at z=64 differs from the
continuum dipole by 0.985% in Ex and 0.938% in Hy. At 50 nm pitch,
z=33, with material at z=3, a 160-step six-layer PML comparison
differs in relative E/H map norm by 6.15% / 2.49%. This remains
unresolved (#1990). The records cover different times. No convergence,
subcell correction or change to earlier 600 nm findings follows.

安装依赖后如上运行。yee_remote.solve 一次返回多个矩形，prepare
只解一次材料，再逐块 read。检查 status 与残差，域外或缺依赖时
read 为空，迭代未决仍可诊断。沿用 yee_current 的实半步源、张量与
标量极点，shape 仅约束源和材料，valid_nm 为共同适用带，仍需满足
时间采样与格点带限。单频全衰减、无限真空。任意两源或材料边、任意
接收格中心与各边逐轴相距至多 256 格。接收格不得含材料或接触驱动边。
axis,index 定法向，first,shape 沿循环两轴，允许负坐标。复场按
[分量,u,v,实虚] 共时共点。ports 每项需同窗同相位约定的双场，
按上式算带符号谱通量与独立互易重叠，不作周期延拓。度量不定，近零
模板通量病态，各项不可相加当作总量。

仅材料边参与迭代，每对有占用的 12 格块做零填充卷积。空隙不建网格，
每窗需驻留内存，分块影响舍入。短距用三维变形积分，长距沿最大位移轴
取出射留数，横向按壳坐标求积并截断倏逝尾。nodes 取 8–96，另控制
辐射球求积，源相距较远需核角向振荡。合成双窗一正一负，24 和 48 节点
能量相对差为 9.68e−7 和 −8.96e−16。独立连续偶极对照 Ex、Hy
相差 0.985%、0.938%。另一个 550 nm 同源六层吸收边界例在 z=33
的有限时域与全衰减复场相差 6.15%、2.49%，仍未决。未修正亚格界面，
原 600 nm 结论不变。

### Open stratified support / 开放分层支撑

Install NumPy. Use the synthetic example with a fresh installation.

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.yee_stack --example | python -BI -m os_photonics.yee_stack
python -BI tests/yee_stack.py
```

```python
from os_photonics import yee_stack
case = yee_stack.example()
spec, = case.pop("windows")
summary, read = yee_stack.prepare(**case)
if read is not None:
    maps = read(**spec)
    ports = {name: m["reference"] for name,m in maps.items()}
    print(yee_stack.project(window=maps["x"], pitch_nm=case["pitch_nm"], ports=ports))
    print(read(**dict(spec,index=-3))["x"]["receiver"])
```

Use solve(**case) with windows for the CLI result. The yee_remote pulse,
units, material and phase conventions apply. Each named excitations entry
contains a separate list of simultaneous drives on the same clock. All
columns share one dense material solve (≤640 material edges). New windows
reuse the solved moments. The reference retains the support and removes
the finite voxels. The signal includes their self-consistent return.

The first support cell index is interface along +z, hence the tangential E
reference plane is at (interface − ½) pitches from cell centre zero.
List lossless isotropic layers in increasing z with real nondecreasing
epsilon_r ≥ 1 and positive integer thickness cells. Omit cells on the final
half-space. This excludes guided high-index films. Require t = ΩΔx/c
in [0.15,1] and t√epsilon_r < 1.9. All driven, voxel and receiver edges
must be strictly on the vacuum side within 24 pitches of the interface,
spanning at most 24 pitches along x and y per call. Windows are z-normal
with index, first, shape as in yee_remote. Budget memory for dense
matrices and angular samples times source count. Read small windows.

For transverse lattice momentum ρ use p² = t²ε − ρ² and outgoing
q = 2 asin(p/2). The tangential E admittances proportional to sin(q)
and sin(q)t²ε/p² follow by eliminating normal E and sharing the nodal
mass equally between adjacent intervals. Compose tangential reflection
with each round trip exp(2iq cells). Add the reflected dyad to the
vacuum Green function before solving. Its integral uses 2 nodes per
specified node per transverse axis on qᵢ = a − 0.42i sin(a). Independently
integrate the real radiation spectrum with 2×nodes azimuths and nodes
samples of normal momentum magnitude per critical interval. The negative-z
vacuum hemisphere includes interference. The substrate separates waves
propagating in vacuum from supercritical transmission through evanescent
vacuum fields. Check balance_J_Hz and relative_residual and refine nodes
(12–96), especially for thick layers. Computed means evaluated only.

Supply optional named ports per window as in yee_remote. For joint
projection stack E and impedance-scaled H, normalize columns, truncate
singular values at rtol times the largest, then solve the Hermitian
signed flux Gram system in that basis. Metric eigenvalues within rtol
of zero give unresolved. Coefficients are in original template units,
minimum norm in normalized coordinates. Projected, complementary and
cross flux sum to the signed window reading. The complement tests mode
truncation within that window. For planes upstream of every source
and voxel, vacuum_minus_outward_window_J_Hz compares hemisphere flux
with the finite outward reading. It includes interpolation and sampling
differences as well as missing area. Neither difference measures absorption.

正 z 方向透明单调分层，首层首格为 interface，切向电场参考面在其中心前半格。
同一时钟下每组源单独一列，共用张量矩阵。参考仍含支撑，求解后可换真空侧
接收窗。全部边距界面至多 24 格且不能接触界面，横向跨度各限 24 格，材料边
最多 640。分列真空、基底锥内和超临界辐射。非正交端口按带符号通量联合投影，
退化时保留未决。窗内模截断余量与半空间减去窗读数分列，后者含采样和插值差。
合成双层算例 x 激励，节点数从 32 到 48，能量差除源功从约 8.24e−8 变为
−9.13e−11。另用独立三节点方程检查两种偏振的传播及倏逝反射，去掉支撑
对比原真空核。以上没有验证空间加密、厚层求积或真实样品，#1990 的有限
时窗和吸收边界差仍未决。

### Offline coherent illumination / 离线重配相干激励

~~~sh
python -BI -m os_photonics.workflow --example stratified | python -BI -m os_photonics.workflow
~~~

Use yee_stack.freeze(**case) or the module flag --freeze with a prepare
request (omit windows). On computed, save the complete JSON object.
Pass it to yee_stack.illuminate or --illuminate as bank, alongside
windows and mixtures. Each named mixture must specify dimensionless
[real, imaginary] weights for every excitation, for example
`{"delay":{"x":[1,0],"y":[0,1]}}`. Coefficients multiply the complex
source spectra in the pulse-start reference. A delay τ adds exp(+iωτ).
There is no implicit power normalization. Apply independent incoherent
weights to final powers separately.

The trusted bank includes the original inputs and runtime, half-pitch
edge keys, ordered names, impressed and total source columns (direct and
joint in V s/m), total electric spectra, and basis residuals. Its checksum
covers the payload with sorted keys. It does not authenticate provenance.
New mixtures combine linear states before evaluating source work, voxel
heat, both radiation hemispheres and window fields. No material solve
is repeated. The propagation kernels and angular quadrature are rebuilt.
Keep the same installation and check against fresh solutions. Mixed
residuals are null because only basis solves were checked. Cancellation
may amplify relative errors. All arrays must fit memory.

同一频率、器件和分层环境下，按原激励名称逐一给复权重，先混合场和源再算功率。
延迟的相位符号为正，权重不自动归一。两次调用之间可只保存完整 JSON，
依原脉冲起点恢复相位。校验只防误改。重建传播核和辐射求积，无需重解材料。
仅原基列有残差，强相消时需另核。tests/stack_bank.py 用一格时延电流重解核对双窗、
吸热和辐射。工作流另以同相模板投影正交相位激励。

### Passive support, substrate and matched leads / 有损夹层、基底与匹配引线

Use the optional support="passive" in yee_stack.prepare, solve or freeze.
Default monotone requests retain the restrictions above. Run the
following synthetic example after installation with NumPy.

~~~python
from os_photonics import yee_stack, yee_layers
case = yee_stack.example()
case.update(support="passive", nodes=48,
            layers=[dict(epsilon_r=[3,.3],cells=3),dict(epsilon_r=[1.8,.2],cells=2),
                    dict(epsilon_r=2)])
case.pop("windows")
bank = yee_stack.freeze(**case)
summary, read = yee_stack.reweight(bank=bank, mixtures={"a":{"x":[1,0],"y":[0,1]}})
print(summary["energy"]["a"])
win = read(index=14, first=[0,0], shape=[3,3])["a"]
print(win["receiver"])
print(yee_layers.response(t=.61, rho=[.21,.7], layers=case["layers"]))
print(yee_layers.poles(t=.61, layers=[dict(epsilon_r=4,cells=8),dict(epsilon_r=1.5)]))
~~~

At each frequency use scalar isotropic real permittivities or [real,
imaginary] with real part ≥ 1, imaginary part ≥ 0, t√|ε| < 1.9. The
last medium must be transparent (a real number). Internal order can
vary freely. Receiver index may also lie from substrate_index through
substrate_index + 23, with substrate_index = interface + sum(cells).
Sources and tensor voxels stay on the vacuum side. A transmitted TM
field keeps the local tangential amplitude and its normal component is
scaled by p_vacuum/p_substrate. Reference retains the entire support.
Read substrate_minus_outward_window_J_Hz as a signed difference including
interpolation and finite area errors. It may be negative.

yee_layers.response evaluates tangential reflection and transmission at
the front and back interface nodes for TE and TM, in that order. Avoid
critical circles and poles. For each rho, normalize layer flux drops
and substrate flux by the absolute incident admittance times squared
incident tangential E. For evanescent input these are coupling factors,
not fractions of incident power. Each face uses Re[(F+B)* Y (F−B)]
with * denoting complex conjugation. The integral for dissipative layers
extends over the entire transverse Brillouin zone, switching from polar
lattice momentum to Cartesian phase beyond ρ=1.92. layer_heat_J_Hz
assumes complete local thermalization, integrated over infinite lateral
extent. Substrate cone and supercritical terms count only propagating
power entering the final medium.

For transparent guiding layers use up to 512 finite cells. yee_layers.poles
counts bound modes by inertia and bisects in ρ² above the substrate light
line. TE uses nodal E with averaged permittivity, TM uses interval H with
inverse nodal permittivity on the differences. Eliminate decaying exterior
tails at both ends. A normalized eigenvector v of the reduced matrix A at
a simple zero gives the boundary inverse residue |v₀|²/(vᵀA′v). Convert
to tangential reflection in h = √(ρ²−t²), including the TM sign and
half-cell reference shift. Integrating π times the absolute residue
against the azimuthal source spectrum gives modal_J_Hz, summed once in
guided_J_Hz. This lateral power is separate from both hemispheres and heat.
Near cutoff or unresolved degeneracy the root solver may raise ArithmeticError.
Absorbing layers have no real bound terms. Very narrow lossy peaks can be
missed even on refinement. Inspect balance_J_Hz, repeat angular sampling
and test the grid independently. For the example above with x alone and
layers replaced by [dict(epsilon_r=[4,1e-5],cells=8),dict(epsilon_r=1.5)],
the relative balance remains about 0.0038 at 32, 48 and 64 nodes. Treat
the heat there as unresolved (#1990).

To attach independent matched modes give the window named ports and
segments, for example {"p":{"length_nm":100,"beta_nm_inv":[0.0157,0.00693]}}
for a single port p. yee_stack.leads also accepts an existing window,
pitch_nm, ports, segments and direction (+1 substrate, −1 vacuum).
Require outward signed flux and an orthonormal flux Gram matrix after
normalizing each mode. Nonorthogonality above rtol returns unresolved.
Propagate projected amplitudes in √(J/Hz) by exp(iβL) from the window.
Keep the residual window flux, projection difference, delivered power
and attenuation separate. This is a prescribed receiving model with
no return wave or junction solve. Never add lead attenuation to global
source work. Test independently that your window represents an outgoing
modal basis.

默认仍要求透明单调介质。开启 passive 后允许任意次序的无源介电夹层，末介质
为实数透明半空间。首个基底格起可读 24 格，正向为 +z，参考仍含分层。
逐层热按两侧净通量差并假设全部转热，覆盖横向无限域。透明导波层用实极点
留数独立计算横向功率，最多 512 格。有损层没有实导模项，弱损耗窄峰可能漏积，
上例弱损耗替换后的热量仍未决。基底窗差包括离散误差，不可作吸热解释。
外接引线用指定正交出射模和复传播常数，输出相位、衰减和末端功率，无反射回扰。
tests/yee_support.py 独立组装节点方程、计算逐格耗散、核对留数、真空退化和匹配
引线。均为合成或数值对照，原 550/600 nm 与 PML 差异仍在。

### Absorbing substrate and returning leads / 吸收基底与引线回扰

With NumPy installed, run the following example outside the checkout.
安装 NumPy 后在仓外运行。全部数据为合成，单位 J/Hz。

```python
from os_photonics import yee_stack, yee_feedback
case = yee_stack.example()
windows = case.pop("windows")
case.update(nodes=48, support="absorbing", depths_cells=[.5, 1, 3, 20],
            layers=[dict(epsilon_r=[3,.3], cells=3),
                    dict(epsilon_r=[1.8,.2], cells=2), dict(epsilon_r=[2,.3])])
windows.append(dict(index=11, first=[0,0], shape=[4,4]))
single = yee_stack.solve(**case, windows=windows)
lead = dict(length_nm=100, beta_nm_inv=[.015707963267949,.00693147180559945])
job = dict(case=case, windows=windows, drive_sqrt_J_Hz=[[1,0],[0,.3]],
           segments=[lead,lead], reflection=[[[0,0],[.6,0]],[[.6,0],[0,0]]],
           transmission=[[[.8,0],[0,0]],[[0,0],[.8,0]]])
result = yee_feedback.loaded(**job)
print(result["fields"]["energy"], result["feedback"]["transmitted_J_Hz"])
```

Use `python -m os_photonics.yee_stack` on the case including windows, or
`python -m os_photonics.yee_feedback --loaded` on job, via JSON stdin.
For two-sided plane modes try
`python -m os_photonics.yee_feedback --example | python -m os_photonics.yee_feedback`.
The --connect option accepts an explicit scattering matrix instead of
t, rho and layers. Complex numbers use [real, imaginary], exp(−iωt).

* In absorbing mode the final permittivity must have positive imaginary part.
  substrate_cone and substrate_supercritical count power crossing into
  that medium, split by the vacuum light line, including evanescent
  coupling over the entire Brillouin zone. Each angular component decays
  in power as exp(−2 Im(q) d) for substrate normal lattice phase q and
  depth d in pitches. depth_flux samples these integrals at increasing
  positive depths_cells. depth_heat differences them starting at the
  interface. tail_heat assumes all remaining flux thermalizes at larger
  depth. This partitions the interface power. Count it once. Fractional
  depths interpolate the modal envelope. plane_minus_outward_window
  subtracts centred window flux at the same depth and includes sampling
  and field centring errors. Heat is laterally integrated.
* solve constructs a power-normalized S for vacuum TE, TM then substrate
  TE, TM. Each side references tangential E at its interface with the same
  tangential axes in both directions. Incident and outgoing waves use
  opposite normal admittance signs. Set t = 2 sin(π courant pitch_nm /
  wavelength_nm) / courant and transverse lattice momentum 0 ≤ rho < t.
  Use transparent exterior media. Match tangential E and H at all
  interfaces with independent forward and reverse waves. Evaluate layer
  heat from the coherent net flux difference. No finite voxels here.
* loaded uses case.excitations in insertion order as ideal current
  terminals. Put D equal to the unit-norm direct columns and E equal
  to the solved columns divided by those same norms. Z = −i D†E gives
  the dimensionless terminal impedance with unit reference resistance.
  For a and b in √(J/Hz), V = a+b, I = a−b and V = ZI. The physical
  field superposition includes the inverse square root of the Yee source
  work factor so that Re(I†V) equals source_J_Hz. Recompute matched
  and loaded fields, heat and windows using these currents. This
  prescribes the coupling patterns and reference phases through the
  drive histories. It does not derive them from a guide cross section.
* connect uses orthogonal power waves. Each finite segment propagates
  each way by P = exp(iβL). The far termination has reflection R and
  transmission T, with stacked operator norm ≤ 1. Solve b = S(a₀+PRPb).
  Source a₀ is imposed at the device planes. source_work includes
  interference with the return PRPb. It may be negative at one drive.
  Account separately for the device deficit, both lead losses,
  transmitted power and terminal_unaccounted (e.g. unmodelled channels).
  Do not add returned power to these sinks. A smallest singular value of
  I−SPRP at or below rtol × max(1, largest) returns unresolved.

吸收模式的末介质虚部须为正。以基底起面为零、格距为单位，整横面通量按
各角谱的衰减求积，非整数深度按模包络插值。各段热与末端余热划分同一笔
基底流入，不能重复计入。窗外差值含场居中和采样误差。热量没有横向分辨率。
solve 的真空和透明基底各有 TE、TM，界面切向电场同向为相位基准，反向波
磁导纳反号。loaded 则以激励顺序和各电流谱相位定义理想端子，单位参考电阻，
以源功归一化，共同求解回扰后的体素、分层热与窗口。实际波导截面到端子的
耦合仍需提供。connect 可接任意指定无源功率散射阵，反射与透射在引线末端
给定，源在器件面叠加。源功含回波干涉，回波不可计作耗散，终端未解释量
也不直接视为热。近奇异回路按 rtol 返回未决。

tests/yee_feedback.py checks a scalar series, independent node equations,
interval work, substrate boundary translation and repeated modal returns.
合成端子例中匹配与回反净输入约为 0.36873 和 0.38551 J/Hz。上述对照未解决
弱损窄峰、近零交叉项、时频比较或 PML 误差，见 #1990。

For repeated terminations use `yee_feedback.terminate(bank=bank, **network)`
or JSON `--terminate`. Supply the result of yee_stack.freeze and the same
network arguments as loaded, omitting case and windows. The terminal
order is bank.payload.state.names. On computed status, pass the returned
mixtures directly to yee_stack.reweight. This avoids re-solving the
material and evaluating any unrequested windows. Keep bank_sha256
alongside the weights and use only with the same bank.
已有分层存档时按保存的激励顺序给出引线网络。terminate 校验存档并返回
匹配和回反两组复权重，仅 computed 状态可重配。请按存档摘要绑定复权重，
勿跨频或跨设备使用。

### Local layer heating / 分层局部热反馈

With NumPy and OS Physics installed (tested with
[7b2c4f4](https://github.com/JunLin615/os-physics/tree/7b2c4f46258903d98e70aef07133d30d408e1b6a)),
run a synthetic coherent illumination, unequal grids and steady feedback.

安装 NumPy 及 OS Physics 后可用下述合成复激励、异格映射和稳态迭代。

~~~sh
python -BI -m os_photonics.yee_volume --example | python -BI -m os_photonics.yee_volume
python -BI tests/yee_volume.py
~~~

~~~python
from os_photonics import yee_stack, yee_volume
job = yee_volume.example()
bank = yee_stack.freeze(**job["case"])
v = yee_volume.resolve(bank=bank, **{k: job[k] for k in ("first","shape","weights")})
m = yee_volume.project(volume=v, **{k: job[k] for k in ("grid","bandwidth_Hz","repetition_Hz")})
print(v["window_J_Hz"], v["outside_J_Hz"], m["mapped_W"], m["unassigned_W"])
hot = yee_volume.steady(**job)
~~~

* resolve uses an absorbing bank and one [real, imaginary] weight per drive
  (same references as reweight). first and shape are xy cell indices and
  counts. The first support face is at (interface − ½) pitches in +z.
  End depths_cells at an integer. Keep the total sampled depth including
  finite layers and the lateral spans including source edges within 24 pitches.
  On the deformed transverse contour, propagate each interface amplitude
  from its own face. Add both polarizations, directions and drives before
  squaring each staggered electric edge field. Each cell takes one quarter
  of each of its twelve edge intensities times Im εᵣ and the Yee work
  factor. heat_J_Hz is indexed [z][y][x]. outside_J_Hz subtracts these sums
  from the independent whole-plane real-axis flux differences, per layer
  and for the finite substrate slab. Preserve signs including quadrature
  errors. Check nodes and pitch independently, especially near weak loss.
* project multiplies by a positive-frequency quadrature weight in Hz
  and pulse rate in Hz. Use a single representative bin or sum independent
  bin powers before an external thermal solve. Uniform voxel heat maps by
  exact box overlap to a parallel bench grid, SI corner origin, x fastest.
  unassigned_W sums missed_grid_W, outside_W, deeper tail_W and finite
  scatterer voxel_W. Vacuum radiation and balance_W stay separate.
* steady solves only the mapped load. It needs full grid coverage of the
  chosen window, otherwise returns incomplete_coverage. Feed back the
  overlap-volume mean K of each sampled layer, including the sampled
  substrate, as a uniform temperature of that entire medium. Update
  complex relative permittivity and free axial thickness linearly from
  reference_K within valid_K. Round finite thickness to pitches, report
  signed rounded minus continuous snap_error_nm and re-register from the
  fixed first face. Thermal properties and grid remain prescribed. Require
  unchanged rounded counts at the proposed update and maximum layer
  residual within tolerance_K. Exhaustion gives unresolved. This approximation
  omits lateral index gradients, constrained strain, surface curvature,
  subpitch motion and any heating by the unassigned power.

resolve 采用吸收基底，权重与 reweight 同相位参考，每路给实虚对。first、shape
按 xy 格心序号及格数给出，首面在正 z 的 interface 减半格处。末深度取整格，
含有限层的总深度及含源边的横向跨度均限 24 格。变形积分路径上从两端面分别
传播，先叠加各方向、偏振和激励的电场，再取十二条边强度各四分之一乘本格
介电常数虚部及 Yee 功因子，输出按 z、y、x 排。逐层及有限基底段的窗外量
来自独立实轴整面通量差减窗内热，保留带符号求积误差。弱损时应独立细化积分
和空间网格。project 乘单个正频率积分权重与脉冲重复率，按均匀体元重合量
映射到平行热网，原点为米制角点，x 最快。热网漏接、横向窗外、深处尾热及
有限散射体热合计为未分配功率，真空辐射及收支差另列。

steady 要求热网覆盖所选窗口，仅用映射功率。按重叠体积回采各层均温，以
采样基底段代表整个半空间。相对介电常数和自由轴向膨胀从参考温度线性更新，
限 valid_K。首面固定，有限层厚度就近取整格并重映射，记录取整减连续厚度。
热参数和热网固定。层温最大残差达标且建议更新不再改变格数才收敛。未含横向
折射率变化、约束变形、曲面、亚格位移及未分配功率的加热。

### Shared temperature across wavelengths / 多谱共用温度场

~~~sh
python -BI -m os_photonics.yee_volume --band --example | python -BI -m os_photonics.yee_volume --band
python -BI tests/yee_band.py
~~~

Use `yee_volume.band(**yee_volume.band_example())` to heat one assembly
with distinct spectral bins. Each entry in bins supplies case, laws,
bandwidth_Hz and either weights or a yee_feedback.terminate network.
Recalculate the loaded current at every temperature. Network terminal
order follows case.excitations. source_W is net device work. Lead losses,
delivery and terminal remainders stay in bins[i].terminal.feedback in
J/Hz and do not heat the grid. For a common frequency combine coherent
currents first. Different frequencies contribute additive cycle-averaged
power, with no beat terms. The caller supplies quadrature widths and
consistent incident spectra. The two synthetic bins illustrate the
interface and do not establish spectral convergence.

Use matching pitch, support origin, layer counts, last substrate depth,
reference temperatures and expansion. Specify wavelength-dependent
permittivity and slopes separately. A common temperature must lie in all
valid ranges. Inspect failed_bin (zero based) if a bin cannot be solved.
The common grid receives the sum of all mapped densities before OS Physics
runs. The returned bins keep local work and power accounts. In the test a
linear thermal grid allows checking the sum of the separate temperature
rises with optical parameters frozen at the last shared iterate.

band 的 bins 每项给 case、laws、bandwidth_Hz 及 weights 或引线 network 二选一。
每轮重新计算带载电流，端口按 case.excitations 顺序。source_W 为器件净功，
引线耗散、输出及端子残余在各项 terminal.feedback 保留为 J/Hz，未注入热网。
同频先合成复电流，异频只叠加平均功率，不计拍频。入射谱和频率积分权重由
调用者给出，合成双谱例未验证谱积分收敛。格距、首面、各层格数、末深度、
参考温度及膨胀律一致，介电常数及温度斜率可随波长变化。温度须在所有谱点
有效域内，失败项编号 failed_bin 从零起。各谱点保留局部吸收和功率分账，
合计热密度送入同一 OS Physics 热网。测试在末轮共用温度冻结光学参数，
对线性热网独立核对逐谱温升之和。

### Transient assembly with constrained inclusions / 共网瞬态与受约束散射体

Install NumPy, SciPy and OS Physics (tested with
[655e15a](https://github.com/JunLin615/os-physics/tree/655e15a32c5099ae307e0fdf726947dfb9da26d3)).
Run the synthetic example after installation.

~~~sh
python -BI -m os_photonics.yee_assembly --example | python -BI -m os_photonics.yee_assembly
python -BI tests/yee_assembly.py
~~~

* For an independent power export, pass `include_cells=True` to
  `yee_volume.project` on a fresh resolve result. Each finite cell is
  centered at pitch times ijk on the same bench as the layered window.
  Conductive work uses the eight corner tensors, including shared edges.
  Passive Lorentz work uses the staggered frequency. cell_heat_J_Hz
  follows input order. Treat each cube as uniformly heated. mapped_W now
  includes mapped_voxel_W. unassigned_W includes missed_grid_W (layers),
  outside_W, tail_W, missed_voxel_W and signed voxel_residual_W (total
  moment work minus summed cell work). Inspect cell_coverage even at zero
  power. The default still leaves the entire voxel_W unassigned.
* `yee_assembly.transient(**yee_assembly.example())` uses the band
  conventions above with fixed layer thickness and a common ordered
  cell list. Supply times_s from zero, scalar or x-fastest initial_K
  and one power_scale per interval and bin. The nonnegative scale multiplies
  average power after mixing, equivalent to changing the event rate.
  Rows with zero scale skip optics. Terminal and volume energies remain
  per pulse per Hz. Every active row recomputes the optical solution,
  including any loaded currents, at interval start. All optical cells
  and the entire sampled support must fit the grid. Give the effective
  thermal medium explicitly, including gaps. The example has heterogeneous
  k_W_mK and capacity_J_m3K fields and a fixed rear bath. Changing optical
  materials does not change these fields. OS Physics advances by one
  backward Euler step per interval. Check thermal.intervals[0] for the
  joule balance and paths. Refine times, pitch, window and spectrum
  independently. The lagged optical update has no within-step iteration.
* In each bin, supply one cell_laws entry per cell with reference_K and
  valid_K. At the volume-averaged temperature offset dT, the optional
  relative_sigma_per_K scales the reference conductivity tensor by
  1 + slope times dT. Add to relative permittivity the identity times
  (depsilon_per_K times dT + depsilon_per_dilation times trace of strain)
  plus depsilon_per_strain times the symmetric strain tensor. Use real
  scalar slopes consistent with positive constitutive tensors. Poles
  stay fixed. Strain coefficients require mechanics, which takes a bench
  linear tetrahedral solid, reference_K, tolerance_m and source as in
  focus_solid.cubes. OS Physics solves at each endpoint using interpolated
  nodal temperatures. Average infinitesimal total strain over clipped
  tetrahedra in each occupied cube. Specify thermal slopes at fixed strain
  to avoid double counting. This is a constitutive feedback approximation
  on the reference mesh. Neither moving boundaries nor mechanical work
  heating is included.

独立导出功率时可给新版 resolve 的结果调用 project，设置 include_cells=True。
散射体以格距乘 ijk 为格心，导电损耗按八角张量求和，洛伦兹项使用离散频率。
按均匀体热源重叠映射。mapped_W 含散射体入网功率，unassigned_W 含分层漏接、
横向窗外、尾部、散射体漏接及总矩功与逐格损耗之差。默认仍不映射散射体。
检查各格覆盖率，零功率也可能未覆盖。

瞬态入口沿用 band 的相位和频谱约定，层厚固定，各谱点散射体顺序一致。
times_s 从零起，initial_K 可用标量或 x 最快数组。power_scale 按时间段、谱点
给非负平均功率倍率，零值跳过光学求解。每段初重新求带载光场，原始能量仍为
每脉冲 J/Hz。热网须覆盖全部散射体和选取的分层窗口，含间隔的等效异质导热
和热容需自行给定。每段使用一步后向欧拉，热账及各路径见 thermal.intervals[0]。
光学反馈滞后一段，需另核时步、格距、截窗和谱点。

每谱点按体元给 cell_laws，含参考温度、有效范围及可选斜率。用体均温差
乘相对电导率斜率作相对改变量。介电张量增加温差和应变迹的各向同性响应，
再加应变张量乘标量系数，极点不变。应变反馈需给 mechanics，以插值节点温度
求受约束线性四面体位移，在各体元内按交叠体积平均小变形总应变。温度导数取
固定应变值避免重复计入。几何和热网固定，不计移动边界和力学功发热。上述
合成例使用真实 OS Physics 安装，另以独立热矩阵、顶面位移积分和关断应变
反馈对照，未做实测验收。

### Moving cubes, equilibrium and timing error / 位移、稳态及时间离散对照

~~~sh
python -BI -m os_photonics.yee_assembly --steady --example | python -BI -m os_photonics.yee_assembly --steady
python -BI -m os_photonics.yee_assembly --example | python -BI -m os_photonics.yee_assembly --refine
python -BI tests/yee_motion.py
~~~

Set `transport=True` in transient or steady with mechanics. At each
optical update translate each reference cube by its mean displacement
from the clipped solid. Assemble excess relative permittivity, conductivity
and pole strengths on up to eight grid cubes per translated cube, using
box overlap. The weights preserve the integral and first moment of each
contribution. Use the same weights to read temperature from the remapped
locations. Compute heat on the new electromagnetic cells. The reference
solid, thermal grid, current sources and layers stay fixed.

This volume average smears edges. Neighbor weights add even where
occupancy exceeds one, as a superposition of material contributions.
Inspect transport[].contributors (zero-based cell, weight) and occupancy.
Use small strains and check sensitivity to pitch. No corner distortion,
contact or moving thermal boundaries are modeled. The moved stencil
must fit the thermal grid and stay inside case.shape strictly before
the support, including the Yee edge clearance. Check incomplete_coverage
and outside_optical_domain. Existing edge and span limits still apply.

Use `yee_assembly.steady(**yee_assembly.steady_example())` with a single
power_scale vector, initial_K, max_steps and tolerance_K. Explicit
capacity_J_m3K is ignored. Supply a heat sink. Each iteration applies
relaxation in (0,1] to the full temperature change. Check the maximum
absolute **unrelaxed** change. endpoint is the last optical input,
thermal is its proposed update and proposal reports its registered
state upon convergence. Exhaustion returns unresolved. A small residual
does not demonstrate stability or uniqueness.

Use `yee_assembly.refine(**job)` on transient inputs. The fine run splits
each original interval equally with unchanged scales, recomputing any
loaded optics. Inspect comparison for maximum absolute temperature
difference at each common endpoint and fine minus coarse interval
energies in J. Both runs are retained. Time-step differences estimate
sensitivity only. Spatial and spectral errors require separate studies.

稳态或瞬态在给定 mechanics 后可加 transport=True。参考立方体按截切固体
平均位移平移，以重叠体积分摊超额介电张量、电导张量及极点强度，每格至多
摊到八格，保各贡献的积分和一阶矩。按相同权重回读温度，新电磁格上重算
热源。参考固体、热网、激励及层界面固定。此近似会模糊界面，相邻贡献
叠加可能使 occupancy 大于一，不裁切。检查各格贡献、应变及格距敏感性。
未模拟角点变形、接触或热边界移动。位移后格须被热网覆盖且符合光学格点、
界面净距和规模限制。

steady 只给一行谱点功率倍率、起始温度、步数和温差限值，忽略显式热容，
需给散热条件。松弛系数大于零且不超过一，判据始终为全热格未松弛最大温差。
endpoint 对应末次光学输入，thermal 为建议热解，收敛时 proposal 还给此解
的配准状态。步数耗尽返回 unresolved，未证明稳定或唯一。refine 接瞬态
输入，将每段等分两次，保持倍率，逐次重算带载光学。保留两次计算，比较
共同端点最大绝对温差及逐段细减粗能量差，不能作为连续域误差上界。
