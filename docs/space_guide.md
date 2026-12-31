# Spatial guides / 三维导波

With NumPy installed, pipe this synthetic case into
`python -I -m os_photonics.space_guide` or pass it as keywords to
`os_photonics.space_guide.solve`. Coordinates and vacuum wavelength are nm.
安装 NumPy 后，以下合成输入可经标准输入或 Python 关键字调用。坐标和真空波长单位为 nm。

```json
{
  "points_nm": [[0,0,0],[0,0,500],[500,0,500],[500,500,500]],
  "up": [0,1,0], "roll_rad": [0,0.2,1.5707963267948966],
  "wavelength_nm": 1000, "modes": ["x","y"],
  "segments": [
    {"n_eff": [[1,0],[1,0]]},
    {"n_eff": [[1,0],[1,0]]},
    {"n_eff": [[1,0],[1,0]]}
  ],
  "incident": [[1,0],[0,0],[0,0],[0,0]]
}
```

`frames(points_nm, up, roll_rad=None)` projects up onto the initial normal
plane to set local y. Columns of local_to_world give right-handed x,y,tangent.
The shortest rotation between consecutive tangents transports the frame.
Each roll is absolute relative to that unrolled transport. Subdivide sharp
bends, reversals have no unique transport. Origins are edge starts.
初始 y 轴取 up 的横向投影，逐段最小旋转平行输运。每段滚角相对未扭转标架给出，
非累积。矩阵列为右手局部 x、y、切向，原点为段首。折返需增设过渡点。

Use [real,imaginary] pairs and exp(-iωt). Each segment has modal n_eff
for matched propagation exp(i 2π n_eff length / wavelength), or a full
S **including propagation**, mapping incoming to outgoing waves ordered
left then right in the given mode order. Optional unit_W per S channel
gives W per squared raw amplitude, identical for both directions, default
one. The solver applies D S D⁻¹ with D = diag(sqrt(unit_W)). Only passive
orthogonal propagating modes are supported. Incident and returned waves
are always in √W. Reference planes use path distance from the first point.
Use samples[0] channels, reference_planes_nm and exact frequency_Hz with
[port_receiver](touchstone.md).

每段可给复有效折射率或已含传播的完整 S，复数为实虚对，采用 exp(-iωt)，传播相位为正。
矩阵按左侧全部再右侧全部排列，作用于入射列向量。可给每通道双向一致的单位振幅功率
unit_W，默认 1 W，仅适用正交传播模和无源器件。归一化后输入输出均为 √W。
参考面为沿路径距离。可将报告交给 port_receiver，使用样点中的通道、参考面及精确频率。

By default only the x,y vector pair is transported through corners without
reflection, using the same transverse axes for backward waves. For other
bases or physical discontinuities supply joints, one S block per interior
vertex expressed directly between the two rolled frames. This replaces
the ideal transport there. No bend radiation or mode overlap is inferred
from geometry. Check segment and modal refinement independently. Singular
connections return unresolved_connection. Inspect connection_condition
and max_amplitude_gain before using ill-conditioned results.
With incident supplied, blocks lists local drives and deficits including
all internal returns. Missing power can include scattering and is not
automatically heat. The example sends 1 W into right/y after three half waves.

默认仅对 x,y 矢量对作无反射几何输运，反向共用横轴。其他基或真实不连续面须给
joints，每个内顶点一组两端扭转标架间的完整 S，替代默认输运。几何本身不预测
弯曲辐射或模式重叠。需分别检验分段及模态加密。奇异连接返回未决，注意条件数和最大增益。
给出 incident 后逐块回算所有内反射，功率缺额可能含散射。上例三段半波后右侧 y 为 1 W。

```python
from os_photonics import space_guide
grid = space_guide.heat(report["frames"], [
    dict(segment=2, center_nm=[5,10,100], size_nm=[2,4,8], power_W=0.4)])
```

Given the example result as report, this independent heat input has bench
center [495,100,510] nm. Boxes preserve orientation, lengths in m and
integrated W. Check corner overlaps and gaps before remeshing.
以上例结果为 report，另给独立热源。第 2 段（从零计）热砖中心转换到台架为
[495,100,510] nm。输出保留方向，长度 m、积分功率 W。重网格前须另查转角重叠与缺口。

## Bench heat transfer / 台架热交换

With NumPy and SciPy, use `space_grid.project(boxes=grid["boxes"], target=target)`.
Supply a bench frame, origin_m at the low corner, positive spacing_m and
shape in xyz order as in hybrid_heat.assemble. Each uniform box contributes
integrated W independently, even if volumes overlap. Six tetrahedra per
candidate cell are clipped to the oriented box. Sparse rows give flat
x-fastest indices and fractions of box volume. Inspect covered_fraction
and signed remainder_W for missing power and roundoff. full_extent checks
geometric containment only. Only full extents yield grid with generation_W_m3.
Add conductivity and boundary conditions for OS Physics. Pass the returned
flat temperature_K back to project for box means assuming cellwise constants.
The synthetic tests/space_grid.py also needs OS Physics (tested e719253).
Check thin intersections independently at extreme aspect ratios.

台架格以最小角点为原点，三轴依次给 xyz，展平时 x 最快。每个均匀热砖按相交
体积投到各格，重叠源相加，不推断材料占比。逐格拆六个四面体裁切。检查
covered_fraction 与带符号余量 remainder_W，几何全覆盖时才给体热源网格。
温度按单格常量回读，部分覆盖只给 covered_mean_K，整砖 mean_K 留空。
极薄相交需另核。上述合成测试含 OS Physics 热平衡和回读。

## Vector miter overlap / 矢量斜接面重叠

Use NumPy and Node with this synthetic PEC box. Direct JSON via
`python -I -m os_photonics.space_bend` selects path when boxes is present,
otherwise solve for one vertex. The vertex result's joint feeds space_guide.solve.
以下合成金属壁截面用 NumPy、Node。命令行输入含 boxes 时求整条路径，否则求单个接头。
单接头结果 joint 可给 space_guide.solve 复用。

```python
from os_photonics import solve, space_bend
box = solve(dict(task="vectorchannel", wavelength_nm=1550, spacing_nm=250,
                 count=3, index_grid=[[1.5]*5]*4))["result"]
spot = dict(center_nm=[180,120], waist_nm=[250,250],
            polarization=[[1,0],[0,0]], direction_cosines=[0,0])
corner = dict(pitch_nm=50, shape=[32,28], right_spots=[spot],
              returns=[[0,.3]]*5)
r = space_bend.path(boxes=[box,box], modes=["TE10"], corners=[corner],
                    up=[0,1,0], points_nm=[[0,0,0],[0,0,1000],[350,250,2100]],
                    incident=[[1,0],[0,.3]])
print(r["bends"][0]["net_W"])
```

`solve(left=box, right=box, left_axes=A, right_axes=B, keep=1, **corner)`
takes local_to_world matrices and optional incident as above. Retain the first
keep modes per side (path uses len(modes)). Check mode identities and box
convergence separately. Center the shared uniform xy quadrature at the vertex,
normal along the sum of tangents, x transported from left. Average staggered
fields to cell centers, extend by zero outside each transverse box and apply
exp(i β z_local) from the vertex. Project the forward characteristic
E_t + Z₀(H × normal) onto face xy. Normalize and QR in order with positive
diagonal, first guides then finite Gaussian spots. Each spot uses 1/e amplitude
waists and optional transverse direction cosines in vacuum, phase zero at its
center before polarization. Inspect trace_basis_change (spectral norm from
normalized traces to QR basis), enlarge the window and refine pitch. Large
changes mean channel labels may poorly describe the projected basis.

单接头输入左右截面、两端标架矩阵、保留的前 keep 个模和可选驱动。路径按模式名个数
保留，模态对应和截面收敛须另查。共同采样窗以顶点为中心，形状按 xy 排列，法向为
两切向和的方向，x 由左侧平行输运。将六分量交错场平均到格心，截面外补零，顶点
为相位原点，按局部轴向距离加传播相位。正向特征场投到斜面两轴，各列归一化，
先导模后高斯光斑，以正对角 QR 正交化。光斑给出振幅降到 1/e 的双轴半径、中心、
复偏振及可选真空横向方向余弦，相位从光斑中心计。检查正交化前后差矩阵谱范数
trace_basis_change，另做扩窗、加密。差大时投影基可能偏离原模态。

Forward transmission is Q_right† Q_left, reverse its transpose in reciprocal
bases. No intrinsic reflection. Optional complex returns multiply each outgoing
auxiliary wave at the vertex, default matched. Order follows auxiliary, left
then right, omitted box modes then spots on each side. Solve their coherent
feedback before cascading. With incident in √W, net_W subtracts returned
power, summed separately as omitted_W and spot_W. unmatched_W is the remaining
projection deficit. This is a matched aperture approximation. It cannot identify
all radiation, evanescent scattering, absorption or true sharp-corner reflection.
Box modes need independent confinement checks. Spots model selected receivers
after rejection of earlier channels, without free-space propagation between bends.

正向为右基共轭转置乘左基，互易反向取转置。接头本身匹配，旁路反射系数 returns
按 auxiliary 顺序，先左后右，各侧先未保留截面模再光斑，默认无回送。先解相干
回扰再级联。给出 √W 激励后逐路扣除回送功率，分别合计 omitted_W、spot_W。
unmatched_W 只代表剩余投影缺额。该近似无法分辨全部辐射、倏逝散射、吸收和真实
尖角反射。截面模是否束缚需另验。光斑表示滤除前面通道后的接收，不含跨弯头自由传播。

### Exclusive solids / 转角实体分区

```python
from os_photonics import space_grid
p = space_grid.partition(boxes=grid["boxes"], materials=["core"], target=target)
```

For overlapping swept solids, pass one material label per box. Earlier boxes
have priority. Each contested bench cell starts as an empty cube. Slice its
remaining free polyhedra by each oriented box's six faces, reserving the
interior for that box. material_fraction and free_fraction use target cell
volume. Per-box weights use the original box volume. Uniform volumetric
generation stays fixed. Reconcile input_W with owned_W, displaced_W in
overlaps and outside_W beyond the grid. Supply temperature_K for means over
owned covered volume only. As for project, add your own conductivities and
boundary conditions to grid. No mixing law is assumed. Use project for
independent additive sources. Convex splitting may be expensive in crowded
cells. Check near coplanar cuts independently. tests/space_partition.py
uses OS Physics 8555286 to check a synthetic elbow.

每砖提供一个材料名，按列表先到先占。对重叠格按六面切割剩余自由多面体，
内部归该砖。材料和空余占比按目标格体积计算，逐砖权重按原砖体积计算。
保留体热源密度，输入功率分成归属、重叠扣除及格外三项。给出 temperature_K
时只在覆盖且归属的部分求均温。须另给导热率和边界，不指定混合规则。独立
叠加热源用 project。密集重叠切割较慢，近共面需另核。合成转角测试接入
OS Physics 8555286。

### Native auxiliary coupling / 旁路交叉回送

Use space_bend.solve or one space_bend.path corner with network containing
channels (the exact auxiliary list from an unloaded solve), tolerance_nm and
link (one [port_load.optics](port_load.md) network). Omit returns.
The reference planes are the miter, all offsets zero. Supply launch and
collect for these ordered orthonormalized traces. Include propagation to
the physical ports in those maps or the native document. The frequency must
match the modal wavelength and the native document within tolerance.

For retained drive a, solve b = S_aux,ret a + S_aux,aux L b for the complex
received vector with L = collect T launch. Native trace powers refer to this
self-consistent b. Individual net_W and even a subtotal can be negative
when channels exchange light. Check their sum against unlaunched, network
deficit and uncollected watts. Only the corner closure is modeled. This
does not derive physical launch efficiencies or inter-corner radiation.

先空载求 auxiliary 顺序，每个弯头可用 network 代替 returns。channels 严格按
该顺序，tolerance_nm 检查波长，link 给一个原生光路和发射、收集复重叠。
参考面在角平分面，实际端面偏移相位须计入映射或光路。联立回扰后由
native 分列未发射、光路缺额及未收集功率。通道间交换可使单路甚至一类
净功率为负。跨弯头辐射与实际耦合效率需另建模。tests/bend_network.py
用 OS Optics edf7a9e、解析自由程相位与逐次回返核对合成光斑和导模交换。

### Remote pupils / 跨弯头传播

```python
from os_photonics import space_link
beam = [[[[[1,0],[0,0]]]]]
result = space_link.propagate(a=beam, b=beam, pitch_nm=500, wavelength_nm=1000,
                              distance_nm=250, padding=0, incident=[[1,0],[0,0]])
```

Run JSON via `python -I -m os_photonics.space_link` on stdin. Without boxes
this calls propagate. Each outgoing bank a,b uses [mode,y,x,polarization,
real/imag] on equally spaced, aligned parallel planes. Use orthonormal
columns under the discrete complex dot product (include square root of pixel
area when sampling a density). Incoming modes are the conjugate traces.
Incident concatenates a then b transmissions in √W. Forward maps a to b,
reverse its reciprocal transpose. With exp(-iωt), vacuum propagation multiplies
both tangential components by exp(i kz distance_nm) including evanescent
decay. offset_nm=[dx,dy] shifts the b origin in a coordinates. window_a,b
are real amplitude masks [y,x] between zero and one, applied at both ends.
Each direction reports stop deficits, spectral norm change, outside crop
and unresolved orthogonal remainder in W. This scalar power-wave model
does not give Maxwell flux at high NA or heat from evanescent decay.
The FFT repeats the padded cell. Vary padding (pixels per edge), pitch
and aperture independently. The one-pixel example is a periodic plane wave.

For path, pass space_bend.path arguments with incident and unloaded corners.
A spot may alternatively contain only field [y,x,2,2] before ordered QR.
Add links such as [dict(a=[0,"right"],b=[2,"left"],distance_nm=2300,
padding=28)]. Each end uses all spots on the named side of a zero-based
corner. This specifies an ideal relay registering both miter frames onto
parallel pupils with identical local xy, equal grids and zero additional
phase. Supply optical distances explicitly, independent of bench separation.
Optional networks use the native format above with corner-prefixed channels
such as 0/left/omitted/1. Wire each auxiliary at most once. A dense solve
couples all retained segments and auxiliary returns. S uses guide ends in
left then right order. Inspect condition and residual_sqrt_W. Storage grows
quadratically with channel count plus padded pupil area times spot count.

复模按模、行、列、横向偏振、实虚排列，出射基离散正交归一，入射基取共轭。
直接调用 propagate 时 incident 先 a 后 b，单位 √W。真空角谱双向传播，
offset_nm 为 b 相对 a 原点的横向偏移，window_a、window_b 为实振幅透过率。
分列出入光阑、频谱范数损失、裁窗外和窗内未耦合模。高角度不代表严格电磁
通量，倏逝衰减不算吸热。分别加密零填充、采样及窗口检查周期回绕。
path 用无负载弯头及端口激励，角序从零起。光斑可仅提供 field 复场再顺序
正交化。links 指定两端同网格同局部横轴的理想中继，不根据空间坐标推断
光程或斜面投影。原生 networks 通道加角序前缀，每路只能接一次。联合求解
保留导模与全部回路，检查条件数和残差。tests/space_link.py 以解析平面波、
跨三弯头合成回路及 OS Optics edf7a9e 的 50 mm 原生光路核对相位和功率。

### Shared vector field / 共用矢量辐射场

With NumPy installed, run a synthetic tilted three-window return locally.

```sh
python -I -m os_photonics.space_field --example | python -I -m os_photonics.space_field
```

`space_field.solve(**case)` takes `windows` in channel order, `wavelength_nm`
in vacuum and `drive` (concatenated complex pairs in √W). Each rectangle has
`center_nm`, `axes` (right-handed local x,y,outward z as world columns),
square pixel `pitch_nm` and orthonormal outgoing `modes` as in propagate.
Reference each component to its pixel center on the face. Rows and columns
increase along y and x. Incoming modes are time reverses. Supply an optional
passive complex matrix `returns` or one `network` as for space_bend.solve,
with channel names in window then mode order. The returned S is free
propagation. For exp(-iωt) solve emitted b = drive + returns S b.
`samples=true` retains incident complex x,y pixel power waves before
projection. With space_link.path use `links=[]` for no parallel relays.
Each entry of `fields` holds `windows` whose `bank=[corner,side]` supplies
modes and pitch. Set center and axes explicitly to register each spot bank.
An ideal relay introduces zero extra phase. Different field groups are isolated.

For visible facing pixels at separation r and outward direction cosines
c,d, the midpoint kernel is
`pitch_i pitch_j sqrt(c d) exp(i 2πr/λ)/(i λr)`.
Rotate each transverse frame by the shortest rotation toward the other
pixel and take their vector dot products. Reverse by transpose. This is
a radiative, obliquity-weighted diffraction model in vacuum. Use separated
windows many wavelengths apart. It omits reactive fields, exact Maxwell
boundary matching and edge currents. Opaque rectangles block intervening
segments from either side. Coplanar overlap belongs to the earlier window
by pixel center on half-open rectangles. Refine pitch at fixed extent to
check phase and shadow sampling. `tile` limits pixel pairs to tile² per
block. Storage also includes the full pixel by mode map.

Sum incident fields coherently before projection. A largest squared singular
value above unity (roundoff allowance 1e-10) for this full map gives
`unresolved_interception`. No gain clipping. A singular return gives
`unresolved_return`. Inspect condition and residual even if solved.
`net_drive_W` equals uncaptured watts plus all unresolved modal watts and
unreturned modal watts. None determines heat. `absorbed_W` stays null.
Tests space_field, space_native and space_link cover a continuous sinc
reference, interference, partial and full occlusion, feedback with two
mirrors in OS Optics edf7a9e and coupling into a three-corner circuit.

NumPy 环境可按上式离线运行。各矩形窗按列表顺序提供世界坐标中心（nm）、
右手局部 x、y、外法线为列的旋转阵、正方像元间距（nm）与正交出射模。
行列分别沿 y、x 递增，参考面在各窗像元中心，时间约定 exp(-iωt)。
drive 按窗再按模排列复数对，单位 √W。returns 给被动复矩阵，或用
network 登记同顺序原生光路。S 仅含自由传播。联立出射 b = drive + returns S b。
samples 为真时保存投影前相干叠加的双偏振入射场。space_link.path 的
fields 逐组指定 windows，用 bank=[角序,侧名] 代替模和间距，显式给出
位置、姿态，理想中继不附加相位。组间无光路。

真空辐射核见上式，按最短旋转把两端横轴转到连线的横平面做点积，反向
取转置。限相隔多个波长的面，未解近场、严格边界和边缘电流。中间矩形
双面遮挡，共面重叠像元按中心归前窗，范围左闭右开。固定口径加密检查
相位和阴影。tile 控制成对像元分块，仍需存下像元到全部模的映射。
投影前最大功率增益超出 1+1e-10 或回路奇异则未决，另查条件数与残差。
净驱动功率分列未截获、截获但未耦入模、已入模未回送，吸热未知，保留空值。
上述测试用解析矩形孔径、相干相消、重叠窗、双反射镜原生回路及三弯头联调。

### Two-sided screens and native poses / 双面挡片与原生位姿

Use `space_field.solve` or the same JSON on stdin. This synthetic two-sided
drive gives a dark output on the +z face by interference.

```python
import numpy as np
from os_photonics import space_field as sf
case = sf.example()
a, _, b = case["windows"]
S = np.kron([[1j, 1], [1, 1j]], np.eye(2))/np.sqrt(2)
plate = dict(center_nm=[0,0,10000], axes=a["axes"], shape=[1,1],
             pitch_nm=500, scattering=np.stack([S.real,S.imag],axis=-1).tolist())
out = sf.solve(wavelength_nm=1000, windows=[a,b], screens=[plate],
               drive=[[1,0],[0,1]], samples=True)
print(out["screens"][0]["outgoing_W"], out["uncaptured_W"])
```

A screen uses the same frame as a window and `shape=[nx,ny]`.
Give `scattering` as [4,4,real/imag] or [ny,nx,4,4,real/imag].
Each pixel maps incident columns to outgoing rows in face order +z then
−z, each using the **same** local x,y components on both faces. Diagonal
2×2 blocks reflect and off-diagonal blocks transmit. Supply a contraction
for arbitrary coherent drives. A symmetric matrix gives reciprocal
scattering. The free-space leg ends at the first intercept. All subsequent
legs use the reradiated vector field, including multiple returns. Windows
take priority, then screens in list order. Only the sampled rectangle is
modeled. Transmission through a unit patch still diffracts from its finite
sampled extent. Refine spatial and phase sampling and enlarge patches.

S now includes closed screen propagation. The gain check precedes screen
feedback and covers all pixel drives. Inspect `screen_condition` and
`screen_residual_sqrt_W`. `screens` reports W per face and optional complex
samples [face,y,x,polarization,real/imag]. Include `screen_deficit_W` once
in the net drive balance above. Internal recirculation cancels. A deficit
can include unmodeled channels. Dense memory scales quadratically and
factorization cubically in external modes plus four times screen pixels.
Use small screens. Tiling limits pair quadrature alone.

For OS Optics install the version tested above. Add `project` (a
ProjectSnapshot or its JSON object) to solve or a space_link.path field
group. Replace each center and axes with `anchor=["component",instance_id]`
or `["observation",observation_id]`. Optional `offset_mm` and `local_axes`
act in this local frame. To reverse an observation use diag(1,−1,−1).
`space_field.register(project=...,windows=...,screens=...,wavelength_nm=...)`
returns reusable nm geometry. Only specified patches participate. Supply
the modes and scattering explicitly or set `scattering="npbs"` for a
central patch of a native constant nonpolarizing air splitter in band.
This uses equal forward and reverse coefficients with scalar native phases,
in the normal-incidence tangential convention. Keep incidence paraxial
for that approximation. No native ray tracing or aperture completion
is implied. See tests/space_native.py for a four-anchor CLI round trip.

上例从两侧相干照明，+z 面相消。挡片 shape 按列行，复散射阵为 4×4
或按行列逐像元指定，每个数用实虚对。行出列入，先 +z 面再 −z 面，
两面均用同一局部 x、y，主对角块反射、交叉块透射。任意相干输入不得
放大，互易时矩阵对称。直达传播截止到首次截获，按挡片出射场继续绕射
及多次回返。重叠按外窗再挡片的顺序取首个，单位透射仍限有限采样面。
检查加密和扩窗。S 含片间回返，增益在闭环前核对，查看条件数与残差。
逐面功率及可选复场按面、行、列、偏振、实虚排列。净驱动功率另计一次
screen_deficit_W，内部往返抵消，缺额不能推断吸热。外模数加四倍挡片
像元数为稠密维度，内存平方、分解立方增长，宜用小窗。

solve 或导波 fields 组可传 OS Optics 的 project 对象或 JSON，以 anchor
指定组件或观测面，offset_mm 和 local_axes 为局部偏移及旋转。register
可先导出 nm 位姿。仅包含明确指定的矩形区域，无自动追迹或扩口径。
npbs 仅采用带内、居中、空气中常系数非偏振片，按法向切向基和标量相位
双向对称近似，限近轴。安装后运行 tests/space_screens.py 核对双片级数、
重叠和偏振转换，tests/space_native.py 与 tests/space_link.py 核对原生
位姿、分光和三弯头回路。这些对照均为合成输入。

### Driven pixel fields / 逐像元照明与片间迭代

With NumPy and SciPy 1.14+ use the example above, replacing the solve by

```python
out = sf.solve(wavelength_nm=1000, windows=[a,b], screens=[plate],
               drive=[[0,0],[0,0]], samples=True,
               illumination=[[[[[1,0],[0,1]]]], None],
               iteration=dict(rtol=1e-10, restart=20, cycles=10))
print(out["status"], out["residual_sqrt_W"])
```

The same JSON works with python -I -m os_photonics.space_field.
With iteration supplied ({} gives the defaults above), each window may
replace modes by shape=[nx,ny]. Such windows contribute no modal channels.
Use drive=[] for no modes. Optional illumination supplies one entry per
window, null or [ny,nx,2,real/imag] in √W at the pixel centers. Add it
coherently to the emitted modal drive before closing the external modal
returns and all internal screen returns in one restarted GMRES solve.
The returned samples include window outgoing_sqrt_W.

Pair blocks are regenerated for each application. Memory includes the
input modes, any modal return matrix, pixel fields times restart and
tile² temporary pairs. Time still scales with the sum of pixel pair
counts times iterations and occluder checks. No global S or exact
maximum gain is produced. intercept_upper_bound bounds **power** gain
before scattering by the square of the largest row sum of pane-pair
Frobenius norms. This can be loose. driven_intercept_fraction checks
actual summed incident over outgoing power across all panes including
screens. Above 1+1e−10 the result is unresolved_interception. Otherwise
solved checks this drive and relative residual only. When the bound
exceeds one, passivity for other drives and uniqueness remain open.
Inspect residual_sqrt_W and repeat with finer sampling. Add closure_delta_W
to the ledger above for the small difference between screen outputs from
the last incident fields and those used in propagation. Never infer heat
from missing radiation. Run tests/space_iterative.py for dense agreement,
arbitrary illumination, a 4096-pixel screen and failed iteration.

安装 NumPy 与 SciPy 1.14+ 后，按上例启用 iteration。各窗可用列行数
shape 代替模，无模时 drive 为空列表。illumination 按窗给空值或逐像元
双偏振复数对，单位 √W，按行列排列，在像元中心与模驱动相干相加。
所有挡片及外模回返同解，每次重新生成成对小块。内存包括输入模、外模
回送矩阵、重启长度乘像元数与 tile 平方，耗时仍受像元对与遮挡数影响。
不生成整组 S。增益上界按各面间块的 Frobenius 范数最大行和平方估计。
上界大于一时其他照明的无源性与唯一性未决。实际截获率含所有内外面，
超出原判据仍未决。solved 只核当前驱动和残差。净功率账另加
closure_delta_W，表示末次入射重算的片出射功率减传播采用值。遗漏不能算吸收。

### Native oblique splitter / 原生斜入射分光器

For a centered native air splitter use scattering="splitter" and
chief_local=[0.6,0,0.8] or a [ny,nx,3] array of oblique unit incident
directions in component coordinates. This prescribes a local incidence
plane and AOI shared by both faces on every pass. It approximates narrow
angular spreads about those directions. A broad cone or returns with
different planes of incidence need angularly resolved scattering.
The chief does not create illumination or set a phase ramp. Supply those
separately. OS Optics evaluates its coating, phase and validity models.
Power-only records use the splitter's phase convention, never measured
phase. In transported axes the radial component reflects with −r_p and
the azimuthal with r_s. Check joint passivity for the assumed symmetric
reverse response. Re-register after changing wavelength. See tests/space_native.py
with OS Optics b5dcfee35b8551d1bc087110bab065b6b0ce49fe.

居中空气分光片给 splitter 和局部斜入射单位向量，可逐像元指定。
该主光线仅定入射面和角度，照明及相位坡度需另给。双侧对称、所有回返共用，
限窄角束，宽角或异面回返待分角求解。原生接口读取功率表、相位与适用域，
仅有功率时依原生约定给相位，非实测。径向反射系数为负 r_p，方位向为
r_s。换波长需重新登记。合成对照包含倾斜偏振片、分像元入射面和相位表。

### Directional returns and native imaging / 逐方向回返与原生成像

Use the same project with `iteration={}` and a screen such as
`dict(anchor=["component","B"], pitch_nm=500, shape=[5,5], scattering="directional")`.
Omit chief_local. On every visible pixel pair, transport the arriving
polarization, evaluate the native splitter in the actual local incidence
plane, apply the reflection and transmission **before** summing the
contributions to each output pixel. Reverse legs use their own incidence.
At transverse direction norm ≤ 1e−12 use local y for s and x for p.
All visible legs must be covered, even with zero drive. The coating is
assumed identical on both sides. Each single-angle two-sided matrix must
be passive. The coherent pixel sum mixes angles with different coefficients,
so local deficits are only bookkeeping. Apparent whole-screen power gain
above 1+1e−10 gives unresolved_angular_gain unless interception already
failed. A small residual does not certify a passive angular operator.

For a native thin lens supply e.g.
`dict(anchor=["component","L"], pitch_nm=500, shape=[48,48], scattering="thin_lens", piston_rad=.3)`.
Use a centered circular aperture in air. The rectangular patch must cover
the pupil. Pixel centers outside the clear annulus inside the patch are
opaque, rays bypassing the rectangle are unaffected. A constant or
unrestricted tabulated lens supplies f and power T at this wavelength.
OS Optics does not specify an absolute optical path through this lens.
The caller supplies the modeled central phase in radians between coincident
input/output planes, the same for both directions. Our paraxial transmission
is sqrt(T) exp(i piston − i π r²/(λ f)) at radius r. Re-register at each
wavelength. Refine phase sampling and stop edges. No aberrations, thickness
or coating reflection. tests/space_directional.py compares two oblique
planes, a return path and finite 2f–2f imaging against the continuous
Fresnel disk integral with OS Optics b5dcfee. All inputs synthetic.

原生分光片指定 directional 和 iteration，省略主光线。每次回返按各可见像元对
的实际方向求入射面与偏振系数，先分光再相干叠加。近法向按上述阈值取局部
y 为 s，x 为 p。两侧用相同膜，所有可见方向均须在适用范围。逐角无源不保证
合并角度后的像元功率无增益，整片超限判未决，缺额不能计热。居中圆孔径
薄透镜按上式另给双向共用中心相位，原生模型无绝对光程。常数或无限制的表格
模型提供焦距和功率透射率。采样矩形内孔外遮挡，矩形外可绕过。近轴二次相位，
不含像差、实体厚度及反射。换波长须重新登记，分别检查相位和孔径采样。

### Hot film returns / 热膜多窗回馈

```sh
python -BI -m os_photonics.space_feedback --example | python -BI -m os_photonics.space_feedback
```

Use space_feedback.solve with film from film_array.solve and bench from
space_field.solve without drive. The example has two rear faces, one
shared splitter and a third observation window. Each ports row maps a
patch, zero-based state and side (front or rear) to two distinct global
bench mode indices in s,p order. Give coupling as two passive complex
pairs mapping outgoing √W at the film face to those window modes and
the time-reversed incoming modes back to the film with the same factors.
Include all extra phase and polarization signs. This assumes reciprocal
diagonal connections and a common optical frequency and phase reference
for connected states. Do not duplicate incoherent states on a coherent
bench. Keep independent incident drives on the film. Optional bench
illumination is additive and stays fixed across steps.

For each pass recompute film heating, then the full optical return. Check
the unrelaxed complex input residual in √W, the film temperature residual
and bench status separately. Transient power_scale applies to external
film illumination only. Repeat a backward Euler step from the same previous
temperature until feedback converges. No optical time of flight, uniqueness
or stability guarantee. Budget repeated solves and history storage.
tests/space_feedback.py checks against direct matrix elimination at final
temperatures and exercises a heating/cooling schedule.

按上例使用 film_array 的输入和无 drive 的光路。ports 按膜区、从零编号的状态
与前后面指定两个不复用的全局模号，依次代表 s,p。coupling 为双向共用的两个
无源复数对，应含膜外表面到窗的附加相位和基底符号。相连通道须同频、同相位
参考，不得把非相干状态当相干光。光路附加照明不随膜曝光改变。每次回返重算
热膜和光路，检查未松弛的复振幅残差、热残差与光路状态。瞬态仅缩放膜外加
照明，同一时步总从上一步温度重算。忽略光学飞行时间，未证明解唯一或稳定。

### Folded thick imaging trains / 折叠厚透镜光路

Use an installed OS Optics (tested at 1d9c85ddb706a3e8d6a5bd394435c904dc61062e)
and NumPy. See tests/space_relay.py for a two-singlet, two-fold assembly
and a separate two-plane-wave flux check. All inputs there are synthetic.
The JSON CLI is `python -BI -m os_photonics.space_relay` on stdin, or
append `--bench` to produce a reusable passive mode map.

```python
from os_optics import builders as b
from os_optics.contracts import ProjectSnapshot
from os_photonics import space_relay
project = ProjectSnapshot(components=(
    b.laser("S", wavelength_nm=600),
    b.singlet_lens("L", position=(1,0,0), r1_mm=1, r2_mm=-1,
                   thickness_mm=.1, clear_radius_mm=.05, material="N-BK7")),
    observations=(b.observation_plane("D", position=(2,0,0), normal=(1,0,0)),))
route = dict(project=project.model_dump(mode="json", by_alias=True),
             wavelength_nm=600, source="S", train=["L"], observation="D")
print(space_relay.register(**route)["path"])
```

Choose the ordered component IDs. Only the named path is followed.
Supply a centered source field explicitly in place of the laser profile.
The engine reads its launch axis, air medium and single vacuum wavelength.
The path uses the snapshot poses without actuation. It requires on-axis
uniform transparent isotropic spaces, bare spherical or plane refractions
(local +z travel), front flat mirrors with scalar phases in s,p and ideal
or constant power coating, and a normal observation with optional centered
circle. Each leg lists the incoming axes (columns), vertex in mm, phase
index, length and carrier group delay. A fold reflects **all** grid axes,
so one reflection makes a left-handed frame. Read detector samples in
that transported frame. For native observation coordinates transform by
native_axes transpose times axes. Source and terminal apertures outside
the FFT patch have no extra samples.

Call `space_relay.solve(**route, pitch_nm=p, field_sqrt_W=u)` with
[y,x,2,re/im] complex pairs, centered pixel locations and exp(−iωt).
The two components are power waves in the unfolded transverse basis.
The unitary FFT uses shortest-rotation transverse polarization per
propagating bin and exp(+i kz L). For cosine c each vector electric wave
gets 1/sqrt(c), and its normalized magnetic wave is direction cross E.
normal_W integrates Re(E cross H*) over each pixel by midpoint sampling
before the observation mask. The scaling includes pixel area and the
time-average factor. intercepted_W and outside_W split this signed sum
including angular interference. A finite patch of that flux can differ
from retained_W, the positive squared envelope norm after clipping used
for mode projections. The latter plus rejected_W (grazing and evanescent),
clipped_W and diverted_W summed across legs balances input_W. Diverted
power includes discarded reflections and mirror deficits. No heat is
inferred. Check pitch and periodic wrap by increasing grid dimensions.

Each vertex uses 2 sqrt(n1 n2)/(n1+n2) and quadratic sag phase
π(n1−n2)r²/(λ R), with separate angular propagation across the center
thickness. Mirror pupils are projected along the chief ray. This is a
paraxial interface model. It omits ghosts, high-angle Fresnel variation,
surface aberrations beyond quadratic order and coupling to other paths.

Use `space_relay.bench(**route, pitch_nm=p, launch=U, collect=V, routing=C)`
with orthonormal mode lists on that grid. The passive complex matrix C
maps m collected overlaps to n source returns then m terminal channels
(n+m rows by m columns). Supply this external coupler explicitly, including
all phase conventions and s,p registration. Pass the result as bench to
space_feedback.solve, linking only launch modes, or in film_lots feedback
exposures. The reduced operator includes the carrier phase. Its envelope
delay is ΣL n_group/c on axis, shared across modes. A steady solve assumes
constant drive. A transient starts dark at t≤0, holds the first endpoint
back to 0+ and linearly interpolates complex amplitudes between endpoints,
including the current feedback iterate. Inspect delayed_drive, emitted,
uncollected_W and the residual separately. Refine steps to resolve onset,
delay and temperature. No pulse dispersion or coupler delay is included.

用原生工程指定光源、顺序元件和观测面。只追所列同轴顶点与平面折镜，
输入复场另给。折后坐标可能是左手系，像元和偏振均沿折后轴表示。
均匀透明介质内保留厚度和角谱传播，曲面采用近轴二次相位、法向菲涅耳
透射，不含鬼像和高阶像差。逐间隔分别检查截止、裁切与未跟踪分支。
局部有符号相干通量与正定模投影分列，扩窗和减小节距需另验。
外接被动矩阵给定回送、终端模式和相位参考，热膜批次沿用原曝光门。
载波相位已含，复包络按轴上群时延回送，零时刻及以前无光，
首步内取首末点值，后续在相邻步末间线性插值。未计耦合器延时与脉冲色散。

## Native branches and common-clock gates / 原生多分支与共同时窗

Use NumPy, SciPy and OS Optics for compilation. Pass a read-only
ProjectSnapshot JSON object. The source selects pose, medium and vacuum
wavelength. Its native intensity, phase and beam profile are replaced
by the supplied complex field at the source origin. Each listed face
overrides native path selection including trace_fresnel_reflection.
No search for unlisted blockers, alternative branches or mount shadows
is made. Choose a detector facing along each arriving chief (positive
direction cosine). The observation may be attached to a device.

```python
from os_photonics import space_paths, space_comb

# P is a native window. F looks backward and D forward.
exits = space_paths.ghosts([["P", "front"], ["P", "back"]], max_reflections=4)
route = dict(project=project, source="A", observation="D",
             wavelength_nm=600, pitch_nm=400)
direct = space_paths.solve(**route, branch=exits["rear"][0], field_sqrt_W=field)
channel = dict(**route, branches=exits["rear"], launch=U, collect=V, routing=C)
bench = space_comb.bench(channels=[channel, other_wavelength_channel])
answer = space_comb.solve(bench=bench, film=film, ports=ports,
    max_passes=30, tolerance_sqrt_W=1e-11,
    windows=[dict(gate_s=[0, 1e-12], analyzers=[v1, v2])])
```

Each API shown accepts JSON on stdin and prints JSON with
`python -m os_photonics.space_paths` (add `--ghosts` for enumeration)
or `python -m os_photonics.space_comb` (add `--bench` for compilation).
See tests/space_paths.py and tests/space_comb.py for complete synthetic
jobs. Enumeration assumes a supplied ordered refracting stack, reverses
travel at each reflection and reports excluded prefixes in truncated.
Count grows combinatorially. For folded optics explicitly list
[component, surface_id, "R" or "T"] per encounter including repeat hits.
Chief rays must intersect the selected planes or spherical caps in order.
Use uncoated transparent interfaces, front mirrors or native air splitters.
A total internal reflection supports only R. The path report retains each
hit, unfolded transverse frame, transported Jones matrix, clipped and
cutoff watts and power diverted from that single branch. Diverged paths
share upstream fields, so never sum those deficits across branches.

The same centered [y,x,2,re/im] power grid and carrier sign as space_relay
apply. Each gap uses periodic propagating angular spectra. Interfaces use
chief Snell and Fresnel coefficients in s,p with local tangent-plane
projection, a square-root area Jacobian and quadratic spherical sag.
For incoming and outgoing directions d,e the sag contributes phase
2π (n₁d−n₂e)·normal sag/λ. Bilinear interpolation with dark padding
has signed remap_deficit_W including finite window and interpolation
error. Output uses native observation x,y, shortest-rotation polarization
and a carrier ramp from the chief hit to each pixel. This is a paraxial
envelope model, including at the tilted detector. It ignores diffraction
over the local sag and tilted depth, high-order aberrations, near fields
and polarization variation across the cone. Refine pitch, patch and
branch count, and resolve the ramp. Check residual power and image motion.

Each carrier has its own project, geometry, grid, orthonormal launch U
and receive V, and passive C as in space_relay.bench. Supply the same
clock and phase reference across carriers. The complex column transfer
includes optical phase to the observation origin. Group delay and
material_gdd_s2 use ΣL n_group/c and ΣL k₂/c² including the final axial
projection to that origin. They exclude angular dispersion derivatives,
diffraction delay, interface and external coupler phase derivatives.
Sample dispersive pulses across carriers. Each individual envelope
only shifts by the branch delay with the same interpolation as space_relay.
The sum of spectral norms per carrier must be ≤1, a conservative sufficient
passivity check that can reject physical cancellations. Columns retain
uncollected power before C. The film port index order is launch then
receive for each carrier consecutively. Connect launch modes only.
All wavelengths heat the same transient film by summed cycle-averaged
powers, with no beat heating. Use space_comb.solve directly for this
multiwavelength readout. The older film_lots detector takes one wavelength.

Each gate uses one analyzer v per carrier (complex pairs, norm ≤1)
acting as vᴴ on the terminal vector. Include the receiving mode and
relative phases in these analyzers. space_comb.gates(bench=bench,
history=answer["history"], windows=windows) can re-read converged
transient results offline. It splits at every delayed emission knot,
integrating the squared coherent sum with exp(−iωt), t measured from
schedule start. Legendre moments of degree 0–2 integrate each linear
envelope product. pair_J contains real ordered pairs, including both
orders of each beat. Energy is for an ideal common square-law receiver.
Refine thermal steps and optical carriers independently. Long clocks
may lose beat phase precision.

在只读原生工程上逐面列明透反分支，源位姿、介质和真空波长取自工程，
复场与相位由调用方在源原点给出。按顺序列出的折射界面可枚举两侧鬼像，
超阶前缀另列。未列遮挡、支架及其他支路均不追踪，不能跨路径累加共同段损耗。
倾斜平面和偏心球面按主光线折反、切平面投影、面积因子与二次矢高传播。
观测面按原生横轴输出，含命中点至像元相位坡度。近轴包络忽略局部深度的
衍射、高阶像差与锥内菲涅耳变化。检查周期回卷、双线性零填充的带符号
重采样差、裁切、遗漏模式、分支阶数及倾斜相位采样。

各波长独立编译多条延迟路径，端口依次为每个波长的发射、接收模，
热膜只接发射模。传播相位参考到观测原点，群延迟与材料二阶色散只取
固定路径及末段投影，不含角散、界面及外接耦合器的相位导数。
用多载波表示色散，单个包络只平移。各分支矩阵范数之和检查偏保守。
热膜共用温度和时钟，各谱功率相加，不含拍频加热。接收检偏复向量用
共轭内积，明确共同零时刻与相位，按延迟节点分段积分相干平方律读数。
有序频对含正反两项，长时间拍频相位与步长误差需另验。全部示例为合成数据。

### Discover native routes and resolve the detector / 原生寻路与面内延迟

With the same route, field and modes as above, replace the explicit list
by finite exploration limits. Both limits count encounters along one path.

```python
limits = dict(max_hits=8, max_reflections=5)
options = dict(vector=True, pixel_delays=True)
packet = space_paths.discover(**route, **limits, **options, field_sqrt_W=field)
channel = dict(**route, **options, discovery=limits, launch=U, collect=V, routing=C)
bench = space_comb.bench(channels=[channel])
```

Run `python -I -m os_photonics.space_paths --discover` with the same JSON
arguments. See tests/space_discover.py for synthetic projects. The installed
OS Optics lower_scene and intersect select the nearest forward chief hit
in global mm, including mount rings and finite supports. Separate faces
beyond the native minimum advance (tested with 1e−7 mm). Near ties fail.
All supported bare refracting faces branch even if the native ray tracer's
optional ghost flag is off. Centered circular stops transmit with clipping.
The named forward observation terminates collection. Other passive planes
are ignored and active absorbing planes stop the chief. A clear unsupported
interaction fails. Check that the chief represents the beam. An off-chief
dump, partial shadow of an unrelated optic, light skirting a mount,
component envelope solids and scattering into new directions are outside
this model. Cost can grow exponentially.

Inspect branches, arrivals and terminals before using the bench. No arrivals
gives a zero packet and cannot compile into a bench. Each terminal reports
escape, blocking, absorption, no propagating transmission or a limit.
prefix_W is power at the last processed plane before further propagation
(zero for an excluded nonpropagating transmission), not measured heat or
a bound on coherent leakage. A hit limit excludes the next optical face.
A reflection limit reports the outgoing rejected prefix after scattering.
coherent_W uses the complex sum at this carrier. sum_arrival_W omits
interference. Neither measures total energy across all possible exits.

With vector enabled, the **last** periodic angular spectrum is evaluated
directly at the tilted detector pixels. Rotate transverse bases to each
order by shortest rotation and multiply by √(cos_out/cos_in) in the
pixel power convention. Cost is quadratic in pixel count with tiled
phase evaluation. The final path row reports excluded backward/grazing
power (included in remap deficit) and incident power in orders above
detector Nyquist (still sampled). Periodic copies and projection can
increase sampled power. For example the synthetic oblique plane wave
gives 0.936/0.8 = 1.17 over equal areas. Keep the passive routing check.

With pixel_delays enabled the delay offset from the observation origin is
n_group d·Δr/c using the final chief d. This is a common local envelope
slope across Fourier orders. It excludes angular dispersion and group
delay variation from focusing or material gradients across the pupil.
Each group of equal pixel times contributes a separate coherent tap.
path_index points to the shared path_reports in that channel. The norm
test may reject a sum of many delayed projections. Inspect discovery per
launch mode and refine the time steps and limits. Both switches also
work on prescribed paths and default to false.

用两个上限代替指定支路。只读原生工程按主光线每次取最近正向交点，
识别支架、吸收面、圆形光阑与有限支撑。裸折射面即使未开启原生鬼像
标志也追踪反射。指定正向观测面终止收集，其他非吸收观测面不截光。
相距过近的面或不支持的相互作用报错。路径数量可能指数增长。未命中
主光线的局部遮挡、绕过支架的边光、外壳和散射支路未计。无到达时
返回零场，不能编译。检查每个发射模的逃逸、遮挡、吸收、不可传播、
超遇面次数与超反射次数记录。前缀功率指最后已处理面处的功率，
不可传播透射记零，不能当作热量或相干漏光上界。超反射次数记录
散射后被截断的反射，超遇面次数在下一面之前停止。相干场和的功率
与各路功率直接相加分别输出。

vector 只在末段逐级次旋转矢量并在倾斜面实际像元位置合成，按出入
方向余弦比的平方根归一。周期复制和投影可能增大有限窗功率。末行列出
舍弃的背向和掠射功率以及仍被采样的超奈奎斯特级次入功率。计算量随
像元数平方增长。pixel_delays 在观测原点时延上叠加末段主光线的
面内群延迟，等时像元共用一项相干传递。各级次包络采用相同斜率，
未计聚焦、面内材料变化及角散引起的时延变化。按 path_index 查阅
共用路径报告，检查保守的无源判据，逐步加密时步与路径上限。

#### Partial shadows / 局部遮挡

For thin planar stops and beam dumps add `pixel_masks=True` to limits
in the discovery example, also for space_comb. This overrides the
chief-only decision on these surfaces. Project every sample parallel
to the chief onto each mask. OS Optics defines support and aperture.
A stop blocks its mount outside the opening. A dump blocks its support.
Samples outside support bypass the mask. A nonempty shadow inserts
[component, surface_id, "M"] in the path and counts against max_hits.
The grid propagates to the chief crossing of the extended plane, masks
the complex field there and diffracts over the next gap. Use the same
grid to replay M. Inspect masked_pixels and clipped_W on each path,
including masks in terminal records. A completely opaque grid ends as
opaque_mask. Shared masks must be counted only once per common prefix.

Use separated planes, common medium on both sides and no scatter,
walls or edge profiles. Resolve the projected mask and check periodic
wrap. This does not resolve intersections between masks, diffraction
through local tilt depth, partial illumination of curved optics,
or partial interception by another observation.

在上例 limits 添加 pixel_masks=True，分谱编译同用。对薄平面光阑和
吸收片，按主光线方向逐点投影，原生支撑外可绕行。光阑挡住开口外的
支架，吸收片挡住整个支撑。非空阴影插入 M 步并计入遇面次数，在延长面
与主光线交点的横截面裁切复场，随后继续衍射。复算保持网格不变。
检查各步 masked_pixels 与 clipped_W，终止记录也有 masks，全遮挡
标为 opaque_mask。共用前缀避免重复计损。限分离、无散射和无侧壁
边形的平面，两侧介质相同。检查投影采样与周期回卷。未解相交遮罩、
倾斜深度内衍射、旁轴局部命中曲面及其他观测面的局部截光。

#### Curved shadows and angular clocks / 曲面阴影和逐方向时延

```python
limits = dict(max_hits=8, max_reflections=5, pixel_masks=True)
options = dict(vector=True, angular_delays=True)
packet = space_paths.discover(**route, **limits, **options, field_sqrt_W=field)
print(packet["branch_budget"])
channel = dict(**route, **options, discovery=limits, launch=U, collect=V, routing=C)
bench = space_comb.bench(channels=[channel])
```

For sphere and sag absorbers, pixel_masks uses native OS Optics intersections
of parallel rays from the envelope grid. The mask plane is the farthest
sampled hit. mask_depth_mm gives the nearest and farthest advances from
the last reference plane. Use separated, single-valued shadows in a common
medium. Sampled depth conflicts with another candidate are rejected. Refine
the grid and check the plane shift. Diffraction inside the shadow depth,
scattering, partial reflection or refraction and light around component
solids are unresolved.

In branch_budget, add arrival_W, the values of terminal_W, rejected_W
(nonpropagating grid orders), clipped_W, interaction_deficit_W and
remap_deficit_W. residual_W compares their sum to the input. Shared
apertures count once before splitting. limited_W is already in terminal_W.
Remapping includes final backward rejection and may have either sign.
This is a sum over paths before interference, with finite prefixes at
truncation. It gives no bound on coherent leakage or absorbed heat.

With vector and angular_delays, keep transverse spatial frequency fixed
while differentiating propagation phase on the **last** leg. For order j
and active pixel i, use angular.prior_s + axial_s[i] × inverse_cosine[j].
Here axial_s includes detector tilt and material group index. For the
positive spatial phase convention, multiply amplitude_sqrt_W[j] at the
chief hit by exp(2πi cycles_per_mm directions[j]·offset_mm[i]) and sum
in detector coordinates. The bench projects the delayed contributions
onto collection modes and combines identical times within each path.
If pixel_delays is also requested its chief values remain diagnostic.
Earlier legs share the chief delay. The model freezes interface matrices,
directions at the carrier for polarization and the spatial spectrum at
the start of the final leg. Use narrow envelopes away from order cutoffs.
The number of taps can grow as orders times pixels. The sum-of-norms
passivity test remains conservative.

球冠或 sag 吸收体启用 pixel_masks 后，按主光线方向逐样点调用原生求交。
mask_depth_mm 是距上一截面的采样深度范围，在最远命中截面裁切复场。
仅用于分离、单值、同介质的阴影。检查网格加密引起的截面漂移。未计深度内
衍射、局部折反射、散射及实体绕行。分支账 branch_budget 按路径功率求和，
共同前缀只计一次。截断功率 limited_W 已计入各终止项，重映射差可为负。
残差小只说明分账一致，不能限制相干漏光或直接转为热。

vector 和 angular_delays 同开时，末段按固定横向空间频率求相位导数，
逐像元逐方向时延为 prior_s 加 axial_s 乘 inverse_cosine，含倾斜面和
材料群折射率。前段沿用主光线，投影后同路径等时项合并。另开的
pixel_delays 只作主光线对照。限远离截止的窄带包络，冻结末段入口角谱及
界面响应。检查延迟项数与无源判据。安装后运行
`python -BI tests/space_curve.py`，合成球冠、抛物面、双方向门积分和
倾斜面相位差分对照使用 OS Optics 2a8831081b4629a4695d88df8b34fef1d9f00e09。

#### Direction changes between legs / 段间方向转换

Add `max_delay_fields=64` to options above for every propagation leg.
It requires vector and angular_delays. In space_comb.bench put all three
keys on each channel. The discovery pass there finds routes before
delay expansion. Each prescribed or discovered route is replayed from
launch. At every intermediate plane, split the propagated field by
transverse spatial frequency magnitude, increment each history time by
the axial group delay divided by that order's direction cosine and add
complex fields for identical times. Apply the aperture, polarization,
remapping and phase operations to each field before its next transform.
Each angular.histories entry replaces prior_s and amplitude_sqrt_W
in the last-leg formula. Sum the delayed contributions coherently.
The original unsplit field and power ledger are carrier diagnostics.

The budget caps distinct intermediate times per leg per path, including
zero fields. Overflow raises an error. It does not cap final taps, bytes,
pending routes or FFTs. Time and memory can grow exponentially. The model
keeps carrier geometry, remapping, sag phase and interface coefficients
fixed. It resolves propagation group delays, excluding their higher
dispersion and any interface phase slope. The passive norm check still
applies. See tests/space_train.py for an analytic central mask and
a dispersive parallel plate.

在上述 options 加 max_delay_fields=64 可将逐方向时延扩至全部传播段，
编译时放在每个 channel 上。各中间面按横频半径拆分，累加该段轴向群时延
除以方向余弦，等时复场相加。逐项裁切、变换并传播至下段，允许方向混合。
按 angular.histories 中各自的 prior_s 和 amplitude_sqrt_W 代入末段公式
再相干求和。原复场和功率账仍按载频计算。上限只约束每路每段不同中间时刻数，
包含零场，超限报错。末段延迟项和分支另计，开销可指数增长。几何、重映射、
面形相位和界面系数按载频固定，未计界面相位斜率与高阶色散。

#### Diffraction inside a shadow / 遮挡深度内衍射

Set `mask_slices=8` with vector=True on space_paths.discover, solve
or a space_comb.bench channel. Keep pixel_masks=True in discovery and
use the same mask_slices in replay. Each M encounter still counts once
against max_hits. Project a thin absorber or stop along the chief as
above, including planar tilt in the sampled depths. Split the range
of intercepted axial distances into equal bins. For each occupied bin
march to its last hit and zero both transverse amplitudes at **only**
the samples hit in that bin. Early shadows can refill. A reverse
pass samples the surface again in its new frame and propagation order.
Read mask_plane (zero-based within that encounter) and mask_depth_mm
(relative to the encounter entrance) in each path row. length_mm
is the step from the preceding plane. Clipping and rejected orders
enter branch_budget once per step on each shared prefix.

With angular_delays=True and max_delay_fields set, each step carries
all delay histories through diffraction. Omit mask_slices for legacy
chief-plane planar and last-hit curved masks. Check depth bin count
separately from pitch, periodic wrap and path truncation. Use separated
surfaces with one forward intersection per sample. This is a staircase
of thin nonreflecting screens in a transparent medium. It ignores
evanescent transfer, edge currents, field boundary conditions on the
sloped material, and volume occlusion. Closely spaced cuts can be very
sensitive to removing nonpropagating orders. See tests/space_depth.py
for synthetic direct Fourier sums, tilted masks and delayed reverse
passes between native splitters with the OS Optics revision above.

在 space_paths.discover、solve 或 space_comb.bench 每个通道加
mask_slices=8 和 vector=True，发现时另设 pixel_masks=True。每次 M
命中只计一次，按采样深度等分，含平面倾斜。各非空分段在最远命中点
仅遮掉本段两偏振样本，再向下段衍射，允许阴影重新受光。反向重新采样。
每次遇面 mask_plane 从零起，mask_depth_mm 相对该次入段，length_mm
相对上一截面。开启 angular_delays 和 max_delay_fields 后逐段保留
方向时延。不设 mask_slices 保留旧模型。限分离、单值、无反射薄屏，
未解近距倏逝波、边缘电流、斜面边界和实体遮挡。分别核对深度分段、
横向采样、周期回卷和回程截断。

#### Finite delayed recirculation / 有限次时延回送

For a fixed linear instrument, use the first n routing rows for
reinjection into the same n launch modes. The last m rows are the m
terminal readouts. Compile one pass as above, then run

```python
expanded = space_comb.echoes(bench=bench, max_returns=2, max_products=10000,
                             loop_delays_s=[1e-14])
energies = space_comb.gates(bench=expanded, history=history, windows=windows)
```

The example has one optical carrier. Supply a nonnegative extra
envelope delay per carrier or omit for zero. Include carrier phase,
loss, mode conversion and any combiner factors in routing. Use an
external launch history **before** recirculation. No thermal evolution
or nonlinear device acts within this loop. For a changing film use
the original space_feedback history instead.

For each pass split tap A into launch B and readout D. Start with the
identity at time zero. For each pending matrix P at s, accumulate AP
at s plus the tap delay. Emit DP with zeroed launch rows. Feed BP to
the next pass after the extra delay. Equal floating times sum within
a pass. The expansion includes the direct pass and up to max_returns
repetitions. max_products caps matrix products across carriers and
passes. Both input and result must pass the existing sum-of-norms
test. Inspect single_pass for the underlying optical truncations.

orders reports the sum Q of spectral norms still queued per pass.
For b = sum of norms of B below one, omitted_gain_bound is
Q times the sum of norms of D divided by (1−b) after the last pass.
Multiply by the maximum input modal vector norm over time to bound
the omitted output amplitude norm in this discrete operator. A null
bound leaves the tail unresolved. This excludes untraced optical
branches and sampling errors. Run `python -BI -m os_photonics.space_comb --echoes`
with the keyword object on stdin. tests/space_echoes.py independently
sums synthetic pulse paths and checks a two-mode matrix polynomial.

固定线性仪器可将 routing 前 n 行回送到发射模，后 m 行作读出。上述
单频示例保留直达和两次回送。loop_delays_s 按载频给额外包络延迟，
默认零。载波相位、损耗、合束和混模系数须计入 routing。history
给回送前外源，环内不更新热态或非线性器件。各次按延迟累加矩阵积，
同次浮点时刻相同才合并，输出发射行清零。max_products 限全部频率
总乘积数。原始与展开后都核无源充分条件。末次待回送矩阵范数和乘
读出范数和、再除以一减回送范数和，给出 omitted_gain_bound。
乘输入模向量范数的时间上界即为省略回次的输出振幅上界。空值表示
未决，另查 single_pass 光路截断与离散误差。

#### Dynamic optical return / 动态光路回送

Use a **one-pass** space_comb.bench, including the multi-depth bench
above. Keep the first n routing rows for feedback and the last m for
readout. The thermal junction replaces the fixed reinjection rule.
See tests/space_dynamic.py for a synthetic native sag example with OS
Optics b13db29eb43cc641a0f6746c14c2733fd69b2b44. A standalone JSON case runs with

```sh
python -BI -m os_photonics.space_dynamic --example | python -BI -m os_photonics.space_dynamic
```

Call space_dynamic.solve(**space_dynamic.example()) or supply these inputs.

* bench sets carrier wavelengths in nm, mode order, reference planes
  and polarization bases. Use complex [real, imaginary] pairs in the
  same carrier convention exp(−iωt). Each frame gives end_s and source,
  one n-vector in √W per carrier, constant from the previous endpoint
  (initially zero seconds) inclusive. All optical prehistory is dark.
* temperature_K is an increasing grid of at least two nodes. couplers
  contains one table per carrier with a passive 2n × 2n complex matrix
  per node. It maps [external source, arriving feedback] to [new launch,
  unused output]. Interpolate complex entries linearly, including loss
  from chords between phase samples. Refine the temperature grid.
* Supply temperature_K per frame, or a single thermal object with
  initial_K, bath_K, capacity_J_K, conductance_W_K and heat_fraction.
  The junction uses the temperature at frame start, including for
  returns from earlier frames. Within a frame the temperature evolves
  by the exact lumped heat equation for each constant-power interval.
  Only heat_fraction of junction loss heats this node. Refine frame
  duration for the sampled optical update. A required temperature
  outside the grid gives uncovered_temperature.
* Optional filters lists one causal FIR per carrier before propagation.
  Use a list of n × n matrix terms with nonnegative delay_s, or null
  for identity. At envelope detuning Ω the transfer is the sum of
  matrix times exp(iΩ delay_s). Include carrier phase in matrix.
  This supports calibrated dispersion over the caller's band. It
  does not infer broadband material response from a central index.
* windows uses the same gates and analyzers as space_comb.gates.
  The event queue evaluates every delayed launch change before the
  final endpoint, with no fixed return count. Equal floating times
  combine. A delay too small to advance the clock gives unresolved_clock.
  max_products counts FIR × bench products and delayed matrix-vector
  products across all carriers. unresolved_budget returns through_s
  and the completed prefix without gates. Setup alone may exceed the cap.

For each combined tap A allocate a fraction of launch power proportional
to its spectral norm to an ideal delay (uniform for all-zero matrices).
The sum of norms must be at most one within numerical tolerance, making
the delayed combiner contractive by Cauchy-Schwarz. budget splits source_J
into read_J, dump_J, junction_loss_J, bench_gap_J (allocated arrivals
minus coherent bench output) and in_flight_J (allocated launch minus
arrivals). This accounting realization is nonunique. Neither gap nor
in-flight energy measures material absorption. residual_J retains signed
roundoff. Thermal and energy sums treat different carriers incoherently.
Only gates include coherent beats. Check physical branch coverage in
the input bench separately. The geometry, group delays and FIR remain
fixed, with no moving boundaries or spatial heat diffusion in the junction.

用单程 space_comb.bench 的前 n 行回送、后 m 行读出。各帧从前一
end_s（初始零秒）起左闭右开，帧前无光。source 按载频给 n 个复振幅
[实, 虚]，单位 √W，沿用原模基、参考面与 exp(−iωt)。每个载频在
temperature_K 各节点提供无源 2n × 2n 复矩阵 couplers，依次将外源
与到达反馈映为新发射与闲置输出。逐项线性插值可能产生额外损耗。
逐帧指定温度，或给单热节点初温、浴温、热容、热导与损耗转热比例。
帧初更新耦合器，帧内逐恒功率段解析演化温度。跨帧旧光按到达帧回送。
另核温度网格与步长，越界保留 uncovered_temperature。

filters 每载频给发射后、传播前的因果有限冲激响应，空值为单位阵。
包络偏频 Ω 下逐项累加 n × n 复矩阵乘 exp(iΩ delay_s)，矩阵含载波
相位。须另核适用带宽。几何和原生路径延迟固定，未自动推断宽带材料
或空间热扩散。事件队列追至末帧，浮点时刻相等才合并。max_products
含编译与逐延迟矩阵乘积。预算不足或时钟分辨率不足分别保留
unresolved_budget、unresolved_clock 和已算前缀，无整门结论。

合成延迟项按谱范数占比分配功率，全零时均分。范数和在数值容差内
不超过一才能给无源保证。源能量分为读出、闲置输出、结点损耗、延迟
到达分配量与相干输出之差、尚在途分配量。后两项依赖分配模型，不能
当成吸收。保留有符号余差。热与能量账按异频非相干，只有 windows
门计拍频。未追迹的物理路径仍须另查。

### Distributed dynamic interfaces / 多区动态界面

With NumPy, SciPy and OS Optics (tested at b13db29), run

```sh
python -BI -m os_photonics.space_network --example | python -BI -m os_photonics.space_network
python -BI tests/space_network.py
```

Use `space_network.solve(**space_network.example())` for the same synthetic
two-sheet resonator. Each distinct vacuum wavelength_nm has its own
named ports. In each carrier, partition the sources and all path receive
names among interface inputs, and partition the read, dump and path emit
names among outputs. Each path connects its emit modes to receive modes in
the listed order. Supply space_comb.bench channel arguments except routing
(identity collection) and wavelength_nm (from carrier). Optional path
filters use space_dynamic FIR syntax. Register local frames, polarization
signs and interface reference phases explicitly when connecting paths.
The example unfolds each direction as a separate 60 µm native vacuum leg
with common linear polarization. Port waves use √W, [real, imaginary],
exp(−iωt), and the source and observation planes of each native leg.

Each interface samples the start-of-frame temperature of its zero-based
zone. At temperature_K knots supply either

* matrix with one complex row per output then one per absorb entry,
  and one column per input. The whole matrix must be contractive.
  Independent absorption amplitudes deposit their squared norms into
  the indicated zones. Linear interpolation acts on complex amplitudes.
  The remaining deficit, including interpolation loss, stays unassigned.
* sheet with complex normalized surface admittance Z₀σ, real part
  nonnegative, linearly interpolated before solving. Both sides are
  vacuum at normal incidence. Order inputs and outputs left then right
  with the same tangential electric axis. The local field is
  2(left+right)/(2+Z₀σ). Subtract each incident amplitude for the
  corresponding outgoing wave. Set absorb to [zone] for Joule heating.

Frames supply end_s and source arrays as in space_dynamic, one vector per
carrier in sources order. The initial field is zero. At a frame boundary
all arrivals see the new interface even if launched earlier. Gates use
space_dynamic analyzers in read order. Only gates mix distinct carriers.
Each zone has initial_K, bath_K, capacity_J_K and conductance_W_K to its
bath. Add links [i,j,W/K]. The solver diagonalizes the capacity-weighted
conductance matrix and integrates temperature and heat flow over each
constant-power interval. Check thermal.residual_J per zone after storage,
bath rejection and signed net link export. budget counts absorbed_J once,
separately from unassigned_J, bench_gap_J and in_flight_J. Never convert
uncollected native light or delay allocations to material heat.

Check status and through_s. Temperature coverage is required at each
frame start. max_products counts tap compilation products and each
event's delayed and interface matrix-vector products. Native path
discovery and thermal work have separate costs. A setup overrun reports
a lower bound only. Refine frames, thermal zones, native fields and
retained paths separately. Geometry and propagation taps remain fixed.
Moving interfaces, intra-frame optical drift, unknown branch losses and
untraced paths remain outside this model.

每载频用独立的具名端口，把外源和各段到达模逐一接到界面输入，界面输出
逐一接到读出、闲置端或下一段发射模。原生路径沿用 space_comb 的 channel，
省略 routing 和 wavelength_nm，按模序直接收集，频率由载频给定。可加
space_dynamic 格式的发射滤波。路径两端为参考面，接线需自行配准局部坐标、
偏振符号和相位。振幅单位 √W，实虚对，exp(−iωt)。合成例把两程分别展开
为 60 µm 真空段，采用共用线偏振轴。

帧初按 zone 温度更新界面，跨帧光按到达帧处理。温度表可给联合无源矩阵，
行先列各输出再列各正交吸收通道，列对应各输入。逐项复插值，各吸收行模方
送入 absorb 相应热区，剩余差额单列。也可给真空正入射薄片归一化面导纳
Z₀σ，实部非负，先插值再解双向边界。左右端共用切向电场轴，焦耳热归入
本区。热区从零编号，给初温、浴温、热容及到热浴的热导，区间用
[i,j,W/K] 连接。恒功率段按热本征模积分温度和热流，逐区核存热、浴热、
净外送及余差。仅门读出含异频拍频。未归属损耗、未收集光及在途分配量
均不计热。

核对状态和已算时刻。预算计延迟项编译及每次事件的路径和界面矩阵乘积，
不含原生追迹及热解。编译超限仅给下界。帧初越出温表保留缺失。需分别
细化时步、热区和原生路径。几何与传播延迟固定，未求移动面、帧内光学
漂移及未追分支吸收。

### Moving optical paths / 多热区随动光路

With the same dependencies, try the synthetic two-color instrument.

```sh
python -BI -m os_photonics.space_motion --example | python -BI -m os_photonics.space_motion
python -BI tests/space_motion.py
```

`space_motion.solve(**space_motion.example())` uses space_network units,
ports, interfaces, sources, gates, heat and distinct carrier conventions.
Use native ProjectSnapshot JSON with explicit pose.position_mm. On a path,
motion maps instance_id or observation_id to a zero-based row j. Each frame
supplies offset_mm[j] in that project's world axes. At frame start translate
the original position by this vector plus motion_mm_K[j] times the column
of zone temperature changes since initialization. The latter matrix is
3 by number of zones. Use separate rows for different unfolded axes.
Keep the wiring, phase references, modal coordinates and polarizations
consistent when moving more than one terminal.

Geometry reports by frame, carrier and path include moved positions, retained
branches and compiled delays (including optional FIR). Each emitted interval
uses **its own** frozen geometry, phase and group delay through arrival.
Half-open flights list emission_s and arrival_s endpoints, complex received
field in √W before interface scattering, allocated_W and the share still
in flight at through_s. Indices refer to emission frame, carrier, path
and compiled tap within the carrier. Equal delays combine coherently before
allocation. The receiving interface uses **arrival-frame** temperature.
budget.flight_check_J compares outstanding interval energy with integrated
sent minus arrived. Thermal power excludes bench gaps and optical beats.

Every event ends at the next frame boundary, pending arrival change or
earliest newly emitted arrival. max_products charges every frame compilation
and each interval as for space_network. Discovery, overlap checks and stored
flight records add cost. A shortened path can overlap previous launches.
For simultaneous active matrices A and positive allocations w, require
the largest eigenvalue of Σ A A†/w to be ≤1 up to the same amplitude
tolerance as for static taps. This bounds collected power by allocated
power even for arbitrary coherent launch phases. If the check fails,
unresolved_overlap reports packet indices and the squared bound, without
extrapolating a gate. unresolved_clock marks unrepresentable time intervals.
This sampled translation model excludes Doppler, continuous interception,
motion work and light outside the retained branches. Check frame
and branch refinement independently. No real instrument data are supplied.

沿用 space_network 的单位、复振幅、热区、接线及门定义。每条路径用 motion
把原生元件或观测面 ID 对应到从零起算的运动行。帧初在原始 position_mm
上加本帧 offset_mm 对应的三维位移，以及 motion_mm_K 对应的三行矩阵乘
各区相对初温的温差。按各自项目的世界坐标给定，展开光路需配准方向、
偏振和参考相位。逐帧重算原生分支，geometry 按载波、路径给位置和延迟。
flights 记录发射及到达半开时段、到达复场、功率分配和剩余在途能量。
传播用发射帧的几何、相位与群延迟，接收界面用到达帧温度。
flight_check_J 对照未到时段积分和收发能差。拍频仅进门读出。

预算逐帧计编译、逐时段计传播和界面，不含寻路、重叠检查及存储。
缩程追及可能造成跨帧相干叠加，按同时到达各项的矩阵与权重核无源性，
上界超限保留 unresolved_overlap，时钟精度不足保留 unresolved_clock。
两者均仅给已算部分。合成例不含连续截获、多普勒、运动做功及
未追分支，需独立细化帧和分支。

A space_motion frame can also specify pivot_mm and rotation_rad, both
the same shape as offset_mm. Apply the world rotation vector about each
original pivot before adding the total translation. Move a parent device
to rotate an attached observation. Directions and polarization bases follow
the native pose. Flight times still use the frozen emission geometry.
For a checkpoint after k complete frames, pass stop_at=k and then pass the
returned checkpoint as resume with the same job. This saves thermal integrals,
active fields and their overlap metrics, pending arrivals, and history.
max_products remains cumulative. Gate windows can change on restart.

space_motion 每帧可另给与 offset_mm 同形的 pivot_mm 和 rotation_rad，
先绕原支点按世界坐标旋转向量转动，再加总平移。附属观测面随所属器件转动。
方向和偏振基随姿态更新，传播时延仍按发射帧冻结。以 stop_at=k 跑完前 k 帧，
将返回的 checkpoint 作为 resume 传给同一作业，保留热积分、活动复场及
重叠度量、待到达队列和历史。预算累计，读出门可重设。

### Interception at successive optical surfaces / 逐面截获

Use NumPy, SciPy and OS Optics as for space_motion. Run this synthetic
plate example with a direct branch and two internal reflections.

```sh
python -BI -m os_photonics.space_transit --example | python -BI -m os_photonics.space_transit
python -BI tests/space_transit.py
```

```python
from os_photonics import space_transit
job = space_transit.example()
first = space_transit.solve(**job, stop_at=1)
final = space_transit.solve(**job, resume=first["checkpoint"])
```

Use a native project, source ID, independent observation ID, wavelength_nm,
pitch_nm, optional vector synthesis and explicit planar R/T branches as in
space_paths. Supply increasing pulses with time_s and field_sqrt_W on the
source transverse grid, complex pairs in √W with exp(−iωt). These are isolated
envelope samples. Each body has a list of members (instance or observation
IDs), one world pivot_mm and one offset_mm and rotation_rad vector per knot
in times_s, starting at zero. Interpolate offsets linearly and orientations
by shortest constant angular velocity. Subdivide half turns and longer arcs.
Emission uses the source pose at launch. Each plane uses its own hit time,
even on later visits. Propagation uses group speed in the current medium.
At the hit, the native field calculation uses the instantaneous pose, static
Fresnel factors, finite pupil, transported axes and optical path phase.

For a plane with normal n and constant signed offset from the moving pivot,
the chief's signed distance is its relative position dotted with n minus
that offset. Over each remaining frame interval of duration Δt the change
in its derivative is bounded by Δt (2|v||ω| + r|ω|²), with relative velocity v,
angular velocity ω and larger endpoint distance r to the pivot. A positive
slope_margin_mm_s after subtracting this bound allows a bracketed single
root. Otherwise unresolved_crossing requests finer knots or a different
geometry. The test uses floating point, without interval rounding.
clock_error_s checks the independently propagated delay. arrival_s is
the chief hit, origin_reference_s includes the frozen tilted detector's
phase-reference offset. Compare pulses only within a branch. Ties or reversed
arrival order give unresolved_overtaking. Distinct branch delays can interleave.

stop_at selects a positive knot index. A paused JSON checkpoint retains
completed arrivals, future launches and fields at the last crossed face,
including direction, transverse axes, medium and path. Resume skips previously
searched frame intervals. Use trusted JSON and the same job and solver files
for both checkpoint interfaces. Digests check accidental edits. At the last
knot in_flight leaves unfinished paths explicit. No extrapolation, moving
occluder discovery, motion work, Doppler or heat is inferred. Refine knots,
spatial grid and branch lists independently. Sample powers cannot be added
as a gate energy or a complete power budget.

安装与 space_motion 相同。合成平板例给出直通及两次内反射路径。按
space_paths 给原生项目、源、独立观测面、真空波长、格距、可选矢量合成和
显式平面透反支路。pulses 按 time_s 递增，源横格复场为 √W 实虚对，
采用 exp(−iωt)。每个刚体给成员 ID、世界支点及从零开始各时刻的平移和
旋转向量。平移线性插值，姿态沿最短弧匀角速转动，半圈及更大角度须细分。
源按发射时刻放置，每次遇面按当前介质群速截获，按当时姿态算静态菲涅耳、
有限孔径、偏振和光程相位。

以光线相对支点位置投影到转动法向，减去平面相对支点的法向高度。
用上式限定每段导数变化，单调余量不足则 unresolved_crossing，不假定
唯一交点。此为浮点计算，无严格舍入界。clock_error_s 核传播时延，
arrival_s 为主光线到达，origin_reference_s 另含冻结斜面原点参考修正。
同支到达同刻或逆序标为 unresolved_overtaking，异程支路可交错。

stop_at 为正节点索引，断点保存已到结果、待发样本和上次截获处的介质、
方向、横轴、复场与路径，续算跳过已搜时段。两种断点均使用可信 JSON、
相同任务与求解器文件，摘要用于检查误改。末时刻仍在途则保留 in_flight。
不外推，不自动查移动遮挡，不计运动做功、多普勒及热反馈。需分别细化时刻、
空间格与分支。离散复场样本功率不能直接相加充当门能量或全功率账。

## Moving shutter and hot receiver / 动态遮挡和热态接收

Use the space_motion installation with OS Optics, NumPy and SciPy. Run
outside the source tree after a noneditable install.

```sh
python -BI -m os_photonics.space_sweep --example | python -BI -m os_photonics.space_sweep
```

`space_sweep.solve(**space_sweep.example())` uses a synthetic shutter,
a glass plate and two hot sheets in feedback. The shutter misses at launch
but blocks at 0.013 mm divided by c. Later launches see the direct and
twice-reflected beams. The 0.085 mm reverse leg gives 69.982 fJ read and
1.070 fJ still in flight. With 0.060 or 0.087 mm the original event clock
can become unresolved (#1990). No measurements are used.

Use the space_motion schema and checkpoints. On each channel replace any
branch list by discovery with max_hits and max_reflections. Optional
trajectory has times_s and bodies as in space_transit. Knots use absolute
time. Apply these rigid transformations **after** the launch frame's
mechanical and thermal offsets. Hold the last prescribed pose indefinitely.
The source uses its launch pose. At every encounter compare all planar
surfaces at their own group-speed crossing times, including returns.
Test native support in the inverse rigid frame. Project a thin stop or
absorber across all pixels at the chief crossing, including pixels outside
the chief footprint. Other surfaces use chief visibility. A single forward
standalone observation collects the field in its own axes. The clock uses
the chief hit. Optical phase uses the sampled detector origin, exp(−iωt)
and the space_paths polarization frames. Launch and collection modes are
orthonormal in discrete power. Each complex coefficient is a √W pair.

Inspect geometry → paths[carrier][path] → sweep for arrival matrices,
per-launch-mode columns, clock errors in seconds, clipped watts, truncations
and escape. These are unit-mode diagnostics. Use flights and budget for
actual drive energies. A fully dark path debits bench_gap_J at the last
known terminal via a zero matrix. Immediate escape with no transit time
gives unresolved_escape. With arrivals the existing norm allocation
distributes launch energy over receiver delays. Thus in_flight_J measures
storage in this discrete delay model. Neither clipping nor the bench gap
is credited as sheet heat. Only declared interface sinks drive the zones.
The overlap test still rejects uncertified combinations and suppresses gates.

One retarded operator is sampled at **frame start** and used for all launch
slices of that frame. A packet retains this operator even if a later frame
changes the thermal displacement. Reception uses the then-current interface
law. Refine launch frames, trajectory knots, grid and reflection limits
independently. Use slow motion relative to light, transparent uniform
media and narrow angular and spectral envelopes. No Doppler, motion work,
intraframe pulse stretching, per-pixel times, arbitrary FIR, curved
surfaces or edge scattering. Crossing margins and clock failures follow
space_transit and space_motion. A solved finite tree can omit later ghosts.

按 space_motion 安装，使用相同帧、热区、复端口和断点。合成例中快门发射时
让开，在 0.013 mm 除以光速时全遮挡；后帧收到直通与双反射。回程 0.085 mm
时读出 69.982 fJ，在途 1.070 fJ。改为 0.060 或 0.087 mm 可触发原时钟未决
（#1990）。没有使用实测。

每个 channel 给 discovery 的 max_hits、max_reflections，另可按 space_transit
在 trajectory 内给绝对时刻 times_s 和刚体 bodies。先施加本帧机械、热位移，
再施加刚体变换，末节点后保持末姿态。源用发射姿态，每段以当前介质群速求
各平面截获时刻，在刚体逆变换坐标检查有效支撑，按时序取最近面，回返重新求交。
薄光阑和吸收片按主光线越面时刻对全格遮挡，其余面以主光线选路。限单个独立
正向观测面，计时用主光线，载波相位以采样探测面原点为参考，沿用 space_paths
偏振基和 exp(−iωt)。离散功率正交归一，复振幅实虚对单位 √W。

在 geometry 的 paths[载波][光路] 下读 sweep 中的到达矩阵、各单位发射模的
路径、时差、裁剪和截断。实际驱动能量看 flights、budget。全暗路径通过零矩阵
在最后已知终点结算缺口，无飞程直接逃逸则 unresolved_escape。有到达时按接收
抽头范数分配发射能量。在途量是离散延迟线储能。仅声明的界面吸收驱动热区，
遮挡和光路缺口不计为膜热。追及无法证明被动时不输出门读数。

每帧起点采样一次含传播延迟的算子，帧内各次发射共用。后续热位移不追改在途算子，
接收按到达帧界面。分别细化发射帧、轨迹节点、网格和反射上限。限慢速运动、
透明均匀介质和窄带近轴包络，不含多普勒、运动做功、帧内脉冲展宽、逐像元时钟、
任意 FIR 滤波、曲面和边缘散射。沿用原单调余量和时钟判据。有限树成功仍可能漏掉高阶鬼像。

## Heated masks and pixel clocks / 遮挡片吸热与像元时钟

With the sweep dependencies, including OS Optics b13db29, run

    python -BI -m os_photonics.space_exposure --example | python -BI -m os_photonics.space_exposure
    python -BI tests/space_exposure.py

Use space_exposure.solve with space_sweep inputs. A frame can replace
source with emissions, a list of {start_s, source} starting exactly at the
frame start. Each drive holds until the next entry or frame end. Include
dark intervals. Geometry and interface laws resample at every entry using
the current temperatures. History and flight frame indices address
intervals, a zero-based list of [frame, emission]. stop_at counts complete
original frames. Resume with the returned checkpoint and same inputs.

Channel mask_zones maps native surface IDs such as X/dump to thermal
zone indices. Only assigned nonscattering planar masks thermalize their
entire clipped wave at the chief crossing. Read the complex columns in
sweep.mask_taps and actual history carrier mask_W by path index string and
surface. Use path.motion and motion_mm_K to feed temperature back to
position. A repeated hit on one assigned mask in the same discovery tree
returns unresolved_mask_return. Different paths represent independent
illuminations for heating. Optional pixel_delays=true groups equal group
times across the detector before projection onto collect modes. Delay
changes by the pixel displacement along the final chief divided by group
speed. Keep the detector fixed during each flight, with no trajectory on
that observation. Phase, power normalization and other limits follow sweep.

For channels using either option, each output row (including each clipped
polarization sample) splits weight across delays in proportion to row
norm. Cauchy–Schwarz bounds coherent received power by the sum of squared
row outputs divided by those weights, omitting zero rows. The summed
launch quadratic form must fit the identity or unresolved_allocation
results. Unallocated launch power enters the bench gap at the last delay.
Overtaking uses the weights of currently arriving packets, with unchanged
clock and gain guards. This sufficient test can reject passive paths.

合成例在一帧内发射两次，中间留暗段。首脉冲的三分之一在 X/dump 截获，
55.594 fJ 按到达时刻更新热容；热位移让下一脉冲通过。首帧末在途
166.782 fJ。斜探测器三像元分别约 64.308、148.263、64.308 fJ。把暗段
也点亮可因遮挡前后延迟末位差触发追及未决，不合并时刻或放宽判据。

沿用 sweep 的基准、单位与局限。帧内可用 emissions 代替 source，每项
给绝对 start_s 和 source，从帧首起分段保持，每段开始按当时温度重新
登记位姿和界面。历史及在途帧号查 intervals 的原帧、段号，均从零起。
stop_at 计完整原帧。channel.mask_zones 按原生面名指定热区，仅这些无散射
平面遮挡片在主光线到达时把被挡复场全部转热。按 path.motion、motion_mm_K
回馈。单位列见 sweep.mask_taps，实际瓦数见各载波 mask_W。同树重复命中
同一登记面未决，各独立光路热量相加。pixel_delays 按探测点沿末段方向的
投影距离除以群速修正到时，等时合组后再投模，观测面不可指定连续轨迹。
每行按各延迟行范数分权，检验发射功率二次型及到达权重和，剩余功率在
最晚延迟计光路缺口。判据为充分条件，未决不输出门积分。

### Double-pass imaging with a moving array / 双程成像与运动阵列

With the sweep dependencies (tested with OS Optics b13db29), run

    python -BI -m os_photonics.space_imaging --example | python -BI -m os_photonics.space_imaging
    python -BI tests/space_imaging.py

Use space_imaging.solve(**space_imaging.example()). Supply a native
ProjectSnapshot and one ordered branch of [component, surface, R or T]
choices excluding masks. Check that this is the intended specular path.
Each leg automatically inserts all intersecting native thin absorbers
(plane, sphere or sag) and planar stops. Each component with masks needs
its own mount, separate from source and specular components. Sampled
depth ranges must be disjoint and clear of the next chief interaction or
the entire moving detector range. Inspect unresolved_mask_order for
ambiguous ordering. Use mask_slices as in space_paths, refining both
depth and transverse sampling. Every slice clips the propagated wave
again, including on the return. Events use absolute seconds. Only mask
clipping becomes heat. Other aperture loss, rejected orders, diversion
to other paths and signed remapping deficits remain separate.

Use independent narrowband impulse envelopes at increasing time_s.
field_sqrt_J uses space_paths axes, phase and complex pairs with the
squared norm in joules. Each pulse samples mount translations at launch.
An absorbed impulse Q at t adds Q/C exp(−G(s−t)/C) kelvin at s ≥ t
for heat capacity C and bath conductance G. mm_K maps the rise above
the initial bath temperature into world translation. through_s covers
the trajectory and traced interactions. No mask motion during a pulse,
lateral heat flow, coherence between impulses or edge currents.

Give piecewise linear world offsets in mm from the standalone observation
pose, starting at time zero. The axes stay fixed. At each pixel solve
the intersection of its trajectory with the last chief group wavefront.
Synthesize the vector Fourier orders at the resulting world position
using exp(−iωt) and the source phase reference. All orders share the
chief envelope delay. This assumes slow motion, no Doppler work, a
periodic grid, point sampling and negligible pulse dispersion. Check
above_nyquist_J separately. detector_deficit_J includes finite aperture,
sampling and remapping after evanescent and backward exclusions. Excess
gain beyond 1e−10 of source energy yields unresolved_gain. A missing
crossing before the trajectory ends yields not_caught_by_end, with null
times for missed pixels. Possible repeated interception, invalid spacing
or clock resolution also withhold the entire readout.

Each electronics array matches the spatial grid. A_W converts pixel energy
to charge. Integrate a unit-area exponential of time constant tau_s over
[open_s, close_s), or the impulse itself for zero tau_s. dark_A is steady.
The example gives 401.576 and 420.824 fJ on the array and 389.636 fC
total photocharge. Removing the detector aperture leaves a sampled gain
excess of 3.004 and 1.821 fJ, recorded in #1990.

按上例安装复算。原生工程的 branch 只给选定的反射或透射面，逐段自动插入
平面光阑、球冠、sag 或平面吸收体。每个遮挡部件独享热容和通往恒温浴的热导，
不能兼作光源或折反面。逐段按采样深度分片并记录每次吸热，含同面折返。
深度范围相交或切入观测面运动范围时返回 unresolved_mask_order。仅遮挡损失
转热，其余裁切、分支流失和重采样差额另列。每次发射前按此前吸热与指数冷却
算温升并乘 mm_K 得世界坐标位移，单脉冲内遮挡面固定。

脉冲按绝对秒递增，彼此不相干。沿用 space_paths 的复数对、偏振轴、相位和
周期网格，场模方按焦耳计。观测面按世界坐标毫米折线平移，姿态固定。
逐像元截获末段主光线群速波前，在实际位置合成矢量角谱。忽略运动做功、
角谱间群延迟差和脉内色散。须另核周期、采样和混叠。各像元单独给 A/W、
一阶时间常数、稳态暗电流与左闭右开曝光门，零时间常数用冲激。轨迹结束
仍未追及、可能重复截获、时钟或间距未决、采样增益超差均不出电荷。
合成双程例两次入射各 1 pJ，X 与 Y 共吸收约 581、387 fJ。去掉探测孔径
时保留增益超差，不作归一化。旧 space_exposure 的判据与限制保持不变。
