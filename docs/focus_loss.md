# Focus through absorbing layers / 有损分层聚焦

~~~sh
python -I -m os_photonics --python-example focus_loss | python -I -m os_photonics.focus_loss
~~~

~~~python
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide
case = guide("focus_loss")["example"]
print(solve(**case))
~~~

Requires NumPy. Supply source provenance and a single vacuum wavelength_nm.
Use planar, nonmagnetic support_layers in order from the front host_n
(default 1, z≥0) toward the incident rear_n objective at z=−Σ thickness_nm.
Both exterior indices are positive real. Each layer uses positive real
n or [n,κ] with κ≥0 in the transverse plane and optional n_z along the
normal (defaults to n). The optic axis stays normal. Use exp(−iωt).
The uniform glass_pupil has constant angular amplitude between inner_na
(default 0) and na in the rear medium. Specify total power_W. Supply
a unit complex Cartesian jones pair as [[Re x,Im x],[Re y,Im y]].
Rotate radial polarization into the meridian of each incident ray.
Phases coincide at origin_xy_nm (default [0,0]) on the rear face.

从后侧透明物镜入射，沿 +z 传播。按前端到后端顺序给各层厚度和横向、轴向折射率。
均匀环形入瞳，后表面指定相位原点。near_nm 为层内 [x,y,z] 探针列表，
单位 nm，内界面归后侧层，最末后表面取膜内极限。默认计算平面层背景，可按下节添加有限体元。
热反馈请用下文 steady。不能把裸层吸收直接加到透明支撑的散射结果上。

For each transverse wave number, start with the outgoing or decaying
front wave. Transfer tangential electric and magnetic fields backward,
factoring out exponential growth. Scale to the imposed incoming wave at
the rear. Net z flux differences give absorbed_W per layer in input order.
Angular powers add by plane orthogonality over the entire transverse
plane. reflected_W returns to the objective side and transmitted_W
leaves the front face. Roundoff, including tiny negative differences,
is retained. At near_nm probes integrate the complex fields coherently.
E and Z0H are peak phasors divided by √(2 Z0 reference_W_m2), with
Z0 the vacuum impedance and reference_W_m2 = power_W / (λ₀/rear_n)² in SI.
density_W_m3 uses k₀ reference_W_m2 times the sum of Im(nᵢ²)|Eᵢ|².
poynting_W_m2 is the time-averaged flux vector.

逐角求解复场，吸收参与传播和回返。各层吸收为无限横截面净功率之差，
保留浮点舍入，局部热密度由相干总场直接计算。E 和 Z0H 分别为归一化电场和
真空波阻抗乘磁场。全平面功率无需对稀疏探针求和。

Use radial (4–128 Gauss nodes per light-line interval, default 10)
and azimuth (6–512 equally spaced angles, default 16). The returned
solution doubles both. radial_change and azimuth_change compare one
refinement at a time, taking the maximum absolute power fraction change
and normalized six-field Euclidean change across probes. The latter
angular check also shifts the azimuth grid. If either exceeds tolerance
(default 1e−6), or balance error exceeds that fraction, status is
quadrature_unresolved. These indicators can miss narrow resonances and
aliasing. Check further refinements for thick layers and distant points.
径向、方位分别加密，与归一化功率平衡一同检查。变化量不是误差上界。
厚层、远轴探针、窄共振需独立加密。

Run `python -I tests/focus_loss.py` with Node.js and NumPy.
The synthetic 532 nm, 1 mW example dissipates about 387.58 µW.
Independent checks include Berreman angular integration on either side
of critical incidence, local flux divergence and transparent empty
fields from array_patch. 合成案例分别核对临界角两侧、局部能流散度和透明极限。
没有实测标定。

For TM with U = Z0 H, use the outgoing ratio J/U = w / host_n²,
w the front longitudinal wave number divided by k₀. Transmission
amplitude in electric units is U / host_n. Recompute older immersed
front results from before #2221 was fixed, even for a closed ledger.
前端浸没时，旧版即使功率闭合也可能有虚假反射，需重算。

## Finite scatterers and lossy films / 有限三维散射体与有损膜层共解

~~~python
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(radial=24, azimuth=32, origin_xy_nm=[12,27])
case["support_layers"][1]["n"] = [1.42,.04]
case.update(host_n=1.13, near_nm=[[7,-9,-55],[8,6,-125]])
bare = solve(**case)
joint = solve(**case, pitch_nm=30, cells=[
    dict(center_nm=[0,0,30], n=[1.4,.04]),
    dict(center_nm=[35,-12,55], n=[1.8,.07])])
print(bare["absorbed_W"], joint["absorbed_W"], joint["cell_absorbed_W"])
~~~

Use equal, disjoint axis-aligned cubes entirely at z≥0. Give their
absolute Cartesian centers and passive isotropic indices, omitting
host-matched sites. Cell order sets cell_absorbed_W order. Divide
each by (pitch_nm × 10⁻⁹)³ for a uniform equivalent density in W/m³.
The two exterior powers include interference. Add those powers, the
layer absorbed_W and cell_absorbed_W to compare with incident_W.
The layer probes now include all induced fields. The example at 1 mW
gives about 237.065 µW reflected, 346.117 µW transmitted, 347.538 and
69.013 µW in films, 131.44 and 135.98 nW in cubes.

The discrete dipole solve uses lengths in 1/k₀ and electric fields
in k₀√(2 Z₀ P) internally. For host index h, cube permittivity ε
and scaled pitch d the inverse polarizability is
(ε+2h²)/(3 h² d³ (ε−h²)) − i h/(6π). Combine the free-space host
dyadic with the reflected Weyl spectrum, including its self term.
A downward wave from each moment uses i/(2w) times the transverse
projection, integrated with d²q/(2π)² in scaled transverse wave vector.
TM uses the same positive azimuthal H basis in both directions.
Transfer from both faces and sum complex states before taking flux
differences at film boundaries. No weak absorption expansion is used.

Radial quadrature now splits at both light lines and pupil edges,
with sine-squared endpoints and a logarithmic tail to max(h,rear_n)
+ 26/(k₀ z_min), where z_min is the nearest center height. The
refinements include cell power fractions. They do not bound omitted
tails, spatial errors or sharp resonances. Resolve both the internal
wavelength and the interaction with the surface by checking smaller
cubes. Transparent stacks that might guide are rejected here. See
array_patch for transparent guided modes. For N cells and M angular
samples the dense method needs O(MN + N²) storage in addition to the
layer states and O(MN² + N³) work. Start with small clusters.

前方等边体元在同一坐标系中指定中心和复折射率，热功率按输入顺序返回。
入瞳与偶极辐射先叠加振幅再计算各层两端能流差，含倏逝回返自项。
层内探针给出相干总场。合成测试 `python -BI tests/focus_scatter.py`
对照透明极限的独立 array_patch、两有损层的局部能流散度及拆层不变性。
只检角谱加密和功率闭合，近接触空间离散、窄峰和尾项仍需另验。

## Coherent vector pupils / 相干矢量多焦点与涡旋

~~~python
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(radial=32, azimuth=24, modes=[
    dict(amplitude=[1,0], order=3, exponent=2),
    dict(amplitude=[0,1], offset_nm=[0,0,80])])
case.update(near_nm=[[60,-15,-43]])
print(solve(**case, pitch_nm=30, cells=[dict(n=[1.5,.03], center_nm=[0,0,30])]))
~~~

With or without cells, specify a nonempty glass_pupil.modes list.
For each term supply complex amplitude [real,imaginary]. Optional
integer order m and nonnegative real exponent e default to zero.
Each term uses the global unit Cartesian jones unless given its own
unit jones. Before projection into the ray basis multiply that pair by

    amplitude × (q / na)^e × exp(i m φ − i k₀ [q (x cos φ + y sin φ) + v z])

where q is the transverse wave number in k₀ units, φ runs from +x
toward +y and v = √(rear_n² − q²). offset_nm = [x,y,z] defaults
to zero relative to origin_xy_nm on the rear face. A positive z moves
the reference focus forward in uninterrupted rear medium.

Sum the vectors coherently. pupil_mean_square is the solid-angle
average squared norm of this sum, before scaling to the specified
total power_W. Both angular refinement indicators include relative
change of this normalization. A vanishing sampled sum is rejected.
Use enough azimuth samples to resolve all angular orders and their
differences, including translations and polarization projections.
Severe aliasing or near cancellation can fool two grids.

各项可独立指定单位琼斯向量、复振幅、方位阶数、径向幂次和相对位移。
先相干叠加再按总功率归一化。独立光源需分别计算后叠加功率。
运行 `python -BI tests/focus_modes.py`。例中径向 20 点时变化约 5.4×10⁻⁶，
保留未决；32 点通过原 10⁻⁶ 判据。三阶涡旋使轴上单点为暗点，
有限尺寸吸收体需另做空间细分。另以两相反圆偏振涡旋合成径向偏振，
核对轴上仅剩纵向电场。

## Power by collection NA / 分孔径接收功率

Pass na_edges=[0,.3,.85,1,1.5] to solve for the example above.
Supply strictly increasing numerical apertures covering zero to
max(host_n, rear_n). annuli gives the lower and upper na edges of
each ring on each side, rear (reflected) and front (transmitted),
split by outgoing local s and p polarization. Each ray uses NA =
n sin θ in its own exterior. Rings beyond that medium's light line
have zero propagating power. The two sides share the transverse
wave number axis. This measures power without a coherent mode filter.

Each row has empty_W for bare layers, scattered_W for induced radiation
including its return, interference_W for the signed cross term and
total_W for their sum. Sum total_W over rings and polarizations for
one side to recover the corresponding exterior power. These rows
partition existing ledger entries. Quadrature splits at every edge
and includes all four terms in refinement against incident power.
The dense quadrature cost grows with the number of intervals.

两侧按同一横向波数分环，每环局部 s 和 p 分列，交叉项有符号。
分环功率已计入总账。运行 `python -BI tests/focus_annuli.py`，
入瞳 NA 为 0.3–0.85 时，后侧 NA 1–1.5 仍接收约 0.721 nW
纯散射，前侧该环无传播功率。仅合成计算。

## Coherent reception / 双侧复模接收

~~~python
from os_photonics.focus_loss import solve
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(radial=28,azimuth=20,na=.85)
ports = [dict(side=s,jones=case["jones"],inner_na=.2,na=.85)
         for s in ("rear","front")]
out = solve(**case,receivers=ports,pitch_nm=30,
            cells=[dict(n=[1.6,.07],center_nm=[7,0,30])])
print(out["receivers"])
~~~

Specify independent outgoing modes in list order. Each has side, unit
Cartesian jones, na limited by that side's index, optional inner_na
and optional modes using the illumination syntax above. Offsets start
at (0,0) on the selected exterior face. Keep laboratory xyz for both
directions. Use the signed outgoing longitudinal wave number in the
offset phase and rotate the radial electric component toward the ray
meridian (rear TM has negative magnetic sign for positive radial E).
Each analyzer has unit flux. Project the outgoing angular spectrum
onto its complex conjugate with longitudinal flux weight. The complex
pairs empty_sqrt_W and scattered_sqrt_W sum to total_sqrt_W. Its
squared magnitude gives total_W. Refinement tracks the two amplitudes
separately in units of the incident square-root power. Overlapping
analyzers need not be orthogonal. Do not add their readings together
or count them again in the energy ledger. No receiver back-action.

复模的位移以所选外表面原点为基准，沿用实验室坐标和入瞳模式语法。
接收场按单位功率归一并取共轭，先叠加背景和散射复振幅，再取模方。
不同接收模可能重叠，不计入额外损耗。上述合成例后、前端分别约
7.68846 和 697.501 µW。运行 `python -BI tests/focus_detect.py`
核对均匀介质匹配、正交暗场、单界面 Fresnel 角积分和复相位。

## Stationary thermo-optical feedback / 稳态热形变反馈

~~~python
from os_photonics.focus_loss import steady
from os_photonics.utilities import guide

case = guide("focus_loss")["example"]
case["glass_pupil"].update(na=.85,radial=28,azimuth=16)
case.update(receivers=[dict(side="front",na=.85,jones=case["jones"])],
            cells=[dict(n=[1.6,.07],center_nm=[7,0,30])],pitch_nm=30)
problem = dict(case=case,source="synthetic thermal resistors",
               nodes=[dict(bath_W_K=1e-4,heat_fraction=.8,expansion_K_inv=.001,
                           dn_dK=[.001,-.0005],dn_z_dK=.002),{},
                      dict(motion_nm_K=[[0,.3,0],[0,0,0],[.2,0,.1]],dn_dK=.001)],
               links=[[0,1,2e-5],[1,2,1e-6]],bath_K=295,tolerance_K=1e-8)
result = steady(**problem)
print(result["status"],result["history"][-1])
~~~

Pipe the JSON problem to `python -I -m os_photonics.focus_loss`.
One isothermal node per film followed by one per cube, in optical
input order. Set bath_W_K per node (default zero) and reciprocal
links [i,j,W/K] with zero-based indices. Each connected component
must exchange heat with the common bath. Multiply each integrated
absorption by heat_fraction (default one). Keep signed roundoff.
Solve the linear conductance network for temperature rises, then
iterate from the reference geometry using relaxation in (0,1]
(default 1) for at most max_steps optical solves (default 30).
Stop on the maximum absolute unrelaxed temperature correction in K,
or return thermal_unresolved at exhaustion. A quadrature_unresolved
optical solve stops feedback immediately. Inspect signed imbalance_W
(heat minus conducted power), residual_K and the complex readings at
every step. The returned case, optical and outgoing bath_out_W all
refer to the last evaluated geometry. Check stability separately.

Use `deform(case,nodes,rises_K)` alone for externally supplied rises
relative to bath_K. Linear dn_dK (real or [real,imaginary] per K)
updates each local index. Axial dn_z_dK defaults to dn_dK. Each film
changes thickness with expansion_K_inv, holding the front face at z=0.
The rear source and rear receiver phase references follow the rear
face. Probe coordinates stay fixed. Each rigid cube translates by its
3 × node-count motion_nm_K matrix times the vector of rises. Omitted
slopes and motions are zero. Supply calibrated reduced coefficients
for the mount and illuminated region for engineering use. This model
omits in-plane gradients, film bending, cube strain and changes to
conductance. Invalid overlaps or gains are rejected by the optical solve.

每层、每体元按输入顺序各用一个等温节点。按热化比例分配吸收，
通过对称热导网络求温升。由参考态重算各向折射率、层厚和各体元
三轴位移，逐轮返回接收复振幅。前表面固定，后表面相位基准随动，
层内探针不动。可单用 deform 接外部温升。仅适用线性小变形降阶模型，
无横向温差、膜弯曲、体元应变和热导变化。实际安装需另校准系数。
运行 `python -BI tests/focus_feedback.py` 核对串联热阻、温度残差、
功率收支与未决状态。合成例五轮后温升约 2.188、2.196 和 2.361 K，
未做实测。

## Shared heating by several lines / 多谱线共热

Pass a nonempty list to steady(case=...) or as case in the focus_loss
CLI. Each full optical case has its own power, indices, wavelength,
pupil, polarization, sampling and receivers. Give the same ordered
reference thicknesses, cell centers and pitch. A line_laws matrix in
case then node order optionally overrides dn_dK, dn_z_dK (films) and
heat_fraction. Use {} for unchanged values. All lines see the same
temperatures and motion. Only deposited heat adds. The fields are
mutually incoherent even for equal wavelengths.

Read case and optical in input order and inspect line_heat_W,
line_receiver_sqrt_W and line_status in history. A failed quadrature
on any line leaves the entire equilibrium unresolved. tests/focus_lines.py
checks a synthetic two-node thermal solution and a heated receiver.
Adding a second pump changes first-line reception from 669.827 to
669.438 µW. The model assumes steady illumination and fixed thermal links.

可按列表输入完整光学工况，各自配置色散、功率、复瞳与接收机。须共用
层厚、体元中心、节距与次序。line_laws 按光源、节点两轴覆盖折射率温度
系数及转热比例，空对象沿用公共节点。逐轮按同一温度形变，束间非相干，
只叠加热量。任一光源求积未决则整体未决。仅限稳态及固定热导。

## Gated thermal response / 分段曝光与冷却

Use focus_loss.transient with steady inputs plus times_s starting at
zero, positive capacity_J_K per node, optional initial_K per node
(default bath) and nonnegative power_scale[interval][case]. A single
case still needs one column. Insert every switching time. Each interval
uses backward Euler with the optical heat recomputed at its endpoint.
The diagonal capacity divided by duration anchors even insulated nodes.
The heat and complex receiver amplitudes in intervals include the gate.
case retains the deformed reference drive at unit scale for each line.
Zero scale still evaluates the optical reference and its convergence.
On failure keep the completed prefix only and inspect failed_interval
and attempts. The JSON CLI selects this operation by times_s.

This assumes instantaneous optical and mechanical equilibrium on the
thermal clock. Check bin refinement separately from tolerance_K.
tests/focus_time.py compares a 1 K excess cooling over one time constant.
Absolute errors are 0.0766, 0.0417 and 0.0219 K with 2, 4 and 8 steps.

按时段与光源组成二维非负功率倍率，逐节点指定热容和可选初温。时间从零
开始，包含所有开关时刻。后向欧拉以段末温度回算光学、热源和位移。允许
绝热节点。段末热源与接收振幅已含倍率，形变工况保留原驱动，关闭的光束
仍检查参考解。失败仅保留已完成区间及失败尝试。假设光学与形变相对热过程
即时平衡，需另做时间加密。CLI 传 times_s 选择此操作。

### Replay / 归档复算

Use the registered focus_feedback utility for either thermal operation,
including mixed archives. Run the installed synthetic heating, cooling
and probe sequence, then exercise both archives and CLI from the checkout.

~~~sh
python -I -m os_photonics --python-example focus_feedback | python -I -m os_photonics.focus_feedback
python -I tests/focus_replay.py
~~~

用 focus_feedback 登记稳态或分段输入。混合归档示例另存独立三维色散
脉冲，三例互不传递热源。零容差复算仅核同环境重复性。

Both stationary and gated feedback report `status="missing_dependency"`
without NumPy. 稳态和分段反馈都需要 NumPy，缺少时返回依赖清单。

### 3D thermal window / 三维热窗

Run `python -I tests/focus_volume.py` with NumPy and OS Physics
3b4f004. Use its data dictionary in `focus_feedback.run(**data)` or
feed the same JSON to `python -I -m os_photonics.focus_feedback`.
Supply a list of mutually incoherent cases sharing geometry, one list
of laws per line (layers then cubes, optional dn_dK, film dn_z_dK and
heat_fraction), reference_K, valid_K, source, tolerance_K,
power_tolerance_W and a Physics Cartesian grid in bench m aligned with
optical xyz about the same origin. Films extend toward negative z.
Set k_W_mK and faces explicitly. The grid must span the depth and cubes.

Each iteration samples optical density at each clipped film/grid overlap
midpoint (prepended to near_nm), and distributes cube watts by reference
volume. line_heat_W uses x fastest. layer_minus_window_W compares whole
layer loss with midpoint integration before thermalization. It includes
truncation and quadrature error, can be negative, and is never put back
as heat. Refine the grid and enlarge the window separately. One planar
index per layer uses its window volume mean temperature. Each dipole
uses its own volume mean. Check unrelaxed residual_K and bath imbalance.
No local lateral scattering from the film temperature gradient is modeled.

同一坐标原点下输入多束非相干光、逐线逐层及逐体元温变系数与热化率。
按交叠体积中点积分膜层吸收，体元按参考体积分热。逐格温度更新各体元折射率，
平膜只取窗内分层体平均。整层与窗内差值含截断和求积误差，不补入热网格。
需另做扩窗与加密。合成例 15 格热源约 16.20 µW，温度 305.31–318.83 K，
以独立六邻点热平衡复核。径向 20 点未决，32 点通过同一角谱判据。

Pass mechanics={solid, tolerance_m} as in `python -I tests/focus_volume_solid.py`
to solve a linear bench tetrahedral body at each thermal iterate. Nodal
temperatures use trilinear interpolation with constant edge extension.
Integrate displacement over every reference cube and translate its
dipole before recomputing every line. The film stays planar. The grid,
thermal overlaps and cube sizes remain in the reference configuration.
Use small displacements and check that the solid covers each cube once.

可附加受约束四面体实体，逐轮由非均匀温度计算位移，按交叠体积平均，
将每个偶极的平移同步用于全部光束。限小变形，膜层仍平行，热网格不随动。
合成双点竖向位移 22.362 和 22.426 pm，固定相同温变折射率而移除位移，
两路接收变化约 9.10 和 2.23 pW。未评估连续体加密误差。

### 3D exposure and cooling / 三维分段曝光与冷却

Add grid.capacity_J_m3K, times_s from zero and power_scale (intervals
by lines, nonnegative power multipliers) to the grid request. Optional
initial_K is x fastest, default reference_K. At each backward Euler
endpoint iterate from the previous accepted state, holding the previous
temperatures fixed in the storage term. Scale heat and receiver power
after each unit-drive solve. A dark interval still solves the unit-drive
optical problem. On failure inspect failed_interval and attempt (optical
results there are before power scaling). Earlier intervals stay intact.
endpoint holds the last optical iterate, temperature_K the returned
Physics state, receiver_J uses endpoint quadrature. Check time refinement.

逐时段给定各束功率倍率，隐式热步内反复求解温变折射率、准静态固体与
吸收。关光仍核对单位激励，接收能量和发热为零。仅传递已接受的三维温度，
不含机械惯性。安装后运行 tests/focus_volume_time.py 核对独立逐格热容
方程和单格解析冷却，tests/focus_volume_solid.py 核对关光后的位移回落。

### Local film columns / 局部膜面与折射率

Run `python -BI tests/focus_columns.py` with NumPy and OS Physics
cd0d09e. In grid feedback set `local_columns=true`, omit cells, pitch_nm,
near_nm and na_edges. Each xy midpoint (x fastest) gets its own
planar solve split at every thermal z boundary and film interface. Both
indices follow the local cell temperature. material_rise_K remains a
diagnostic average. Optional linear tetrahedra must cover all sampled
interfaces. At fixed xy, barycentric vertical displacements interface_dz_nm
(front to rear, including internal cuts) change slice thicknesses. The
rear pupil stays fixed in bench coordinates by adjusting mode offsets.
Each returned case[line][column] replays with focus_loss.solve in local
coordinates with zero at its moving front. The first probe samples the
front, subsequent probes sample slice midpoints.

Use window_absorbed_W per original layer. Each local density heats the
reference cell using the current thickness and fixed projected area.
Never sum whole-plane powers from separate columns. Check spatial
refinement independently of angular status. Assume small slopes and
slow lateral variation, no lateral diffraction between columns, no
horizontal motion or optic-axis rotation. The thermal mesh stays fixed.

三维稳态或分段请求增加 local_columns=true，省略体元、自定探针和环带。
按热网格和膜界面共同切片，逐格温度更新横向与轴向折射率。四面体竖向位移
改变局部厚度，入瞳相位原点固定。每列的零点在移动前表面，保留整列复算输入。
按当前厚度与投影面积分热到参考格，整平面功率不可跨列相加。仅限小斜率缓变，
不含横向衍射、横移和光轴转动，空间加密需另检。合成三列前表面位移
43.98、41.72、39.64 pm，窗内发热 12.125 µW，关光后位移回落。

Front receivers in local_columns use a **finite window**. Supply the
usual front receiver modes with offsets relative to bench z=0. A unit
watt homogeneous mode (e,h) sampled at each moving front height gives
the symmetric overlap with the transmitted field (E,H). In physical
peak phasors sum the projected cell areas times
`(E × h* + e* × H).z / 4` before squaring. column_sqrt_W preserves
the complex contributions. Tangential fields are continuous in the
local planar approximation. No surface slope term, sidewall radiation
or field outside the thermal footprint is included. This truncated
overlap is a diagnostic and has no independent power bound. Check
window size and midpoint sampling before interpreting it as coupling.

局部列的前端接收模式以固定 z=0 为基准，在实际前表面高度计算单位功率
模式，与信号切向复场按投影面积相干求和。有限窗外场、斜率项和侧壁辐射
未计，须检查扩窗和加密。运行 tests/focus_column_modes.py，均匀介质匹配
模式与直接积分通量换算一致（590.602 µW），反对称模式抵消。合成弯曲膜
tests/focus_columns.py 相对关闭力学的独立热迭代接收变化 −187.01 pW。

For a rear receiver, offsets refer to the undeformed rear plane. A probe
at exactly the full stack depth now returns the last film's interior
trace. We append it after all slice probes, subtract the incident field
at the displaced face and project against the outward mode. Reflect
the auxiliary mode in z (including the longitudinal offset), reversing
tangential H and the overlap normal. All window restrictions above
apply to this reflected signal too. Inspect quadrature status even for
a null reflection, since it subtracts two separately sampled fields.

背侧模式偏移量以未变形后表面为基准。在末层膜内极限取切向场并扣除
同位置入射场，翻转接收模式传播方向及外法向。近零反射要留意相消误差。
tests/focus_column_modes.py 核对均匀介质背侧零信号和低 NA 离焦单界面
带符号菲涅耳极限，反射振幅约 −1.973e−7 √W。

### Finite patterned membrane / 有限图案膜

For a finite isotropic coating **above** a planar lossy support,
use grid feedback with `membrane`, omitting local_columns, cells and
pitch_nm at the case level. See `python -BI tests/focus_membrane.py`.
Supply membrane.pitch_nm, origin_xy_nm of the first column center,
bottom_nm[y][x] above z=0 and counts[layer][y][x] in whole cubes.
Order layers from the support outward (+z). A zero count omits material
there. The bottom can vary continuously. Give line_indices[line][layer]
as absolute indices, and append one law per membrane layer to each
line_laws row. The exterior medium fills the rest. Provide thermal
conductivity and mechanical geometry independently.

Each occupied site samples its own reference-volume temperature and
optional tetrahedral displacement. The coupled dipoles include mutual
scattering, lossy support return and full pupil receivers. The planar
support still uses layer averages. Keep translated cubes disjoint,
check pitch and angular refinement and retain the same small-motion
limitations as individual cubes. membrane_absorbed_W is grouped by line
and layer after power scaling but before thermalization. Inspect
membrane_sites for reference ordering in stationary output.

平面有损支撑前方可输入有限各向同性弯膜。给出首列中心、各列底面高度及
沿 +z 的逐层整数体元数，零表示缺口。每谱线逐层给折射率和热学参数。
体元之间以及与支撑的散射联立求解，逐体元更新温度和位移。支撑仍为分层
均温。移动后体元不可重叠，热导与机械模型需另给。分层吸收已乘曝光倍率，
尚未乘热化率。合成拱膜两层吸收 643.13、125.07 nW，与独立排序的显式
体元求解对照，关光后五点位移回落。未验证连续体极限。

### Temperature and wavelength tables / 温度色散表

With Node.js installed, replace any numeric grid-feedback index
(film n or n_z, cube n, membrane line_indices entry) by
`{"thermal_index": table}`. Use the materials temperature contract
with source, kind and planes of temperature_K and spectral material.
Cover valid_K and every requested wavelength. Omit the corresponding
linear slope, including dn_dK inherited by n_z. The material engine
samples the planes once per distinct table and wavelength per thermal
step. Interpolate n and extinction separately at each local absolute
temperature. The optical replay cases contain numeric indices.
Keep the original request to retain provenance.

在网格反馈中可将复折射率替换为含 thermal_index 的材料表，横向与轴向
可分别指定。每个温度平面先按真空波长求值，再在温度轴分段线性插值，
禁止外推和重复叠加温度斜率。运行 tests/focus_tables.py，双谱线合成
膜内 305.57–319.66 K 跨过 310 K 节点，逐片对照独立插值并核实体元
平均温度。需要 Node.js。保存原请求以保留材料来源。

### Balanced receiver gates / 平衡接收曝光

With a transient grid request, intervals now retain endpoint.receiver_sqrt_W
as [line][mode][real,imaginary], including the square root of each power
multiplier. For one selected coherent mode, pass a list of readouts as
in tests/focus_readout.py or call `focus_volume.detect(result, **readout)`
offline on a new successful record. Each readout supplies source,
zero-based line and receiver, complex local_sqrt_W at t=0 in the same
mode and phase convention, detuning_Hz (local minus signal), and
gates_s as [start,end] pairs inside the thermal timeline.

Assume a phase-locked local oscillator and constant signal envelope
per thermal step at its implicit endpoint. Integrate the local phasor
exp(−2πi Δf t) analytically across partial and full steps. plus_J and
minus_J are ideal 50/50 sum and difference port energies. quadrature_J
is the balanced difference with an alternative −π/2 local phase.
Separate readings are alternatives, with no summation over lines or
feedback from the detector. Ideal gates omit bandwidth, noise and calibration.
Refine thermal time steps independently of shutter timing.

每段保存已乘功率倍率平方根的接收复振幅。锁相本振与所选单模同基准，
频差取本振减信号。曝光窗可跨热步或重叠，分段取末端信号并解析积分拍频。
正交量相当于本振另移 −π/2，非同时分光。旧档无相位时需由原请求复算。
tests/focus_readout.py 的合成 250 MHz 本振在 1–7 ns 得双端 1.639 和
2.668 pJ，与逐段两万点独立积分对照。理想门未含电路带宽、噪声与实测标定。

### Electronic bandwidth / 电子带宽

For matched balanced photodiodes add, for example,
`"electronics":{"bandwidth_Hz":85000000,"responsivity_A_W":0.7,"initial_IQ_A":[0,0]}`
to a readout. I and Q use the alternative optical phases above. Each
current follows dI/dt = 2π bandwidth_Hz (responsivity_A_W ΔP − I)
with a common −3 dB corner and optional initial currents (default zero).
Analytic propagation starts at t=0 and continues across closed shutters.
Each gate adds end_IQ_A and integrated_IQ_C, the latter divided by gate
duration gives mean currents. Optical energies are unchanged. No
saturation or shot noise is modeled.

在 readout 加入上述 electronics，可输入两种本振相位对应的初始电流，
默认均为零。双端响应度相同，差分电流经过一阶低通，带宽为 −3 dB 频率。
电子状态从零时刻连续演进，任意重叠或乱序门控只读取末端电流和积分电荷。
tests/focus_bandwidth.py 用独立双端光功率和 SciPy 分段积分对照。合成
85 MHz 带宽、250 MHz 拍频，关光后 2 ns 仍有 −47.09、−24.52 µA。
未计饱和或散粒噪声，无实测标定。

### Three-dimensional support / 三维有限支撑

Use `finite_support` in grid feedback to resolve lateral temperature
and multiple scattering in a finite pedestal in front of the planar
backing. See `tests/focus_base.py`. Give pitch_nm, origin_nm (bench xyz
center of cube 0,0,0), material_ids[z][y][x] (−1 for host or a zero-based
material number), and line_indices[line][material] (absolute isotropic
indices or thermal_index). Append one law per material to each line_laws
row after the planar layers and any membrane layers or explicit cubes.
The finite support may also be used alone over the backing. Use one pitch
for all cubes. Provide thermal properties and boundaries on the Physics
grid separately, including any gaps. Do not duplicate the finite region
in support_layers, which still describes the laterally uniform stack
behind z=0. Cubes must remain disjoint and in front of that plane.
This joint dipole model excludes local_columns.

Inspect support_sites (x fastest, empty sites skipped), and each
history entry or transient endpoint for support_temperature_K in that
order and support_absorbed_W by line then site, scaled before heat
fractions. Near-contact evanescent coupling can require high pupil
sampling. Check quadrature and refine the dipole mesh separately.

用 finite_support 在平面背衬前定义三维支座，origin_nm 为首格中心，
沿 xyz 正方向等间距排列，材料编号按 z、y、x 嵌套，−1 留空。
每条谱线的热光参数先列背衬和膜，再按材料编号列支座。支座可独用，
也可与同间距的膜或显式体元联算。逐格温度按参考体积投影，支座、膜与
平面背衬联合散射，计入膜内横向回扰。各格吸收已乘光功率倍率，尚未乘
热化率。需另给三维热学网格与空隙的性质。背衬仍逐层均温，非无限横变膜。
合成拱膜下五点支座 315.259–315.558 K，膜吸收由无支座的 342.54 nW
变为 327.89 nW。48×32 采样未决，96×48 通过原判据。未证连续体收敛。

### Single-channel lock-in / 单通道锁相解调

Add `"mixer":{"reference_Hz":250000000,"phase_rad":0.21}` inside
electronics. Each gate returns demodulated_XY_A as the real and
imaginary parts of the gate mean of 2 I(t) exp[i(2π f_ref t + phase)].
Use the filtered **real** current I from the original local oscillator.
The alternative optical Q current does not enter the RF mixer.
Reference phase starts at simulation time zero. Both sum and difference
frequencies and the decaying circuit transient are integrated analytically.
A rectangular gate is the only averaging filter after multiplication.
The factor two also applies at zero frequency.

在 electronics 内加入 mixer，单路差分电流经低通后分别乘两倍余弦和
两倍正弦参考，在门内取平均，单位 A。参考从仿真零时刻起算，保留和频、
差频与电路暂态。即使参考频率为零也保留因子二。上述独立光学正交
通道不参与解调。tests/focus_bandwidth.py 的合成 250 MHz 参考相位
0.21 rad，6–8 ns 暗门得到 13.037、110.216 µA，逐门与微分方程积分对照。

### Common-mode leakage / 共模泄漏

Within electronics, responsivity_A_W may also be a pair [plus,minus].
The input to the common pole becomes R₊P₊ − R₋P₋ + dark_difference_A
for either phase. The optional signed offset defaults to zero. Include
these parameters' provenance in the readout source. The model assumes
constant gains and offset, equal arm bandwidth and a balanced splitter.
A dark signal gate can still contain local oscillator leakage and
filter memory, including their contribution to demodulated_XY_A.

双端响应度可分别输入，按正端、负端排列，另可输入正端减负端的恒定
暗电流差。光学能量不变。双臂带宽相同，理想等分光。合成测试
tests/focus_imbalance.py 取 0.86、0.63 A/W，100 µW 本振及 −1 µA
暗差，信号关断 3 µs 后实电流约 10.5001 µA。逐端计算功率后独立积分
核对电流、门电荷和解调量，无实测标定。

### Separate diode circuits / 双端独立带宽

For focus_volume.detect or transient readouts, use electronics.arms
instead of the common circuit parameters. Give [plus,minus], each with
bandwidth_Hz and responsivity_A_W, optionally nonnegative dark_A and
initial_IQ_A (default zero). Each RC stage filters its own photocurrent
and dark current continuously from t=0. The optional electronics.mixer
is shared. Each gate now includes arms in the same order and retains
plus minus difference readings in the original electrical fields.
See tests/focus_dual.py for a synthetic time-domain comparison.

在 electronics 内用 arms 依次列正负端的带宽、响应度和可选暗电流、
初始 I/Q，替代共用低通参数。两路从零时刻起分别滤波，门内另列
arms 逐端结果，原电学字段给出正端减负端。共用 mixer 参考。
合成 0.5、1.4 MHz 双端对 0.3–3.1 µs 门给出 X/Y 为 −4.555、
5.751 µA。逐端对照微分方程积分。仍假设线性、无饱和。

### Gate noise / 门读数噪声

Set noise on **both** arms, for example
`{"shot":true,"white_A_sqrt_Hz":1e-12}`. The latter is additional
one-sided white input current amplitude density. Shot noise assumes
independent Poisson arrivals including dark current and coherent light.
Its two-sided intensity is q times the instantaneous **unfiltered**
diode current. Starting with deterministic initial currents, integrate
the products of two RC impulse responses weighted by this intensity
or half the squared white amplitude, from time zero through gate end.
The gates include pre-gate noise memory. Each arm's noise.shot and
noise.white matrices and the difference noise.covariance use the
listed order and units (multiply the two labels' units per entry).
Only the physical I setting is used. Mixer X/Y appear when requested.
Check noise.status separately. Cancellation can limit very short gates
or nearly dark ports. No shared laser noise. Cross-gate covariance is optional below.

双端均指定 noise，shot 控制光电流和暗电流的泊松噪声，
white_A_sqrt_Hz 为输入端附加单边白噪声幅值谱密度。假定相干光、
初态确定、双端独立，按未经低通的瞬时电流计算噪声，从零时刻积至
门末。各端分列散粒、白噪声协方差，差分端汇总。按 labels 顺序
读实通道末电流、门电荷和可选解调 X、Y，单位按行列相乘。
另查 noise.status。近暗端或极短门可能有相消误差，
不含共用光源涨落，跨门协方差另选。tests/focus_noise.py 独立积分协方差演化方程，
合成首门标准差约 6.65 nA、6.31 fC、2.46 nA、2.63 nA。

### Lateral backing temperature / 背衬横温

In grid feedback, set for example
`voxel_backing=dict(layers=1,pitch_nm=30,origin_xy_nm=[-30,0],shape_xy=[3,1])`.
This replaces the first support_layers layer with a finite rectangular
film. Outside its footprint the material is host. Choose any positive
number of leading isotropic layers without n_z or dn_z_dK, leaving at
least one planar layer. Their thicknesses must be positive integer
multiples of the common cube pitch. Keep the original line_laws order.
Give the first cube center in xy and extend towards +x and +y.
Each cube samples its own reference volume and scatters jointly with
the membrane, support and remaining uniform planar layers. Provide
the corresponding thermal properties separately. Do not use local_columns.

Keep the input bench geometry. User near_nm probes must be in the
remaining planar layers. The rear face is unchanged. The returned
steady case and optical rows use z relative to optical_origin_z_nm in
the bench frame. Front analyzer offsets are transformed to preserve
their original physical positions. In those cases backing cubes follow
other cubes. backing_sites gives original bench coordinates with x
fastest, then y and depth from the top within each original layer.
Read backing_temperature_K in that order and backing_absorbed_W per
line and cube before heat fractions in each iteration or endpoint.
Check angular sampling, cube pitch and physical footprint separately.

在原坐标中将最前若干各向同性背衬层替换为有限矩形薄片，外侧填宿主。
每层厚度须为共同格距的正整数倍，余下至少一层平面基底。原材料律顺序
不变。首格中心给横坐标和纵坐标，沿正向排列。按参考体积逐格取温，
与支座、膜及剩余基底联立散射。另给对应热学参数。近场探针限剩余
平面层。稳态输出光学原点为台架 optical_origin_z_nm，前端接收模
自动换算以保持相位参考。backing_sites 仍为台架坐标，按原层顺序，
层内 x 最快、其次 y、再沿深度。每次迭代或时段末给逐格温度和分谱
热化前吸收。tests/focus_backing.py 合成三格为 305.601–305.692 K，
前后接收约 769.89、9.74 µW，手动换原点重排体元核对双侧复振幅和
热源。128×48 方位采样未决，112×80 通过原判据。未证体元收敛，
不代表无限横变背衬。

### Joint gate covariance / 跨门协方差

Set electronics.cross_gate_noise to true to request joint_noise in
the readout. Both arms must specify noise. Stack the real electrical
quantities in labels order for each gate in input order. The covariance
matrix covers this entire vector. Use wᵀ C w for the variance of a
linear combination with weights w. Overlapping and unsorted gates are
allowed. Filter memory can correlate even non-overlapping gates.
For large gate lists, request only the gates involved in the comparison.

指定 electronics.cross_gate_noise=true 可取差分读数的 joint_noise。
按输入门顺序逐门重复 labels 排列。权重为 w 的组合方差为 wᵀ C w。
可用乱序和重叠门。即使相邻门不重叠，滤波记忆也可能使读数相关。
tests/focus_gate_pairs.py 以整门和分门线性关系、分离时刻的指数衰减
核对，合成相邻门电荷相关系数约 0.08658。

### Common source noise / 共源噪声

For focus_volume.detect set electronics.shared_rin_Hz_inv to a one-sided
white relative intensity noise power spectral density in 1/Hz. Declare
both arms and their independent noise settings. The same fractional
fluctuation multiplies both optical powers at the same instant, including
the beat and excluding dark current. This assumes a shared source with
negligible relative delay and linear response. Sum the signed current
impulse responses before integrating their products with half the PSD.
The differential noise and optional joint_noise include shared_rin in
covariance. Individual arm noise entries still show independent terms only.

两路光功率受同一时刻的相对强度白噪声调制，含拍频，不含暗流。输入单边
功率谱密度，先对两端不同带宽的响应求差，再积分外积。各臂保留独立项，
差分和跨门矩阵另列共源贡献并计入总量。忽略相对时延，不含有色噪声。
python -BI tests/focus_shared.py 用独立脉冲积分核对两个重叠门和匹配臂抵消。
合成首门 X、Y 共源标准差约 4.52、4.70 nA。

### Finite backing thermal materials / 有限背衬热格材料

Call focus_membrane.thermal_grid as in tests/focus_material_grid.py
before passing grid to focus_feedback.run. Use the same voxel_backing
and optical support_layers. Give one material name per layer and a
background name for unassigned cells. Omit voxel_backing for planar layers.
Use a bare bench grid with faces on each material boundary. The backing
origin locates the first cube center in x,y. The remaining layers fill
the thermal window laterally. To assign front cubes pass the same
finite_support and/or membrane as in the optical job, with support_names
in material ID order and membrane_names in layer order. Each occupied
cube must fit, with all faces aligned and no overlap. Unspecified front
particles keep the background material. Geometry stays fixed. Inspect materials[name].nodes in x-fastest order.

Each material supplies k_W_mK as a source and csv_text table. For a
transient supply density_kg_m3 and a cp_J_kgK table as well. Keep the
temperature range inside every relevant table. Test with OS Physics
a403e35a8b0c92edafcd54cd4e042b11e58c1270. Grid conductivity and storage
are evaluated by Physics. The optical solver retains layer-mean temperatures
for the nonvoxelized part of the stack.

按上例生成分材热格。先给无材料的 bench 网格、光学层序和可选有限背衬，网格面须
对齐所有材料边界。剩余平面层铺满热窗，前方可复用光学 finite_support 和 membrane，
分别按材料编号和层序给 support_names 和 membrane_names。体元须完整对齐、
不重叠，未指定区域归背景。热格按 x 最快编号。每种材料给有来源的温变导热率 CSV，瞬态另给密度和
温变比热 CSV。运行 python -BI tests/focus_material_grid.py，合成 45 格、0.1 ns
算例最大温升约 0.818 K，独立焓积分为 1.728×10⁻¹⁶ J。未体元化的光学层仍均温。

Run python -BI tests/focus_front_grid.py with the same Physics commit
for a 60-cell transient including two supports, a patterned cap and
finite backing. 合成 0.1 ns 最大温升 0.804 K，按各格材料独立积分焓变
2.141×10⁻¹⁶ J，同时检查无背衬、空洞、重叠与错位。

### Delayed colored intensity noise / 共源时延与有色强度噪声

With NumPy, replace shared_rin_Hz_inv in the two-arm electronics by

```python
shared_rin_spectrum = dict(source="test", kind="synthetic",
    frequency_Hz=[0,4e5,1.7e6], psd_Hz_inv=[1e-13,4e-13,0],
    minus_delay_s=.21e-6, nodes=16)
```

Supply a one-sided fractional power PSD, linear between increasing knots.
kind describes the input spectrum (synthetic, measured or fitted).
Only the supplied band contributes. A positive delay samples the stationary
fluctuation at t−delay on the minus arm. This changes neither the prescribed
optical beat nor the filter start time. Each Fourier component multiplies
the optical current before filtering. The signed arm responses combine
before taking the real outer product with the conjugate. Time integration
uses exponential kernels. Each frequency interval uses nodes and 2×nodes
Gauss points. shared_rin and covariance use the latter. Inspect
rin_quadrature_change (fine minus coarse, same mixed units) and rin_band_Hz.
Oscillatory delays can require more nodes and wider spectral coverage.

双臂共源单边相对功率谱按频率线性插值，只算给定频段。负端延迟只作用于
随机起伏，确定性拍频和初始时刻保持输入值。须另核谱外贡献与频率求积变化。
安装后运行 python -BI tests/focus_spectrum.py，以时域脉冲和独立频率积分
复算双门协方差，合成首门 X、Y 标准差为 3.244、4.939 nA。无本振且匹配
双臂时，零延迟抵消，0.21 µs 延迟仍有噪声。

### Calibration and unrecorded noise / 标定与带外噪声

In shared_rin_spectrum supply psd_error_Hz_inv for absolute nonnegative
one-sided errors at the recorded knots, linearly interpolated between
them. Give outside_variance_max for a cap on **integrated fractional
power variance** below and above the table combined. Zero asserts no
missing noise. With no cap only in-band results are available.
rin_calibration_radius sums absolute covariance integrands against
the error envelope at the fine quadrature. rin_outside_radius uses a
frequency-independent bound from integrating absolute exponential
impulse terms, losing cancellations between arms. covariance_min and
covariance_max include independent noise. They bound entries separately
under these assumptions, including a conditional in-band integration bound. They
are not covariance matrices to sample. Inspect rin_quadrature_change.

各频点给单边谱密度绝对误差，点间线性连接。带外上限是两端合计的
相对功率方差，无量纲，省略则不输出总范围。按各冲激项幅度积分包络
估计带外贡献，可能很宽。上下限逐元素给出，不能整体当协方差采样。
含带内求积误差项。运行 python -BI tests/focus_tails.py，
用四种标定端点和三条独立解析窄线核对。合成末电流方差标称
1.287e−8 A²，条件上限 2.296e−8 A²。

### Cut thermal cells / 非对齐体元

For focus_membrane.thermal_grid use mix_cells=True to intersect film,
front support, backing and planar regions with a Cartesian bench grid.
The default still requires alignment. The thermal grid must contain all
finite components and layer depths. Supply scalar k_W_mK tables in T_K
and for transients density_kg_m3 and cp_J_kgK tables in T_K. Mixed
tables use the union of knots within each shared temperature range.
Conductivity uses parallel volume weighting, density volume weighting
and specific heat mass weighting at a common cell temperature.
This preserves local enthalpy at uniform temperature. Compare grid
changes for through-thickness resistance and peak temperature.

非对齐时按长方体交叠分配材料，余量用背景，重叠与超出窗口拒绝。
混合格用各温度表共同区间内的全部结点，热导率与密度按体积分数，
比热按质量加权。格内同温，未解析法向串联热阻。用 OS Physics
e81b41c 运行 python -BI tests/focus_mixed.py，30 nm 光学体元与
32×40×16 nm 热格、变密度和温变比热下，独立 1 nm 子格积分
储热 2.898e−16 J。窗口和离散均改变，不能直接当作网格收敛检验。

### In-band integration / 带内积分

rin_quadrature_radius is an entrywise upper estimate for the fine
Gauss rule in exact arithmetic. Assume all admissible spectra interpolate
linearly between uncertain knots. For interval width h and time span D
including arm delay, expand each Fourier phase difference about the
interval center. Degree 4 nodes − 2 times a linear density integrates
exactly. The remainder is bounded by (π h D)^(4 nodes − 1)/(4 nodes − 1)!,
or use zero polynomial with unit error. Count both the integral and
positive-weight rule, using the upper PSD envelope and absolute impulse
integrals. The combined ranges still require outside_variance_max.
No roundoff, model, unresolved spectral features or time-step errors.

假设真实谱在不确定节点间线性插值，逐段以相位泰勒余项和冲激响应绝对积分
约束带内求积误差，已计延迟。与节点标定误差、带外方差分列。
不含舍入、时步和未建模尖峰。运行 python -BI tests/focus_inband.py
核对四个标定角点与独立自适应积分。

### Normal resistance / 格内法向热阻

Set mix_cells=True, series_z=True in focus_membrane.thermal_grid.
At each common temperature knot separate vertical paths at projected
material edges. Add thickness divided by conductivity along each path
and combine their conductances by area. The resulting axial CSV for
Physics retains parallel x,y conductivity and previous heat storage.
Physics interpolates the effective values between knots. This cell model
assumes straight paths, symmetric half-cell resistances and no spreading
inside a cell. Refine both thermal spacing and temperature knots.

按各截面边缘分柱，柱内沿 z 串联，各柱并联。切向仍按体积分数混合。
给出均质化逐轴表，不能区分半格内位置或格内横向扩散。
装 Physics 87f73d4 后运行 python -BI tests/focus_normal.py 复算两条独立热路。

### Unequal normal paths / 非对称半格

Also set half_z=True for mixed cells with constant scalar constituent
conductivities. Integrate the two halves independently around the cell
center. Represent the smaller areal resistance on both sides using
the higher axial conductivity. Add the remaining resistance to the
corresponding Physics grid link, including any existing contact. Keep
the resulting contacts with the material tables. They include a numerical
correction and cannot be interpreted as measured interface resistance.
A slower exterior half only supports adiabatic or prescribed flux faces.
Resolve that boundary on a finer grid for other cooling conditions.
Use tests/focus_normal.py with Physics 0084ecb.

同时给 half_z=True 后分上下半格独立积分。混合格限恒定标量导热率。
按较快半格生成轴向表，较慢一侧的多余热阻并入相邻串联接触项。
导出时保留 contacts，含数值补偿，不能当成实测界面热阻。若较慢一侧
在外表面，仅支持绝热或给定热流。合成双层倒序，整格等效导热率相同，
中心温度分别为 305.393805 和 306.694690 K。

### Current acceptance with field errors / 场误差传入电流门限

Call focus_volume.assess on a computed transient with a detect request
as readout, attributed source, and time_sqrt_W and model_sqrt_W arrays.
Supply one uniform absolute complex field error radius per interval
for the selected mode and each cause. A time-step difference by itself
does not establish such a bound. limits is a list of e.g.
`dict(gate=0,channel="end_IQ_A",component=0,range=[.1,.4])`.
Also use integrated_IQ_C or demodulated_XY_A with components 0 or 1.
The deterministic test assumes exact oscillator, electronics and initial
state. With field magnitude s and radius d, half the direct power
changes by at most d(s+d/2). Include the mixed term in the model budget.
Filter each bound from exposure start with the positive one-pole kernel.
Use segment endpoint maxima for charge and twice that average for mixer
components. Fail only for disjoint intervals, pass only for containment.
Noise covariance and floating point error stay separate.

调用 assess 时按热时段分别提供时步和模型造成的复场误差半径，单位 √W，
注明来源。步长变化量不能自动当成误差界。门限单位跟随通道，从曝光开始
传播滤波记忆，交叉误差归入模型项。适用精确本振、电路参数和初态，未计
统计噪声与舍入。完全包含为通过，不相交为失败，交叠未决。运行
tests/focus_limits.py 复算关光后的解析余流和双臂 16 个扰动。

### Joint gate limits / 跨窗联合验收

Use focus_volume.assess_joint with the same readout and model_sqrt_W
as assess, both arms with noise, cross_gate_noise=True and a positive
sigma multiplier. Each limit has range and terms, each term specifying
weight, gate, channel and component. Combine currents with currents or
charges with charges. Only measured I and demodulated X,Y have noise.
The nominal covariance enters as wᵀCw with signed weights. Spectral
RIN needs an outside variance bound. Supply time_sqrt_W or comparison,
a second trace of the same physical run, receiver, basis and duration.
The largest overlapping held-field difference per interval estimates
grid sensitivity. Preserve both inputs. The caller must verify registration.

This is a conditional engineering margin at the nominal noise operating
point. It supplies neither a continuum time bound nor a joint confidence
level. Time and model radii add conservatively across terms.
See tests/focus_joint_limits.py for cancellation and switch-off.

双臂启用跨窗噪声。按同单位加权读数的完整协方差计算标称噪声裕量，
时步与模型半径另按绝对权重叠加。可给同一工况、基底、接收机与总时长的
第二时间网格，按所有重叠时段取复场差最大值。须自行核对配准并保留两份
输入。网格差只估计时步敏感性，噪声按标称态，不能推断联合置信度。
