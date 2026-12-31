# Scientific camera with film ghosts · 镀膜面与科研相机鬼像

Install this package, NumPy, SciPy and OS Optics (read-only b13db29e,
Python 3.12 tested). Run the synthetic example outside the checkout.
以下为仓外合成案例，使用只读 Optics，无实测或设备操作。

```sh
python -BI -m os_photonics.space_coated --example > coated.json
python -BI -m os_photonics.space_coated < coated.json
```

Use `space_coated.solve(**space_coated.example())`. Keep the [cavity](space_cavity.md)
source, plate, units and polarization basis. Replace delay_tolerance_s by
a clock resolving every on-axis gap by at least one tick. Supply one list
in layers for each native plane in faces. Each list runs from source to
detector and holds real n, thickness_nm pairs as objects. Empty means bare.
Native source, materials, poses, apertures and observation are read through
OS Optics. Supply bare refractors plus explicit stacks. Power-only coatings
cannot specify these phases.

沿用原相机的光源、薄板、单位和偏振基。去掉 delay_tolerance_s，时步须能分辨
所有轴向间隔。原生光源、材料、位姿、孔径和观测面从 Optics 读入。按 faces
顺序为每个裸平面指定 layers 中的一组膜层，由源向探测器依次给定实折射率 n
和厚度 thickness_nm，空表为裸面。仅有功率的镀膜表无法确定相位。

* At each axial intersection evaluate the circular stop in its own displaced
  plane. Apply the axial height ramp exp(i Δkz h) to each scattering block,
  adding equal transverse wave labels coherently. Compute s and tangential p
  power waves by Fresnel recursion from both sides at a common chief Snell
  invariant. Only small slopes, propagating layers, narrow angular spread,
  transparent homogeneous media and on-axis observation. No film group delay.
* Each periodic FFT order travels with its actual longitudinal carrier and
  delay L ng/(c cos θ). A whole tick queue and unitary first-order allpass
  with a=(1−δ)/(1+δ) match the fractional delay δ at zero envelope frequency.
  Inspect segments and refine dt, pitch and window. A sharp onset can have a
  precursor and ringing. Filter storage counts towards flight_J.
* piston_nm contains steps+1 prescribed axial positions measured from the
  observation. At each tick normal incidence gives impulse (1+R)nE/c with
  R=|reflection|², projected onto the plate modes. Positive mechanical_work_J
  transfers to plate and piston. At midpoint velocity v including piston,
  reflected energy is R E(1−2nv/c), heat is (1−R) E(1−nv/c). Include midpoint
  sag and piston in optical phase. First order only, |nv/c| ≪ 1, small travel
  relative to gaps and envelope length. No shift of the envelope clock.
* pixel defines shape_yx, pitch_xy_nm, width_xy_nm and center_xy_nm relative
  to the field center. Integrate disjoint active rectangles against uniform
  subcell density, with area averaged final temperatures and independent
  [binary calibration](space_pixel.md). Charge is a diagnostic of absorbed
  energy. Null above means unresolved. Reject active pixels beyond the grid,
  unresolved energy, flight above flight_limit_J or combined stop and
  spectral rejection above crop_limit_J. Periodic wrap is not detected.

偏心斜面在本面裁圆孔，按轴向矢高相位屏叠加双向复场，采用共同主光线折射不变量、
s 与切向 p 功率波递推。仅限小倾角、窄角谱、透明均匀介质、传播层和轴上观测，
忽略膜层群延时。周期角谱各级群延时为 L ng/(c cos θ)，整数队列接一阶无损
全通滤波器，低频匹配分数步。尖脉冲可能提前响应或振铃，滤波储能计入在途。
需检查时步、节距与周期窗收敛，未检测周期绕回。

piston_nm 给 steps+1 个时刻相对于观测面的轴向位置。按法向光压冲量 (1+R)nE/c
驱动简支板，中点总速度 v 含活塞，反射与吸收分别乘 1−2nv/c、1−nv/c，
正机械功流向薄板与活塞。仅限低速一阶和远小于间距、包络长度的位移，忽略飞行
时钟变化。pixel 按行列数、横纵节距、有效宽度与中心偏移（nm）给定，按格内
均匀密度积分，末温面积平均后作独立二元阈值标定，电荷仅作诊断。above 为空
表示未决。像元越界、能量账未决、在途超限、孔径加频谱截断超限时不给读数。

## Independent spectral camera / 独立逐波长相机

For stationary vacuum-separated films install OS Photonics, NumPy and SciPy.
No OS Optics project is required. Run outside the checkout or call
`space_coated.spectrum(**space_coated.spectral_example())`.
The case has two synthetic displaced absorbing stacks and opposite circular
analyzers. No measured data or qualification.

静止真空间隔膜片只需本包、NumPy 和 SciPy。以下仓外入口处理两片偏心吸收膜、
两条独立谱线及相反旋向的圆检偏像元，均为合成数据。上方动态单色模型仍需 Optics。

```sh
python -BI -m os_photonics.space_spectrum --example > spectrum.json
python -BI -m os_photonics.space_spectrum < spectrum.json > image.json
```

* `lines` carry distinct vacuum wavelength_nm, responsivity_A_W and
  drive_sqrt_J[tick,y,x,xy,real/imag]. Power waves have squared norm in
  joules per cell per dt_s. Use exp(−iωt), +z from z=0 to sensor_z_nm.
  The centered periodic grid has pitch_nm. Each line interferes with its
  own returns. Lines add in charge with no mutual beats.
* Each face is a thin screen in vacuum. Its height in nm is z_nm +
  slope_xy · (xy − center_xy_nm). Test radius_nm in the tilted plane at
  cell centers. Supply increasing, separated faces and ≥1 tick per gap.
  Each table row matches wavelength_nm exactly. List positive thickness_nm
  on the face from left to right, with corresponding row nk pairs [n,k]
  for n+ik, k≥0. Include substrate as a layer if appropriate. The axial
  gaps exclude the physical film thickness. Assume small slopes, small
  angular spread, uniform isotropic layers, negligible transverse walk-off
  and fixed geometry. Check pixel pitch, angular range, window and clock.
* `space_spectrum.response` takes wavelength_nm, slope_xy, thickness_nm and
  nk. It solves continuity at both boundaries of every layer, using decaying
  internal exponentials. Per-layer heat is the difference in normal flux at
  its two interfaces, including the cross term from simultaneous inputs.
  Use its result plus wavelength_nm instead of nk for a precomputed row
  at that same angle and geometry. Supply complex pairs for S_sp[pol,out,in]
  and absorption_sp_layer[pol,layer,in,in], ordered s then tangential p,
  left then right ports at the stack faces. The p axis follows slope_xy
  (x at normal incidence), s is rotated +90°. The Hermitian forms Q must
  be positive semidefinite and sum to I − S†S per polarization. The caller
  must establish phase reference and provenance. Power spectra alone
  cannot populate this table.
* By default d arg(t)/dω uses a centered relative wavelength step 10⁻⁶ at
  fixed angle. Optionally supply dnk_per_nm pairs, otherwise local material
  derivatives are zero. Supply delay_sp_s explicitly for a known nonnegative
  common group delay per polarization. Each port applies half the delay
  before and after scattering with lossless fractional filters. This fits
  transmission near the carrier, assigning that delay also to reflections
  and half to heat. Separate reflection delays, broad pulses, high-Q
  resonances and negative delays require another model. Check the finite
  difference independently near transmission zeros and rapid phase changes.
* A matched stationary detector terminates the grid. Each unit Jones vector
  analyzer_xy[y,x,xy,real/imag] selects |j†E|² within its active rectangle.
  The charge uses the whole run. sensor_J includes inactive area and rejected
  polarization. layer_cell_J[layer,y,x] records accumulated heat. Set
  fields=true for arrival_sqrt_J at the detector and layer_tick_J[tick,face,layer].
  The energy balance includes film_J, sensor_J, escape_J, clipped_J,
  rejected_J (nonpropagating orders) and flight_J including filter storage.
  A missing row skips that wavelength and records missing_faces (zero based).
  All detected flags survive together and suppress the combined readout.

各谱线用真空波长、响应度和按时步、行、列、横纵分量、实虚排列的功率波输入，
模平方单位为每格每步焦耳。采用 exp(−iωt)，由零平面沿 +z 传播至静止匹配探测器。
同线回返相干，异频只累加电荷。网格中心为原点，周期边界。各面以中心偏移、
中心轴向位置、横纵斜率和面内圆半径定义。膜层自左向右，逐波长严格匹配 [n,k]，
正 k 为吸收。轴向间距不含膜厚，各间距至少一时步。仅限小倾角、窄角谱、无显著
横向走离的均匀各向同性薄片。需核对采样、时步和周期绕回。

可把 response 返回值和波长作为同角度复表。s、切向 p 顺序，p 沿斜率，正入射沿 x，
s 逆时针转九十度。双端均按左、右排序，参考面在膜堆两端。逐层热量按两界面通量差
计算，保留双侧干涉。吸收矩阵须半正定且合计 I − S†S，功率表不能推相位。
默认用相对波长步长百万分之一中心差分求透射相位对角频率的导数，可提供材料导数
或显式非负延迟。出入端各延迟一半，反射共用透射延迟，吸热延迟一半。忽略独立
反射延迟和展宽，尖锐共振、近零透射与负延迟不宜直接使用。

单位复检偏向量按像元给定，矩形有效区积分全程电荷。sensor_J 含未读区和被滤偏振。
fields 打开时另存逐步复入射场及分面逐层热量。膜内滤波储能计入在途。缺频保留原谱线
和缺失面序号，从零起算。超时、裁切、像元越界及能量未决可并存，均不输出联合读数。

## Registered thermal screens and rolling gates / 热形变配准与异时曝光

Use the same installed solver, or pass the resulting JSON to
`space_spectrum.solve`. The extra fields are optional. This example uses
synthetic narrowband sources, two temperature-dependent layers, two
independent pixel clocks and a nonuniform heat grid.

沿用上面的仓外安装和求解器，新增字段均可省略。以下为双谱线、双层温变膜、
异时像元和非均匀热网的合成案例。

```sh
python -BI -m os_photonics.space_spectrum --registered-example > registered.json
python -BI -m os_photonics.space_spectrum < registered.json > exposures.json
```

* Set `pixel.windows_s[frame,y,x,2]` to start and stop times in seconds,
  measured from the beginning of the first tick. Each interval is half
  open, positive in length and inside the run. Integrate constant power
  per tick with fractional overlaps. See `readout.frame_photo_C`. The
  original `photo_C` still covers the whole run. Separately set
  `heat_windows_s[window,2]` to sample film heating in each face's
  `heat_windows` on each line. Overlaps count repeatedly in diagnostics.
  Neither gate changes the energy balance.
* Face `state` has strictly increasing `x_edges_nm`, `y_edges_nm` in
  projected laboratory coordinates about the FFT grid center. Give
  `sag_nm[y,x]` (additional +z displacement), `temperature_K[layer,y,x]`
  or both. Treat cells as constant and average over each optical square.
  Uncovered optical cells give `unresolved_state_window` and skip the line.
  Sag changes the reflection phase by ±4π sag/λ. Keep the nominal stop,
  slope, axes, thickness and gap delays. In vacuum the transmission
  phase shifts from translating the two reference planes cancel.
  Use stationary, slowly varying shallow maps and tiny axial travel
  relative to the envelope. No motion during the run or thermal solve.
* For a temperature map replace each row's nk with `thermal` containing
  increasing `temperature_K`, `nk[T,layer,2]` and optional
  `dnk_per_nm[T,layer,2]`. Interpolate each layer linearly in temperature
  at the exact wavelength. No extrapolation. Per-cell S, Q and delays gain
  leading y,x axes. A row-level `delay_sp_s` overrides the local derivative.
  Memory includes all local operators and any requested heat windows.
* Face `heat_grid` gives independent x and y edges in the same nm convention.
  The face and each heat window return `heat`. Recompute independently with
  `space_registration.map_heat(layer_cell_J=..., pitch_nm=..., duration_s=...,
  x_edges_nm=..., y_edges_nm=...)`. Divide integrated energy by duration
  for mean W and by full projected target area in m² for W/m². Inspect
  source and target coverage fractions. `layer_clipped_J` is unmapped heat,
  already included in film_J. Incomplete source coverage beyond 1e−10
  suppresses readout with `unresolved_heat_window` but preserves the transfer.
  Source and retained centroids use area moments, also stored per target
  cell in J nm. Compare with depositing at target cell centers. Centroids
  are null for nonpositive totals.

`pixel.windows_s` 按帧、行、列给出起止秒数，从第一步开始计时，左闭右开且在
仿真内。步内功率恒定，按交叠时长积分为 frame_photo_C，photo_C 仍是全程值。
另用 heat_windows_s 给出各膜层独立于像元的积分时窗，结果逐谱逐面存入
heat_windows。重叠窗重复计数，均不改变能量账。

每面 state 用以光场中心为原点的实验室投影坐标给出递增横纵格边（nm），格内常量。
可给正向轴移 sag_nm（行、列）及逐层 temperature_K（层、行、列），按光格面积平均。
状态缺覆盖跳过该线。矢高仅改反射相位，真空平移的透射相位抵消，保持标称光阑、斜率、
膜厚和间距延时。仅限静止、缓变、小坡度且位移远小于包络长度，不解动态热反馈。
有温度时逐谱用 thermal 代替 nk，按递增开尔文温标给温度、层、实虚排列的复折射率及
可选波长导数，逐层线性插值，禁止外推。局部双向矩阵、吸收型和延迟前加行列轴，
显式延迟优先。全部局部算子及所选热窗需放入内存。

heat_grid 可另给相同坐标系的格边，按交叠面积传递逐层焦耳，除以时长得平均瓦数，
再除以目标格完整投影面积得瓦每平方米。分别查看源和目标覆盖率。源缺覆盖超
1e−10 时保留热量诊断并抑制联合读数，漏映热已计入总膜热。逐层比较原始、
保留部分及改在目标格中心沉积后的功率质心，逐格保留焦耳纳米一阶矩。总量非正则质心为空。
用 tests/space_registration.py 复核平膜解析吸收、分数曝光、形变回返与跨网裁切。

## Thermal feedback during exposure / 曝光内分段热反馈

Use `space_spectrum.solve(**space_spectrum.event_example())` after the same
standalone installation. Two synthetic pulses heat a two-layer film. The
second screen moves at tick 8. Neither screen uses measured data.

沿用独立安装，合成双谱脉冲加热双层膜，第二面在第 8 步边界改变矢高。

```sh
python -BI -m os_photonics.space_spectrum --event-example > events.json
python -BI -m os_photonics.space_spectrum < events.json > exposure.json
```

* Supply ordered `events` with exclusive integer `stop_tick` increasing
  from above zero to steps. Each optional `states` list has one entry per
  face. At interval start null keeps the preceding state, an object
  replaces the entire prescribed state using the map conventions above.
  A partially covered state stops propagation before that interval.
  The diagnostic `heat_grid` and readout windows are independent of these cuts.
* For feedback give the face an initial temperature state and a `network`.
  Do not override it in events. The thermal nodes are the state cells
  flattened in layer, y, x order, x fastest. Supply `capacity_J_K` per
  cell in the original three-dimensional shape, optional `links` as
  [zero-based node, other node, W/K] triples, optional scalar `bath_K`
  together with per-cell `bath_W_K`, and optional signed per-cell
  `sag_nm_K`. The displacement increment in each column is the sum of
  these coefficients times the layer temperature changes.
* Sum the available lines' heat over each interval, then map by area to
  the state grid. With capacitance C, conductance Laplacian L, bath
  conductance G, duration h and absorbed energy E, solve
  C ΔT + h (L T_end + G (T_end − T_bath)) = E by backward Euler.
  The next interval samples the updated state. Refine the event times to
  check thermal lag. Each face has an independent network. For an external
  step call `space_registration.thermal_step(state=..., layer_cell_J=...,
  pitch_nm=..., duration_s=..., **network)`. Top-level events report these
  thermal results including final state, transfer, signed bath loss,
  storage change and residual in J. Missing frequencies make feedback
  incomplete and suppress readout.
* Keep film delays fixed across events. Give explicit `delay_sp_s` when
  thermal dispersion would change the delay. The phase screen acts on
  entry and exit at their respective times, and S and Q act between the
  half delays. Keep nominal normals, apertures and flight times. Use slow
  changes and shallow displacements. No mechanical work or frequency
  conversion. Each line's events report the operators used and interval
  energies. Whole-run faces carry the last operators and accumulated heat.
  `storage` separates gap and film integer queues and fractional filter
  energies. Their sum is flight_J. Each interval balances incident plus
  initial flight against escape, clipping, rejected orders, absorption,
  detection and final flight. All live lines and event records use RAM.

按时间给 events，每段 stop_tick 为右开整数端点，严格递增至 steps。可选 states
按面列出每段开始时的完整替代状态，null 沿用上一段。覆盖不足在该段开始前停止。
诊断热网、像元和热窗独立于分段。反馈面给初始温度状态和 network，禁止另行替代。
状态格即热节点，按层、行、列展平，列最快，从零编号。capacity_J_K 用原三维形状，
links 可给两节点编号和热导（W/K），可给统一浴温 bath_K 及逐格 bath_W_K。
可选 sag_nm_K 按层乘温差后逐列求和，得到轴移增量。

每段把可用谱线的总热量按面积投至状态格，后向欧拉更新各面独立热网。下一段用
新温度及矢高，需细分检查热滞后。顶层 events 返回逐面更新、传热、对浴放热、
储能变化及余额。缺频时反馈不完整，抑制读数。温变时宜显式固定 delay_sp_s，
不支持跨段改变膜延时。入、出按各自时刻施加相位，两半延时之间按当时状态散射和
计热。保持标称法向、孔径与飞行时间，仅限缓变浅形变，忽略机械功和变频。
各谱线 events 保留逐段算子与独立能量账，全程 faces 给末段算子和累计热。
storage 分列间隙和膜内整数队列、分数滤波储能，合计为在途能量。各段初始在途
加输入，抵偿末在途、逸出、裁切、频谱剔除、吸热与探测。所有谱线状态及事件记录
需驻内存。见 tests/space_events.py 中的双脉冲 Airy 解、两节点解析对照和分段不变性。

## Contact heat and moving screens / 面间热导与运动膜面

The installed JSON and Python interfaces above accept two optional extensions.
See `tests/space_moving.py` for complete synthetic inputs and independent checks.

* Add `cross_links=[[0,2,1,0,0.003]]` to a request with events to connect
  node 2 on face 0 to node 0 on face 1 at 0.003 W/K. Both faces need networks.
  The implicit solve now includes every local edge and contact simultaneously.
  The state grids may differ. Each event's `cross_link_J` follows input order,
  positive from the first endpoint to the second. Each face reports signed
  net export `to_faces_J`. For standalone use call
  `space_registration.thermal_network(nodes=nodes, cross_links=links,
  pitch_nm=pitch, duration_s=h)` where each node record contains `face`
  (integer ID), `network`, `state` and optical `layer_cell_J`.
* Add `moving=true` and give each event an optional `velocity_m_s` array
  (one axial velocity per face, default zero, positive toward sensor).
  Rigid travel accumulates between events. At each cut add the optical-grid
  mean of the state sag to the reference z for flight. The remaining height
  acts as a phase screen. Differentiate the sampled sag with centered
  differences, one-sided at edges and zero on singleton axes. Add nominal
  tilt to obtain local s,p axes and `normal_xyz` oriented toward positive z.
  Supply optical constants and fixed `delay_sp_s` for changing incidence.
  Film storage follows the local s,p frame. Clear apertures remain nominal.
* This option replaces fractional gap filters with travelling packets.
  Each retained angular order advances at axial speed c cos θ from its
  launch plane. Sample the first crossing at a tick using the new state
  at a cut. Compute propagation phase at the continuous intercept within
  a smooth segment, or at packet position at the tick for an overtaking
  jump. Inspect `segments` and `reverse_segments` intercepts, including
  order indices and `flight_ticks`. Scattering and relaunch occur on the
  sampled tick. Refine dt to control the accumulated rounding lag. A
  discontinuous piston change after a possible sub-tick hit flags
  `unresolved_state_crossing`. If several launches arrive on the same
  order at one tick, retain the oldest and set aside later energy as
  `collision_J` with `unresolved_order_collision`. Both suppress readout.
* In the narrow-angle, slow-motion model, weight forward and backward
  incident energy by 1−v/c and 1+v/c before the film delays. Divide outgoing
  energy by the corresponding propagation factor on exit. This conserves
  energy in the moving film ledger with axial work. Independently sum
  incident minus emitted signed axial energy divided by c for `impulse_N_s`.
  Positive `mechanical_J` is v times this impulse delivered to the moving
  stack. It excludes aperture losses, prescribed jumps and thermal strain
  work. Heat and internal delay storage use film-frame energy. No resolved
  frequency conversion, moving aperture, angular momentum correction,
  mechanical dynamics or local curved-surface transit. Use small slopes,
  near-axis spectra and small v/c. Refine space, time and event cuts.

在原安装接口中，顶层 cross_links 按两端面号与面内节点号、热导 W/K
给五元组。各面可用不同热格，所有热边同时隐式求解。逐段 cross_link_J
按输入顺序，以首端流出为正。逐面 to_faces_J 为净流出。独立调用
thermal_network 时 nodes 每项含面号 face、network、state 及光格 layer_cell_J。

启用 moving 后，每段 velocity_m_s 按面给轴向速度，向探测面为正，默认零。
刚体位移累积，面均矢高改变飞行距离，剩余矢高改相位。光格矢高的中心差分
叠加标称斜率重算局部法向与膜响应，边缘单边差分，单格方向取零。给材料
光常数，跨段固定膜延迟，膜内储能随 s,p 基。每个角谱阶从发射位置按轴向
速度前进，用新状态判定边界截获，平滑段取连续交点相位，跳变越过波包时
用该步波包位置。散射与再发射向上取整到时钟格，逐缝正反记录截获。跳变前
可能已在步内截获或同阶多发射并步时不出读数，并步保留最早者，余量单列。

入射正反向能量分别乘 1−v/c 与 1+v/c，出射按传播方向除回。膜热与膜内
储能在随动账中计量。用入出有向能量差除以光速独立累计轴向冲量，再乘速度
得交给膜面的机械功。仅限低速、浅坡和近轴，孔径固定，不计裁切、跳变与热应变功，
不解变频、角度动量修正、局部曲面飞行与机械动力学。需细化时间步、空间格和
事件切分检查误差。合成对照见 tests/space_moving.py。

## Fractional local interceptions / 逐格分数时钟

```sh
python -BI -m os_photonics.space_spectrum --local-example |
  python -BI -m os_photonics.space_spectrum
```

Use `space_spectrum.solve(moving=True, local=True, ...)` for independent
axial columns through shallow moving stacks. Use the preceding moving
angular spectrum option when transverse diffraction matters. Each entry
of `drive_sqrt_J` now represents a short impulse of the given energy.
Optional per-line `launch_ticks` are strictly increasing times in [0,steps)
in units of dt_s, one per impulse, default 0,1,... . Event stop_tick may
also be fractional. Keep the final stop equal to steps. State cuts and
gates are left closed, right open. Each gate includes the full energy of
each impulse in it. Compare pulse separation with the actual pulse width.

For each y,x cell use the full nominal tilt plus mapped sag and rigid travel.
Solve z_launch ± c(t−t_launch) = z_cell(t) on each velocity segment.
Accumulate the vacuum carrier phase over that flight once. Do not add
another height phase. At entry convert xy to local s,p and apply the
incoming work factors above. Queue each polarization for its fixed half
delay. Apply S and Q from the state at the scatter time. After the other
half delay use the exit state for the basis, work and launch height.
At a cut, carry live gap packets forward from their actual origins.
A jump sweeping across them sets unresolved_state_crossing. Escape is
counted upon leaving the first film. Storage includes packets pending at
the final cut. Integer sensor_tick_J bins only summarize detections.

Inspect forward and reverse intercepts for cell_yx, launch_tick, tick,
flight_ticks and endpoint heights in nm. With fields=true read sparse
arrivals (tick, cell_yx, xy_sqrt_J) and deposits (tick, face, cell_yx,
layer_J) in place of dense tick fields. Only exactly coincident computed
times in the same cell and line combine coherently. Duplicate entries
in the same channel flag unresolved_order_collision. Floating rounding
can separate nominal coincidences or move hits across a cut. No finite
envelope interference, lateral walkoff, diffraction, Doppler shift or
work of thermal strain. Use small slopes and velocities. Path counts
can grow rapidly with reflections and unequal polarization delays.

在原接口同时启用 moving 和 local，每光格独立沿轴向传递短脉冲。各谱线
可给与输入脉冲一一对应的严格递增 launch_ticks，单位为 dt_s，范围从零
到 steps 前，默认从零逐步发射。stop_tick 也可为小数，末段仍到 steps。
门及状态区间均左闭右开，按脉冲时刻计整份能量。用局部倾斜、格均矢高与
刚体位移解逐段连续交点，真空相位按实际行程只算一次。入膜按当时基和
速度换算，半延迟后用当时状态散射和计热，再半延迟后按出射时的基、速度
和高度重新发射。跨段保留原发射点，突跳扫过在途脉冲时标未决。首膜左侧
出射即算逸出，末段边界上尚未处理的能量仍属在途。

正反截获记录格号、分数步发射与截获时刻、飞行步数和端点高度。fields=true
返回稀疏到达复场 arrivals 和逐层吸热 deposits，sensor_tick_J 仅作整步汇总。
同格同谱线严格同时才相干，同通道冲突标未决。浮点舍入可能拆开重合时刻或改变
边界归属。限浅坡低速，忽略包络重叠、横向偏折、衍射、变频及热应变功。多次
反射和偏振延时差可使路径数快速增长。合成斜面、曲面、热脉冲及腔回返独立
对照见 tests/space_local.py。

When distinct times at the same cell, face and stage are within eight
floating-point spacings of the later time, unresolved_coincidence
suppresses readout and retains the separate diagnostics. This catches
one split cavity return in #1990. It cannot bound cumulative roundoff.
同面同格同阶段的两次到达若只差末时刻八个浮点间距以内，保留分开的
诊断但不出读数。此检查不能保证捕获长路径累计舍入。
