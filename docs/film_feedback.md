# Local coating heat and shared receivers / 膜内热反馈与共享接收机

Install NumPy and SciPy alongside OS Photonics. Run the following anywhere
after installation. The complete input is JSON serializable. For a separate
scalar characteristic-matrix and energy check run
`python -BI tests/film_feedback.py` from the source tree.

另装 NumPy 和 SciPy。安装后可在任意目录调用，参数可存为 JSON。
仓内测试以独立标量特征矩阵核对热态每段通量、温度和接收机读数。

```python
from os_photonics import film_feedback
job = film_feedback.example()
hot = film_feedback.solve(**job["exposures"]["part"], process=job["candidates"]["a"])
print(hot["cells"], hot["slice_W"], hot["temperature_K"], hot["residuals_K"])
result = film_feedback.screen(**job)
print(result["hypotheses"], result["status"], result["current_hulls_A"])
```

## Heat map / 热映射

Use point values in the [tensor convention](film_tensor.md). Each state
has wavelength_nm, angle_deg and incident, with coherent front s,p then
rear s,p pairs in √W at the two outer faces, air ports, exp(−iωt).
States share one coated patch and add incoherently. Use group names to
apply the same [fabrication process](film_screen.md) across exposures.
The optional positive integer slices per layer divides its fabricated
thickness equally. Cells follow front-to-back material order as zero-based
[layer, slice]. For each state the signed difference of adjacent normal
fluxes deposits heat in W. Assume all absorption becomes heat. Small signed
roundoff is retained. Fields report the outgoing amplitudes of the last
evaluated geometry, with phase at its displaced faces.

按张量膜约定输入单值。两外表面均为空气端口，负时间指数，前 s,p 后 s,p
相干复振幅以 √W 计。不同状态在同一膜面区域非相干叠加。按 group 共享工艺。
每层按 slices 等厚划分，沿前到后以零起点的层号和段号登记。法向通量差
以 W 计，假定吸收全转为热，保留舍入符号。出射相位参考末次计算的热态外表面。

Provide a finite nonnegative resistance_K_W matrix for that patch and
cell order. Entry i,j gives the rise in cell i per watt in cell j for the
specified mounting and cooling. Supply a matching matrix for each geometry
if this approximation changes. Starting at reference_K the target is
reference_K + matrix @ slice_W. Each slice uses the local rise relative to
reference_K for linear fractional thickness expansion_per_K and real index
dn_per_K and extinction dk_per_K (scalar or u,v,z triple). All default to zero.
The response matrix is fixed during a solve. Choose valid_K inclusive bounds,
tolerance_K on the largest absolute unrelaxed target residual and max_steps.
The update multiplies residuals by relaxation in (0,1]. An out-of-range
target or exhausted iteration yields outside_domain or unresolved. Keep
matrix registration and temperature validity with the input. This is a
local steady fixed point, with no guarantee of uniqueness, dynamic stability,
or an error bound from residual alone.

非负静态响应矩阵的第 i 行 j 列为第 j 段每瓦功率引起第 i 段的温升，
需与分段、光斑和散热边界匹配。几何改变影响响应时应另给矩阵。每次求解内
矩阵固定。从参考温度开始，目标为参考温度加矩阵乘分段热功率。相对厚度
膨胀系数与折射率实部温度系数按局部温差线性修正，默认零，后者可按三主轴
指定。消光系数亦可按 dk_per_K 线性更新，默认固定。最大绝对温度残差在松弛前判定，目标超温域或迭代耗尽
时不作电流判定。稳态残差不能保证唯一解、动态稳定性或误差上界。

## Shared evidence / 联合筛选

Each setup links an exposure to one [calibrated receiver](film_instrument.md).
Each named drift scenario gives all receivers' gain and offset_A, default 1
and 0. The gain multiplies the whole readout including dark current and
its calibration sigma before adding the offset. Try the Cartesian product
of named processes and joint drifts. Reuse each process/exposure solution.
Witness pruning, product holdout, sigma_margin and requirements follow
[film_screen](film_screen.md). Only listed discrete alternatives are tested.
No probability model or interpolation across drift scenarios is implied.

每个 setup 指定曝光与接收机。每种漂移情景列全接收机，增益作用于含暗电流
的总读数和标定标准差，随后加偏置。工艺与联合漂移取笛卡尔积，同工艺同曝光
复用一次热解。见证片筛选后成品只作留出检验，沿用原电流容差规则。
仅检验列出的离散情景，未推断情景间连续范围或概率。

The synthetic 600 nm example uses a quarter-wave witness and a lossy product
with two depth cells. At 1 W the selected scenario gives 0.325626 A reflected
(1 A/W) and 1.119756 A transmitted (2 A/W), with 0.114496 W absorbed.
合成算例为四分之一波见证片和两段有损成品，输入 1 W。上述结果无实测含义。

## Through-plane conduction / 穿层导热

Supply `conduction` in place of `resistance_K_W` to derive the matrix from
each fabricated stack. The standalone `film_feedback.conduction` takes
the same thermal parameters plus layers and optional process. Ungrouped
layers need only thickness_nm and optionally slices for this operation.
Grouped layers follow the full tensor fabrication convention.

可在曝光参数中改用 conduction，随工艺后的厚度计算响应。单独调用时另给
layers 和可选工艺。无工艺分组时只需厚度和可选分段数，有分组时沿用张量
工艺层格式。

```python
from os_photonics import film_feedback
job = film_feedback.example()
part = job["exposures"]["part"]
del part["resistance_K_W"]
part["conduction"] = dict(area_m2=1e-9, conductivity_W_mK=[1], cooling_W_m2K=[None, None])
result = film_feedback.screen(**job)
print(result["thermal"]["a"]["part"]["face_W"])
```

List through-plane conductivity in W/(m K) per physical layer. Optional
interface_W_m2K lists areal conductances between successive physical layers.
Use null for perfect contact, the default. For front and rear cooling_W_m2K,
null denotes the fixed reference temperature, zero denotes insulation and
a positive value denotes linear cooling to that same bath. Both faces
cannot be insulated. No lateral spreading, temperature variation of thermal
coefficients or change in thermal resistance due to expansion is included.

按物理层给出法向导热率。相邻物理层界面热导按单位面积给出，空值默认理想
接触。前后冷却分别以空值表示恒温、零表示绝热、正数表示向同一参考温度
热浴线性散热。至少一面须能散热。忽略横向扩散、热参数温变与热膨胀对热阻
的影响。

In K/W coordinates from the front bath, a unit point source at y gives
rise min(x,y) − xy/R at x for total resistance R. Integrating over uniform
slice sources and averaging temperatures uses cell centers off diagonal
and subtracts one sixth of the cell resistance on diagonal. An insulated
side uses the one-sink limit measured from the cooled side. Face fractions
multiply slice watts to give outward front and rear powers at the target.
Refine slices for nonuniform optical heating. Run `tests/film_conduction.py`
to check the exact uniformly heated parabola and a finite contact step.

以前侧热浴为热阻坐标原点，对上述点源格林函数按段均匀发热并取段平均温升，
对角元需从中点值扣除该段热阻的六分之一。单面散热用冷却面起算的单端极限。
两行面功率系数乘各段吸收得到目标温度对应的前后外流功率。发热不均匀时
需加密分段。上列测试含均匀发热解析抛物线和界面温跃。

## Lateral heat and joint phase readout / 多斑横向热流与联合相位接收

Use the same installed dependencies as above. Design also uses the Node
kernel. Each example prints the complete editable JSON input. The Python
calls are film_array.solve, screen and design with unpacked keyword arguments.

沿用上面的环境，设计还需 Node。三种模式依次为单次照明热解、热态标定与盲测、
从膜厚合成开始的完整流程。命令左侧打印可保存修改的完整输入。

```sh
python -BI -m os_photonics.film_array --solve --example | python -BI -m os_photonics.film_array --solve
python -BI -m os_photonics.film_array --example | python -BI -m os_photonics.film_array
python -BI -m os_photonics.film_array --design --example | python -BI -m os_photonics.film_array --design
```

Each patch is a disjoint column of the same stack with area_m2 and states
as above. Empty states allow passive regions. Use conduction without area
and give lateral_W_mK per physical layer. Each edge is
[first patch, second patch, shared width in m, center distance in m].
Use orthogonal cells. For each fabricated slice the edge conductance in
W/K is its in-plane conductivity times thickness times width over distance.
The edge_slice_W direction is first to second. Unlisted edges are insulated.
With through-plane blocks R and lateral Laplacian L the sparse solve is
(I + R L) rise = R absorbed. Uniform net slice heating includes signed
lateral exchange. Face outputs correspond to this thermal target, while
the optical fields use the last evaluated temperature. The bath is
reference_K + bath_shift_K. Material slopes still refer to reference_K.

同一叠层划为互不重叠的正交小区，每区给面积及照明，空列表表示无光。
conduction 中省略面积。逐层给面内导热率，每边依次列起点、终点、公共边长
和中心距，长度用米。每段横向热导等于面内导热率乘工艺后段厚及边长再除以
中心距。未列边绝热，横流正向从起点到终点。将净热源在各段均摊，联合求解
各区穿层响应和横流。热浴随情景漂移，光学温变始终相对材料参考温度。
加密平面和深度检查结果。模型不含跨区光学衍射和连续横向温度误差界。

Pair each process with one bath shift and a joint set of drifts. Gain and
offset follow film_feedback.screen. The current sums all states over the
listed footprint with one dark term. Phase is taken from a separate
coherent pickoff of the specified patch, zero-based state and s or p
outgoing component at the same receiver port. It uses the input phasor
clock, subtracts reference_rad and adds bias_rad. Supply a phase standard
at the displaced face. A branch power at or below floor_W leaves phase
unknown. A row requires both the current interval (including sigma_margin
as above) and the circular arc center_rad ± radius_rad. The phase arc
must include the caller's phase uncertainty. No phase is inferred from
current. Hot rows alone prune scenarios. Use distinct record IDs and
separate exposure keys for hot and blind specimens. Archive the inputs
alongside results and verify actual specimen independence separately.

每个情景绑定工艺、浴温偏移和所有仪器的漂移。足迹内非相干电流只加一次暗项。
同端口另取一支相干读数，按小区、从零起算的状态号和 s 或 p 分量指定。
相位沿用入射时钟和热态面，减参考再加偏置，低至功率门限时未知。电流区间
和圆周相位弧须同时满足，相位容差由调用者计入。热态标定单独筛选，盲测失败
不会重选情景。记录编号不复用，标定和盲测曝光名分开，实验独立性需另核。

For design, assign each exposure a film_seed recipe. Use air on both sides,
isotropic constants or sourced linear tables, and no seed process scenarios.
Thermal entries by material supply the group and optional slices and slopes.
Thickness bounds apply to all listed fabricated scenarios before calibration
pruning. Cold target failures and manufacturing violations are separate
from the hot report. The synthetic 600 nm example gives 75 and 90 nm.
The second film at 2 mW has 308.481 and 305.457 K with 54.436 µW flowing
left to right. Both coupon currents fit, but the phase excludes the warm
scenario. Run tests/film_array.py for independent scalar reflection series,
thermal common and differential modes, blind failure and process limits.

设计时按曝光指定膜厚配方，两侧空气，初态各向同性常数或标明来源的线性表。
工艺情景只在热态研究中指定，按材料给出分组、分段与温度系数。工艺厚度限制
在标定前覆盖全部情景，冷态指标与热态报告分列。600 nm 合成例得到 75 和
90 nm，后者入射 2 mW，左右温度为 308.481 和 305.457 K，横流 54.436 µW。
两个标定电流均合格，仅相位排除偏暖情景。无实测验收含义。

## Pulsed films and continuous joint drift / 瞬态膜系与连续关联漂移

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.film_array --transient --example | python -BI -m os_photonics.film_array --transient
python -BI tests/film_transient.py
```

Use `film_array.design(**film_array.transient_example())` after installation.
The synthetic example makes the same two recipes, exposes each to two
3 µs steps then 2 µs of reduced illumination, and reads both at 6 µs.
For a single exposure use `film_array.solve` or --solve. Add transient to
the steady arguments. Supply capacity_J_m3K per physical layer and optionally
initial_K per patch in slice order (default bath). Each frame repeats steps
intervals of step_s. Its power_scale multiplies every state's power per patch,
preserving relative phases. Zero switches off a patch's illumination.

安装后可按上例从设计、工艺、标定、留出算到整机。合成例按 3 µs 两步加热，
再减光 2 µs，在 6 µs 读数。单独求解在稳态参数上增加 transient，按物理层
给体积热容，默认初温为浴温，也可逐区逐段给初温。每帧按指定步长重复，
逐区缩放所有状态的功率，保留相对相位，零表示该区无入射光。

Use fixed fabricated volumes and conductances. With C the diagonal heat
capacity in J/K, D = C / step_s and u the rise above the common bath, solve
`(I + R (L + D)) u = R (absorbed + D u_previous)` by backward Euler,
iterating absorbed power at the new temperature. history stores all
endpoints including a failed attempt, then stops. Only converged steps
advance with target_K. storage_W is signed C times the target temperature
change per second. balance_W subtracts storage and both outward face flows
from absorption. A setup's zero-based step selects an endpoint (default
last). A failed schedule invalidates all its readings. Fields are
quasi-steady at the last evaluated temperature. Refine the time grid,
slices and patches independently. In the synthetic dark decay test the
largest final thermal mode error versus exact exponentials drops from
0.615 K to 0.165 K going from 4 to 16 steps over 6 µs.

用工艺后固定体积和热导，后向欧拉迭代步末吸热。history 保留每步和首个
失败尝试，只有收敛才按目标温度推进。储热功率带符号，平衡差从吸热扣除
储热和两面外流。按从零起算的步号选步末，默认最后一步，整段失败则读数
未知。光场取最后求值温度的准稳态，须分别加密时间、深度和横向分区。
无光双区解析衰减对照中，6 µs 分 4 和 16 步的末端最大模态误差分别为
0.615 K 和 0.165 K。

For coherent data replace phase with named references in a setup. Each
selects one patch and state and supplies a unit Jones vector h in s,p
order as real/imaginary pairs, including reference phase. At the same
hot port and input clock as above, read h†E exp(i bias_rad) in √W.
These projections may overlap. Do not add their powers. Compare each
complex value to a disk with center_sqrt_W and radius_sqrt_W alongside
the separate current interval. The example's isotropic film gives
proportional channels. The test checks both against an independent Airy
series. A near-zero field can constrain amplitude without assigning phase.

相干复读数用具名 references 取代 phase。逐通道选区和状态，给出含参考相位的
单位琼斯矢量，按 s、p 顺序列实虚对。在热态面按上述时钟取共轭内积，再加
相位偏置。通道可重叠，不能相加功率。以 √W 为单位逐通道给复平面容许圆盘，
另核电流区间。合成各向同性例两通道成比例，另用独立多次反射公式核对。
近零时可限制振幅而无需指定相位。

Use `film_array.fit` with the study and explicit layers, or supply drift_axes
to design. Provide one center scenario. Each axis in [−1,1] shifts all
listed parameters by its coordinate times each final number. Paths name
existing leaves. Give each named start every coordinate. Bounded SciPy
least squares uses hot rows only, scaling current residuals by half-width
and both quadratures by disk radius. Use positive widths. Invalid thermal
or detector coverage aborts the fit. sigma_margin affects screening only.
Keep the complete inputs. Inspect termination, cost and Jacobian singular
values per start. max_nfev excludes numerical Jacobian calls. All final
points are screened together, even if an optimizer stopped early.
point_status covers those points only. local_candidates gives no global
feasible set, confidence, uniqueness or production guarantee. Manufacturing
thickness checks cover the affine box extrema. The rounded synthetic
targets recover injected coordinates (0.4, −0.35) within 1e−7. Changing
the blind elliptic disk leaves both estimates unchanged and fails validation.

已知叠层可直接用 fit，设计可在 study 加 drift_axes。给一个中心情景，每轴
在 [−1,1] 内按各路径末项系数联动已有参数。每个起点列出所有坐标。局部最小
二乘只用热态标定，电流按区间半宽、两正交分量按圆盘半径缩放，宽度须正。
求解或仪器越域则中止拟合，标准差余量仅用于筛选。保留输入，检查每起点的
终止条件、代价和雅可比奇异值，数值差分调用另计。包括提前停止在内的全部
终点一起筛选，point_status 仅适用于这些点，不能推出完整可行域、置信度、
唯一性或量产保证。制造厚度检查覆盖仿射盒极值。合成注入坐标 (0.4, −0.35)
恢复差小于 1e−7，改动盲测椭圆偏振通道后估计不变，验证失败。

## Multiple lots and gated current bands / 多批工艺与门积分电流带

Use NumPy and SciPy as above. The Python API is
`film_lots.solve(**film_lots.example())`. Keep the input with the output.

```sh
export OPENBLAS_NUM_THREADS=1
python -BI -m os_photonics.film_lots --example | python -BI -m os_photonics.film_lots
python -BI tests/film_lots.py
```

Each lot has one independent continuous coordinate x in [−1,1]. The
axis shifts its center process and bath as in film_array.fit. Check
manufacturability separately. Use increasing knots including both ends.
The full transient solver supplies each knot and an independent midpoint
sample per segment. The inference model linearly interpolates **gated
currents** between knots. Columns of each receiver use the previously
calibrated model at fixed coefficients. For every gate_s in local seconds,
use each step's endpoint current throughout its overlap with the shutter.
Divide total charge by duration. No phase observation is inferred.

每批一个独立连续工艺轴，沿用上文仿射规则，可联动多个工艺量和浴温。
制造限制另查。逐节点和段中点求瞬态热膜响应，以节点间的门平均电流线性
插值做反演。按曝光局部秒数给出开关门时刻，每步以步末电流乘实际交叠
时长，电荷除以曝光时间得平均电流。仪器标定系数固定，功率不提供相位。

Receiver correction is I = g(t) raw + b(t). Interpolate positive
inverse_gain and signed offset_A between two independent endpoint ranges
per meter. The acquisition clock_s is separate from gate_s. Drift is
constant within each gate. A standard supplies known reference_A. Other
rows name a lot, exposure and patch footprint. Each observation supplies
a distinct id, source, kind and raw interval_A. Each error_A is an
independent allowance in **corrected** A, including any assumed surrogate,
instrument and numerical error. No automatic sigma margin or probability.
Only standard and hot rows constrain the domain by interval overlap.
Use separate blind exposure keys. System rows give raw target limits.
For each row compare the entire predicted union to its interval. A
partial match gives overlap. Never infer a simultaneous pass from
separate overlaps.

每台仪器在两个采集时刻各给逆增益和偏置范围，独立线性漂移。采集时钟
与膜的局部曝光时间分开，门内漂移忽略。校正电流等于逆增益乘原始读数
再加偏置。标准给已知参考电流。各行记录来源、类型、原始读数区间和
校正端独立绝对误差额度，插值、仪器、数值等误差均由使用者计入。
只按标准和热见证记录的区间相交裁剪，盲测另用曝光名，整机另给原始
读数目标。逐行部分相交不能推断共同通过。

Enumerate segment combinations up to max_cells. Each retained cell
stores inequalities A [1,x...]ᵀ ≤ 0. In labels order, map every normalized
coordinate from [−1,1] linearly to its prior. The union preserves shared
drift and disconnected solutions. posterior is only its marginal hull.
For raw current extrema substitute y = [1,x...]ᵀ / g and impose g(y)=1.
This gives linear programs solved by floating-point HiGHS. by_cell_A
follows cell order. charge_C is the raw gate integral. empty_surrogate
means no retained cell in the approximation. Inspect midpoint_failures
even for an empty domain. A midpoint_mismatch invalidates the supplied
allowance. Even conditional results have no certified interpolation,
LP or time-step bounds. Refine knots, time and spatial sampling and
supply defensible error budgets before interpreting bands.

按各批分段笛卡尔积枚举，超预算拒绝。各可行单元以归一化坐标上的线性
不等式保存，按 labels 顺序将坐标从 [−1,1] 线性映射至 prior。并集保留
跨批共用漂移与不连通解，posterior 仅为各轴投影的外包区间。除以正逆增益
后用浮点线性规划求原始电流极值，逐单元范围与单元顺序一致。空集仅针对
近似模型。中点差超过额度时假设失效，未超过亦不证明全域误差界，须另核
工艺节点、时空加密及规划误差。

Synthetic 105 nm witnesses and 90 nm products at 600 nm use two batches
with injected x = −0.5 and +0.5. The retained intervals are approximately
[−0.5545,−0.4706] and [0.4543,0.5315]. The 4–7 µs system gates span
4.726–4.736 and 4.825–4.835 nC. The test checks Airy transmission at
the computed hot temperatures and a separate analytic free-drift range.
合成两批见证片和成品，跨步门积分以独立多次反射公式核对，热态温度仍由
原求解器给出。另核无漂移标准时的解析范围。无新增实测。

### Gate a returning instrument / 闭环整机曝光

~~~sh
python -BI -m os_photonics.workflow --example bench | python -BI -m os_photonics.workflow
~~~

Use film_lots.bench_example() for the solve arguments. Replace any exposure
by an object with film (the transient exposure before adding batch process
and bath) and feedback (the remaining [space_feedback.solve](space_guide.md)
arguments). Keep external returns and network absent. Use detector instead
of footprint on each associated record, for example
`{"sp_modes":[4,5],"angle_deg":0}`. Supply two free indices on one window,
numbering modes across windows from zero. The caller registers these
orthogonal modes to the s,p basis, propagation sense, port and phase of
the calibrated detector. Each sample uses their coherent vector after
all patch contributions, at the bench wavelength. Other modes and
uncaptured radiation are excluded. The readout consumes that outgoing
beam with no additional optical return.

Every knot and midpoint repeats the coupled solve. The gate clips the
right-endpoint currents to the indicated shutter. Each table reports
the largest final amplitude residual over those time steps and samples.
Unresolved feedback stops inference. Residuals do not bound power errors.
The interpolation allowance, grid, time steps and propagation model still
limit inference. This synthetic two-patch splitter uses a prescribed
scattering matrix. The native directional and lens checks are separate.

上述合成示例保留见证、独立标准和成品盲测，将整机读数改为第三窗两正交模。
同窗两个未回接的模式由调用者按仪器 s,p 顺序、方向、相位和端口配准，各片
贡献先相干合成。外部无附加回返。每个工艺节点和中点逐步解光热闭环，
记录最大末次场残差，未决时拒绝推断。4–7 µs 跨两步，包含标定漂移的原始
电荷范围约为 12.94–13.61 和 13.17–13.84 pC。见 tests/workflow_bench.py。
结果依赖分段插值和给定误差，残差不代表功率误差界。按给定分光矩阵联算，
原生方向与透镜联调另见 tests/space_directional.py。均为合成数据。

### Multi-axis inference and observation design / 多轴反演与补测

~~~sh
python -BI -m os_photonics.film_lots --axes | python -BI -m os_photonics.film_lots
~~~

Pass film_lots.axes_example() to film_lots.solve. A lot may replace axis
and its vector of knots by axes (named lists of affine shifts) and knots
(one increasing vector per name). Each grid box in d dimensions splits into
d! simplices. For each ordering walk from the lower to the upper vertex,
incrementing one axis at a time. On the simplex where the corresponding
normalized box coordinates obey 1 ≥ u₁ ≥ … ≥ u_d ≥ 0, add each successive
vertex current difference times its u to the starting current. All records
of this lot share the simplex. max_cells counts products across lots before
standard and witness filtering. Runtime also grows with exposure count,
thermal steps, hypotheses and candidate probes.

meshes gives axis labels, knot nodes and ordered simplex vertex indices.
Tables index current_A by node and midpoint_delta_A by simplex (a fresh
barycenter solve minus vertex average). cells[].segments indexes the
simplices from zero. The one-axis representation remains available. Axis
order can change the triangulation. Retest interpolation and time steps.
The synthetic example leaves a full normalized index interval in A despite
tighter thickness. Reducing thickness knots to just −1,0,1 violates the
same 1 and 2 µA allowances for Ahot and imag respectively.

可将各批单轴换成同名多轴仿射变动表与节点表。网格盒按局部归一坐标降序
分为 d! 个单纯形，沿低角到高角每次递增一轴，以相邻节点电流差乘该坐标
累加。每批共享单纯形，跨批积在裁剪前计入 max_cells。meshes 按轴记录
节点和单纯形顶点，segments 从零编号。midpoint_delta_A 改用每个单纯形
重心独立热解与顶点平均之差。合成案例中批 A 折射率仍全域可行。厚度仅给
−1,0,1 三点时热见证与虚部参考超原额度，保留为失败测试。

A nonstandard row may add a reference with wavelength_nm, angle_deg,
sp_sqrt_W (two real/imaginary pairs), source and plane. Register a
single phase-locked mode on the selected outgoing plane, same s,p
axes, propagation direction and exp(−iωt) convention. Match the wavelength
and angle exactly. The caller supplies the field after any coupler and
path losses, constant throughout the gate. The model adds fields before
each quadratic receiver read. No return to the film and no inferred
phase from power. Independent calibration of the reference, leakage,
drift and mode alignment require external evidence.

非标准行可加同一接收面、同向同基、同谱角锁相参考，实虚对单位 √W，
采用 exp(−iωt)，须注明参考面和来源。仅限一个模式，给定合束损耗后的场，
门内恒定，逐步先叠场再测流，不回送至膜。独立标定、漏光、漂移和配准误差
另核，功率本身不提供相位。

Define hypotheses before viewing blind records. Each entry has a
positive weight and bounds as pairs of report labels and physical
intervals. Each probe is a proposed target observation without interval_A,
with a raw half_width_A and the usual corrected error_A. Intersect each
hypothesis with each retained training cell and project onto raw current,
including both errors. Score the fraction of distinct feasible hypothesis
pairs with disjoint unions of predicted readings, weighting each pair by
the product of supplied weights. This is the expected separation indicator
for independent draws conditioned on distinct feasible labels. It does
not estimate posterior odds, detection probabilities or cost. Compare
all ties with positive best score. Fewer than two feasible hypotheses,
a failed hot barycenter or a failed probe check prevents scoring the
affected comparisons. Blind and system rows do not enter this selection.
Inspect the complete report separately. Never reuse a blind outcome to
design training or to assign weights. See tests/film_axes.py.

盲测前给定假设范围与权重，按各假设与训练域的交集投影候选原始读数，
加入校正端误差与原始半宽。对独立抽到不同可行假设的条件下，两预测并集
不相交的指示量求期望，成对权重为乘积。列出并列且正分的首选。可行假设
不足两个、训练重心失败或候选重心失败时相应评分为空。权重不从盲测获得，
不代表实际概率或成本。其余盲测及整机判据另查。

### Current log / 电流原始数据

Use film_readings.ingest(plan, csv_text, source=..., permission=...,
kind=...) or run the standard-library CLI with a UTF-8 CSV and JSON
containing plan, source, permission and kind on stdin.

~~~sh
python -BI -m os_photonics.film_readings readings.csv < plan.json
~~~

Required columns (synthetic row shown)

~~~csv
id,acquisition,receiver,clock_s,current_A,half_width_A
Ahot,run-01,T,25,0.00241199054,0.000001
~~~

Plan lists unfilled standard, hot or blind records with receiver and
all setup fields including corrected error_A. The file supplies the
acquisition clock and raw symmetric interval. Append system and probe
records separately. Preserve original bytes locally. Open Python text
with newline="" for a matching digest. Each result retains source,
permission, kind (synthetic or measured), SHA-256 of UTF-8 text, end line
and acquisition ID. Document usage rights even for restricted local
measurements. The importer neither verifies permission nor authorizes
redistribution. Never upload private data. Use globally distinct
acquisition IDs across files and instrument observations. Aliases
cannot be detected. File values cannot override roles. No new measured
evidence is included. See tests/film_readings.py.

按计划预填标准、训练、盲测的仪器与工况，含校正端 error_A，CSV 提供
唯一采集编号、采集秒数、原始安培值与半宽。整机及候选另加。保留原文，
读取时保留换行符。注明来源、使用许可和合成或实测性质。校验摘要与编号
不能证明授权或识别同次采集的别名。跨文件、仪器与留出记录须独立编号。
受限资料只在本地使用。本次无新增实测。

### Spatial lots and repeat measurements / 空间工艺与多次补测

Use film_campaign.example() and film_campaign.solve(**job) with NumPy
and SciPy. The installed CLI reads the same JSON.

~~~sh
python -BI -m os_photonics.film_campaign --example > campaign.json
python -BI -m os_photonics.film_campaign < campaign.json > replay.json
~~~

In film_array.solve, patch_groups maps patch → layer group → replacement
process group. Omitted mappings retain the common batch. A replacement
selects the whole process entry, so include the mean and the spatial
deviation in its affine terms. Each patch now uses its local film for
the optical calculation, axial Green function and slice heat capacity.
For an edge use the harmonic mean of the two local slice thicknesses,
equal half distances and the shared layer conductivity. Match slices by
layer and fractional depth. Assumes small thickness gradients, fixed
thermal geometry at the reference temperature and independent local
plane waves. Abrupt steps, sloped interfaces and lateral optical mixing
need separate models.

film_array.solve 的 patch_groups 按小区、膜层组指定替代的整组工艺参数。
未列小区沿用批次，替代组须同时包含平均和空间偏差。光学、纵向热阻和
热容均取当地膜层。以同层相对深度配对，横向两半程等长，取厚度调和平均。
限小梯度、参考温度热几何、局部平面波，未解台阶、斜界面和横向光耦合。

In film_lots.solve, set reference.transfer to a calibration.references
key. At the row clock, interpolate the dimensionless field multiplier
from (re0, im0) to (re1, im1) over clock_s. Apply to both nominal s,p
components before coherent addition. No extrapolation or drift within
a gate. Use a separate key where transfer depends on spectrum or path.
The calibration axes shift Cartesian endpoints jointly, with normalized
knots as for lots. A label such as ["reference", "drift"] denotes one
coordinate shared by all lots and receivers. Each lot mesh includes
all calibration axes, increasing max_cells requirements factorially.
Use split anchor for a known optical signal and matched reference at
one plane instead of an exposure. Assign one lot to tabulate each such
reading once. The signal has the same ray format as the reference and
its plane must agree. Anchors constrain the shared transfer and receiver
drifts together with electrical standards. film_readings.ingest accepts
anchor plans. Include all standard uncertainties in the declared budgets.
The example's single drift axis describes a known correlation between
real and imaginary changes. Independent unknowns need independent axes
and sufficient quadrature observations.

复参考 transfer 是 calibration.references 中的名称。按采集时钟在两端
实虚部间线性插值，同乘标称 s,p 场后再相干叠加，不外推，门内恒定。
不同谱线和光路可分别命名。标定轴同时移动多个端点，同名坐标在所有批次、
接收机间共享，每批网格均增加这些轴。anchor 行以已知同面同模式信号
替代热膜，选一批制表一次，与电流标准共同约束仪器和复参考漂移。CSV
可按此角色登记。误差预算须计入标准不确定度。例中实虚漂移相关，若未知
则增加独立轴和正交观测。单纯形重心检查仍无法证明全域误差。

Pass a film_lots study with probes to film_campaign. Use integer budget
and positive costs in the same named unit. Start with rounds empty.
history[-1].recommended maximizes positive pair separation per affordable
cost, with ties. report.followup retains the unconstrained comparison.
This greedy score omits the value of future decisions. Each round
records a chosen probe id and a log with film_readings.ingest arguments
including one CSV row, excluding plan. The acquisition may differ from
the recommendation. Schedule after initial training on a common clock,
using distinct probe and acquisition IDs. The receiver and time must
match. The actual interval replaces the assumed width. Other probes at
or before that time expire. Preserve an active nonblind record per lot.
Node currents are reused only within one replay of the fixed study.
Keep blind data sealed until final evaluation. Give blind exposures
separate keys and never use their values to choose rounds or weights.

用同一单位的整数预算与正整数单项成本，初始 rounds 为空。history 末项按
预算内假设对分离分数除成本排序，保留并列正分项，不预估未来决策价值。
report.followup 为无成本限制对照。逐次添加实际选择的候选编号及单行
CSV 日志，允许与推荐不同。共用时钟，训练后按时采集，读数区间取实录，
同刻及更早候选过期。每批保留非盲固定记录，独立编号与曝光，盲测只在
最后评估。合成示例先选 i1 再选 r2，用完三单位预算。热态 Airy 输入和
独立热网见 tests/film_campaign.py。未使用真实标定、成本或成品数据。

### Coherent multicarrier lots / 多谱共同时间窗

For a transient feedback exposure with a compiled space_comb bench,
supply detector.plane and detector.analyzers for each gated record.
Give one passive complex projection vector per carrier, in collect mode
order. Keep all collect ports free. Set the receiver model's source,
observations (empty for a supplied synthetic response), dark_A and comb.
The latter holds plane, source and three aligned arrays, wavelengths_nm
in exact bench order, nonnegative responsivity_A_W and phase_rad.
See tests/film_comb.py for a native OS Optics project, API and CLI.

The coherent square-law model projects by the conjugate analyzer,
multiplies each field by √R exp(+i phase), sums at the named plane on
the shared exp(−iωt) clock, squares and integrates with space_comb.gates.
Phase includes receiver transfer after the simulated paths. Supply the
relative phases independently. Power calibration alone cannot set them.
The exposure clock starts at zero, while clock_s selects slow meter
drift. Tables give comb_nodes in mesh order before inverse gain and
offset. Add carrier_C entries, beat_C and dark_C for charge_C. pair_C
includes both symmetric cross terms and the diagonal, excluding dark.
The fit uses charge divided by gate duration. State uncertainty in the
current budgets. This assumes phase lock, one coherent output mode and
instantaneous response across beat frequencies. No separate reference,
arbitrary electrical filter or inferred phase. Film heating still sums
optical states incoherently.

多谱回馈曝光用 space_comb 编译的台架。逐行给 detector.plane 与每载频
一个复投影向量 analyzers，收集端口必须空闲。接收模型给来源、观测列表、
暗电流及 comb，含同名平面、标定来源、严格按台架顺序的波长 nm、响应度
A/W 和相位 rad。投影取共轭，各路再乘 √R exp(+i 相位)，共同零时刻和
exp(−iωt) 约定下合场平方积分。标定相位只含模拟路径之后的响应，须独立
给定。clock_s 用于慢漂移。comb_nodes 为仪表漂移前节点量，载频、拍频与
暗电荷之和除窗长参与拟合。pair_C 含对角和两侧交叉项，未含暗电荷。
限锁相、单一相干输出、瞬时平方律，无额外参考和任意电子滤波。
热源仍按光态非相干求和。示例为合成，误差预算需另给。

### Shared comb standards and simultaneous readings / 多谱共标与同步补测

Run `python -BI tests/film_joint.py` from the checkout after installing
OS Photonics, OS Optics, NumPy and SciPy. It builds a synthetic two-line
plate instrument and calls film_campaign.solve. The same job as JSON
on stdin works with `python -BI -m os_photonics.film_campaign`.

In film_lots.solve, set each model's comb.transfers in wavelength order,
for example `[null,"shared"]`. A null keeps the nominal field coefficient.
A name multiplies it by the dimensionless complex calibration.references
curve at clock_s, interpolated in real and imaginary parts without
extrapolation. Reuse a key across instruments for a common factor.
Use separate keys driven by the same calibration.axes coordinate to
model different sensitivities to a common disturbance. These coordinates
share a mesh with process variables. Read the effective complex
coefficients in comb_nodes[].response_sqrt_A_W, in √(A/W).

An anchor can supply signal.plane, signal.wavelengths_nm and
signal.projected_sqrt_W (one [real,imag] per carrier at gate clock zero)
instead of a separate reference. These are known, constant envelopes
after optical projection, before receiver gain. Supply gate_s and a
raw interval as for a hot record, omitting detector and exposure.
Each beat is averaged over the gate with a sinc factor. A common phase
is unobservable. The example uses a known complex direction for drift.
A single current cannot generally resolve two free quadratures.
Midpoint checks do not bound interpolation error everywhere.

For a quoted joint cost, pass film_campaign.solve an optional
`bundles={"both":{"ids":["p","q"],"cost":3}}` alongside individual costs.
Members must share a slow clock. Select the bundle ID in a round with
one CSV containing all planned IDs and distinct acquisition IDs.
Charge its positive integer total once. Each feasible cell contributes
one box of raw reading intervals per hypothesis. Count a pair once if
every cross-hypothesis box pair separates on at least one reading.
This preserves cell membership but discards correlations inside each
box, so some distinguishable pairs may go uncounted. Compare the listed
offers per cost, without optimizing later rounds. Use independent
acquisitions for blind checks. All example prices and signals are synthetic.

安装 OS Photonics、OS Optics、NumPy 与 SciPy 后，在仓根运行上述测试。
各仪器按波长顺序给 comb.transfers。null 保持原复响应，同名项共用
calibration.references 中无量纲复因子，实虚部按慢时钟线性内插。
不同曲线可由同一标定轴驱动，与工艺变量共同约束。节点有效复系数
response_sqrt_A_W 的单位为 √(A/W)。光学标准用 anchor 行，signal
内给平面、波长序列和投影后、接收前的恒包络 projected_sqrt_W，
每路为快时钟零点实虚对，不再给 detector、exposure 或 reference。
给门窗和原始读数区间。拍频按 sinc 积分。共同相位不可观，单一读数
通常不能辨识两个自由正交分量。中点检查不能证明全域误差。

bundles 可给多个同刻候选的联合总价，保留单项价格。实际补测按组合
编号导入多行 CSV，每行须有独立采集编号，按组合正整数费用扣一次。
每个假设按可行单元保留多读数区间盒。若两假设间每对盒至少一维分离，
该假设对计一次分。盒内相关性未用，可能低估可分性。只比较所列报价
的单位费用分数，不优化后续轮次。盲检独立采集。示例费用与信号均为合成。
