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
