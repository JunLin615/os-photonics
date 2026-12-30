# Rectangular coherent receiver / 矩形相干接收面

```json
{"task":"cubereceiver","device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":40,"cells":[{"ijk":[0,0,0],"n":1.5}]},"axis":[0,0,1],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12}
```

Run `node tests/cubereceiver.cjs`. Synthetic example with no measured data.
Use a [cubewave](cubewave.md) device in a uniform transparent host, with
its incident phase at the coordinate origin and exp(−iωt). Only scattered
light reaches an ideal receiver. Assume perfect rejection of the direct beam,
no near-field coupling, no aberrations and no readout noise.

## Plane and mode

The rectangle center is D axis, D = distance_m. Its width and height size_m
are along x_axis and axis × x_axis, both transverse unit vectors. A point
r u at range r in metres with unit direction u subtends dΩ = (axis·u)dA/r².
For k in inverse nm, source pitch d and cell centers R in nm, take

    F = k² ∏ sinc(k d uᵢ/2) (I−u uᵀ) Σ P exp(−ik u·R) .

P is moment_nm3 and sinc(x) = sin(x)/x. Integrate |F|² dΩ to obtain
cross_section_nm2. Multiply by 10⁻¹⁸ and irradiance_W_m2 to get collected_W.
The phase reference includes propagation from the origin to each plane point.
Assume ideal lossless ray-wise polarization alignment to common output axes.
The input transverse vector corresponding to output unit e is
e − (e·u)(u+axis)/(1+axis·u). The unit complex Jones analyzer a defaults
to [[1,0],[0,0]]. Apply a† in the aligned basis, using the resulting amplitude
f to define A = 10⁻⁹ f √(irradiance_W_m2 dΩ/dA) exp(i k r 10⁹) in √W/m.
This model requires polarization correction optics, especially at large
angles. It does not describe the response of bare tilted photodiodes.

selected_W integrates |A|². A uniform-amplitude reference over the same
area S has center phase reference_phase_rad relative to the incident origin,
total power reference_W (default zero) and matched polarization. For spherical
wavefront (default) let φ = k(r−D)10⁹. For plane use φ = 0.
mode_sqrt_W = ∫ A exp(−iφ)dA / √S. Its squared modulus mode_W is the power
in that mode. Balanced lossless 50/50 outputs plus_W and minus_W include
all selected power and reference power. Their difference beat_W equals
twice the real part of mode_sqrt_W times the conjugated center reference
amplitude. The splitter convention absorbs fixed phase into the reference.

## Accuracy

Tensor Gauss integration compares nodes per dimension (3–32, default 10)
with twice that order. metric uses relative solid angle, changes of total,
selected and mode power normalized by collected power and the complex mode
change normalized by √collected_W. beat_change_bound_W bounds the change
between these orders only. Near a dark fringe compare absolute changes.
Status unresolved retains estimates if metric exceeds rtol (default 1e−5),
if the reference path variation plus estimated source phase span exceeds
π nodes/2, or if any far_zone_terms exceeds 0.01. These terms are source
radius / D, 1/(kD), k radius²/(2D) in consistent units, using a bounding
radius about the origin. The thresholds are screening heuristics. Check
distance and angular refinement separately. Source status other than computed
returns source_unresolved. Spatial convergence is inherited from cubewave.

The example gives 0.225534 sr, 8.6281×10⁻¹⁷ W collected and
−5.73367×10⁻¹⁵ W difference. Moving by half a host wavelength at fixed
angular aperture reverses this difference. Tests also integrate six square
faces around two touching cubes and recover 43.301813 nm² from independent
extinction minus absorption. Orthogonal circular projection on a square can
pass local power but have zero coherent overlap.

## 中文

输入为完整立方体格器件和合成照明。远区矩形中心沿 axis，距离 distance_m，
宽高 size_m 分别沿 x_axis 与 axis × x_axis，长度均为米。入射原点相位为零。
假定直射光被完全隔离，逐光线无损校正偏振到共同横向基，未模拟裸探测器的
倾斜响应。计算包含单格形状因子、格心相位、投影立体角、实际传播光程。
截面 nm² 乘 10⁻¹⁸ 和入射辐照度 W/m² 得收集功率。复单位检偏向量默认沿 x_axis。

本振在接收面等幅，中心相位单位弧度，默认与原点发出球面波匹配，也支持平面波。
selected_W 为检偏后全部功率，mode_W 仅为相干重叠部分。平衡分束两路之差为
beat_W。示例收集 0.225534 sr，固定角宽移动半个介质波长可反转差值。
六面拼合测试与独立消光减吸收吻合。所有结果均为合成算例。

求积阶数加倍，报告功率和复振幅变化。相位跨度过大、远区条件不足或求积
差异超限均标记 unresolved。阈值仅用于筛查，不保证误差上界。源场不通过时
返回 source_unresolved。仍需核查格距、距离及孔径积分收敛。

## Incident-phase cells / 保留入射传播相位的格子

For a cubewave device with basis = "incident", replace P in F by
phase_coefficient_nm3 and use ∏ sinc(k d (uᵢ−sᵢ)/2) for incident direction s.
For a weak cube the backward to forward differential cross section ratio
then approaches sinc²(kd) at normal incidence. The narrow-aperture test
checks both absolute directional cross sections against the first Born limit.

器件选择 incident 时，使用格心极化系数和出射减入射方向的形状因子。
正入射弱反差立方体的后向与前向微分截面之比趋于 sinc²(kd)。
窄孔径合成检验同时核对两个方向的绝对截面。

## Mixed pitches / 混合格距

For a [locally refined device](cubewave.md), sum the resolved child
amplitudes using each center and half-pitch form factor. Coarse neighbors
use the original pitch. The parent integrated dipole alone loses the
directional phase across children. A weak-loss test checks the absolute
on-axis forward differential cross section against the coherent sum of
the two projected cube amplitudes.

若器件指定 refine_ijk，细化区域在各子格格心计算传播相位，形状因子使用半格距。
未细化区域保持原格距。父格汇总偶极矩不再重复进入接收面积分。

### Complex mode on a nested mesh / 嵌套网格复振幅

```json
{"task":"cubereceiver","mode_goal":true,"device":{"task":"cubewave","wavelength_nm":532,"pitch_nm":80,"cells":[{"ijk":[0,0,0],"n":[3,0.1]},{"ijk":[1,0,0],"n":[1.3,0.02]}],"spatial_check":true,"absorption_goal":false},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7}
```

Request mode_goal and enable spatial_check on the source. Its original
limits, warnings and rejection rules apply. The ordinary output retains
the parent mesh. For the additional mode_goal result, the analyzer,
finite aperture and reference wavefront give a complex row h acting on
child field coefficients, including index contrast, volume and form
factor. With child operator A and lifted field residual r, solve
Aᵀz = hᵀ. The change in mode amplitude equals zᵀr. The Jones projection
has already conjugated the analyzer. Sum cells[].work_sqrt_W as complex
numbers before calculating the power change. Individual terms can cancel.

lift_error_sqrt_W compares the lifted field projection to the original
receiver. quadrature_change_sqrt_W sums the magnitudes of the changes
in parent work at doubled aperture order. Both are screened relative to
the larger of the collected amplitude scale and the mode change. A
resolved flag covers that screen and the two linear residuals only.
Recheck spatial and volume quadrature errors separately. A nearly dark
port can require a tighter absolute amplitude check.

合成例中，倾斜接收面配合椭圆检偏，网格全分后的复振幅变化约
(−1.815 − 18.359i) × 10⁻⁹ √W。模式功率增加 6.977 fW，参考相位
0.7 rad 的差分拍频读数却减少 26.431 fW。测试用独立全分正向求解
核对两者。此处只比较两级离散，不能据此保证连续解精度或实测性能。

### Portable polarization response / 固定条件下的偏振响应

```python
import json
from os_photonics.cubepolar import build, replay

case = {"task":"cubereceiver","mode_goal":False,"device":{"task":"cubewave","cells":[{"ijk":[0,0,0],"n":[1.7,0.03]}],"pitch_nm":40,"wavelength_nm":532,"nodes":4},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7}
model = build(case, [1,0,0], "synthetic 40 nm cube")
assert model["status"] == "computed"
copy = json.loads(json.dumps(model))
print(replay(copy, [(1,.8,.36-.48j)]))
print(replay(copy, [(.5,.8,.36-.48j), (.5,-.8,-.36+.48j)]))
```

build uses five installed forward solves at the exact stored conditions.
Omit device.polarization. Supply the real unit input x vector, with
y = propagation direction × x. For fixed irradiance and reference, each
ensemble member gives probability and a unit complex Jones vector (x,y)
including phase relative to the reference. replay uses only the packet
and Python arithmetic. Never edit the stored setup to extrapolate it.

For independent readers, collected_W and selected_W each encode a
Hermitian matrix [Hxx,Hyy,[Re Hxy,Im Hxy]]. Use EᴴHE. The four probes
are x, y, (x+y)/√2 and (x+i y)/√2. mode_row_sqrt_W has two complex pairs
giving a linear row m. The mode amplitude is mE. Require Hcol ≥ Hsel ≥ mᴴm
as quadratic forms up to rounding. minimum_slack_W reports the smaller
eigenvalue of each difference. The holdout Jones vector (0.6,−0.48−0.64i)
tests the reconstruction against another forward solve. Relative thresholds
use the larger basis collected power and its square root. This checks
polarization compression only. Keep the probe diagnostics for grid and
aperture checks. All complex pairs use real then imaginary order.

模型只允许改变入射偏振和相对相位。按概率平均各态的三种功率，用平均
复振幅计算与固定参考的拍频。例中两组入射拥有相同偏振相干矩阵，各项信号
功率相同，拍频却从 −6.658 fW 变为零。只给偏振相干矩阵无法推断参考相位
关系。留出误差只检验压缩过程，合成结果未包含实物校准或采样噪声。

#### Missing phase / 参考相位未知

```python
from os_photonics.cubepolar import coherency_bounds
out = coherency_bounds(copy, .5, 0j)
assert out["status"] == "computed"
for sign in (-1, 1):
    states = [(p, sign*complex(*x), sign*complex(*y))
              for p, x, y in out["upper_states"]]
    print(replay(copy, states)["beat_W"])
```

Provide Jxx and Jxy = mean(x conj(y)) for a unit-trace polarization
coherency J at the stored irradiance. No reference correlation is given.
Cauchy bounds the absolute beat by 2√(reference_W mode_W). To attain it,
rotate the Jones basis to put the mode in the first coordinate. Fix both
magnitudes to the square roots of the rotated diagonal. Fix the first phase
at the reference. Choose opposite phases of the second coordinate with
probabilities (1±ρ)/2, where ρ is the magnitude of the normalized rotated
cross correlation. Match its argument by the phase of the second coordinate.
Rotate back and check J. A global sign flip gives the other endpoint.
Mixing the two ensembles realizes the interval. This construction presumes
no extra restrictions on which polarizations share a phase.

示例中单位迹的非偏振输入给出拍频区间约 [−15.302,15.302] fW。上界样本
见 upper_states，整体反号即可达到下界。若光源另有相位约束，此范围可能
过宽。未知相位不能直接设为统计独立。

#### Conditioning on total collected power / 总接收功率约束

```python
from os_photonics.cubepolar import aperture_bounds
print(aperture_bounds(copy, [1.45e-16,1.46e-16], "synthetic 40 nm cube"))
```

Use the total collected signal before the analyzer, in watts, with
background and reference removed. The incident irradiance must already
be known. For normalized Stokes s=(Q,U,V), use Jxy=(U+iV)/2 and
Jxx=(1+Q)/2. A Hermitian form gives (Hxx+Hyy)/2 plus the dot product of
s with ((Hxx−Hyy)/2, Re Hxy, Im Hxy). Thus the allowed ball is clipped
by two parallel planes. For each objective sign clamp the unconstrained
axial optimum to the allowed interval, then maximize the transverse
component on the remaining disk. A polarization-independent monitor only
checks consistency. Disjoint intervals give inconsistent.

Ranges are separate extrema. Each endpoint has a normalized Stokes witness.
Check roundoff near tangency and near zero eigenvalues. In a synthetic
arithmetic check C = 2+Q W, S = (1+V)/2 W, mode power S/2 and
C in [2.6,2.8] W imply |V| ≤ 0.8. Both signs occur at Q=0.6.

需先标定入射辐照度，并从总接收功率中扣除背景及参考光。检偏前的读数
仅限制偏振球的一部分。检偏功率和模式功率的上下限分别给出归一化 Q,U,V
样本，极值未必由同一输入同时取得。区间只反映输入读数及未知偏振带来的
不确定性，模型和离散误差需另计。

### Offline file exchange / 独立读取模型文件

From the repository root after installation, build once. Copy the generated
JSON and os_photonics/cubepolar.py to a Python 3.9+ environment for replay.
The second command uses only the standard library.

```sh
echo '{"request":{"task":"cubereceiver","mode_goal":false,"device":{"task":"cubewave","cells":[{"ijk":[0,0,0],"n":[1.7,0.03]}],"pitch_nm":40,"wavelength_nm":532,"nodes":4},"axis":[0,0.6,0.8],"x_axis":[1,0,0],"distance_m":0.001,"size_m":[0.0006,0.0004],"irradiance_W_m2":1000,"reference_W":1e-12,"analyzer":[[0.6,0],[0,0.8]],"nodes":6,"reference_phase_rad":0.7},"input_x":[1,0,0],"source":"synthetic 40 nm cube"}' | python -I -m os_photonics.cubepolar > response.json
echo '[{"ensemble":[[1,[0.8,0],[0.36,-0.48]]]},{"xx":0.5,"xy":[0,0]},{"collected_range_W":[1.45e-16,1.46e-16],"source":"synthetic 40 nm cube"}]' | python -I -S os_photonics/cubepolar.py response.json
```

The reader accepts one query or a JSON array. Each ensemble entry is
[probability,[Re x,Im x],[Re y,Im y]]. Other queries use the coherency
or aperture contracts above. Preserve the original file, its source
and holdout diagnostics. Internal power checks cannot authenticate
provenance. Require a fresh build for changed conditions.

生成模型需要已安装的求解包和 Node。带上 JSON 与单个读取脚本即可用标准库
离线复算三类查询。批量输入按原顺序返回。读入前核对模型来源和适用工况，
波长、器件、参考光和检偏器等条件改变时重新生成。

## Locally refined incident carrier / 入射载波局部细分

Use the oblique [cubewave](cubewave.md) example with basis "incident"
and refine_ijk as device in the initial receiver example. Each child uses
its own phase_coefficient_nm3 and pitch in the momentum-transfer factor.
The synthetic mixed case gives beat_W = −2.118159 × 10⁻¹³ W. Splitting
both parents and supplying a direct 40 nm grid both give −2.119509 × 10⁻¹³ W.
The regression test also compares both complex mode components for a
heterogeneous refined cube. Run mode_goal on the unsplit input separately.

将 cubewave 文末的斜入射算例作为本文首例器件。逐子格使用载波极化系数、
格心和实际格距。混格与全分的差分功率见上。异质格测试另核对复振幅实部和虚部。
mode_goal 应使用未细分的输入单独求解。

## Deep destructive interference / 深相消端口

For the uniform reference define Z = √S A exp(−iφ) in √W. Under a uniform
area average M = ⟨Z⟩ is the complex mode coefficient. The weighted online
variance U = ⟨|Z−M|²⟩ is returned as unmatched_W. It includes all selected
power orthogonal to the reference mode. With reference amplitude R in √W,

    P± = (U + |M ± R|²)/2 .

This avoids cancellation in both selected_W − mode_W and the difference
between total input power and the interference term. Keep using beat_W for
a weak difference between bright outputs. diagnostics reports absolute
order changes delta_plus_W, delta_minus_W, delta_unmatched_W and signed
port_closure_W (two outputs minus two inputs). The receiver status uses
the original collection scale. Check these changes against the dark power
itself before interpreting a null.

Optional reference_phase_halfwidth_rad in [0,π] defaults to zero.
phase_interval.plus_W and phase_interval.minus_W are [minimum, maximum]
over that symmetric interval about reference_phase_rad, holding all other
inputs fixed. For angular distance δ to cancellation, the coherent squared
difference is (|M|−|R|)² + 4|M||R| sin²(δ/2). Clamp the range of δ to [0,π].
This is deterministic phase sensitivity. It excludes field, distance,
amplitude and instrument uncertainties and cannot certify a detection limit.
These outputs apply to the direct cubereceiver solve.

**Synthetic numerical check.** Start with the first example. Set distance_m
to 0.1, size_m to [0.00002,0.00002], nodes to 4. Use reference_W = mode_W
and reference_phase_rad = atan2(Im M, Re M) from an initial solve.
At halfwidth 10⁻⁸ rad the minus port ranges from about 1.49×10⁻⁴⁰ to
9.35×10⁻⁴⁰ W. Only the idealized equations have been tested at this scale.
For a centered x dipole on a narrow square let p be half-width divided by
distance, v = kd/2 and B = (1−v cot v)/2 − v²/6. Expanding the cube form,
ray projection and square root of the solid angle Jacobian gives relative
field variations (B−5/4)(x/D)² + (B−3/4)(y/D)². The independent leading
variance ratio U/|M|² = 4p⁴[(B−5/4)²+(B−3/4)²]/45 is 1.889×10⁻¹⁷.
The test also checks the phase-induced increase at 10⁻⁸ rad.

均匀本振下，对检偏场去掉本振波前后计算复振幅的面积均值与加权方差。
unmatched_W 表示与本振模式正交的检偏功率。两端口使用上式直接累加非负项，
避免相消时大数相减。两个亮端口之间的微弱差值仍应读取 beat_W。
检查 diagnostics 中两阶求积的端口功率变化和闭合差。整体状态没有保证暗端口
达到相同的相对精度。

reference_phase_halfwidth_rad 取 0 至 π，默认 0。phase_interval 下的 plus_W
与 minus_W 给出仅改变本振相位时各自的最小和最大功率。示例为数值压力测试，
只核对理想方程的小角度解析极限。该区间未包含场误差、光程误差、幅度标定或
仪器噪声，不能作为实际探测限。
