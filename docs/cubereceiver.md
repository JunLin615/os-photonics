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
