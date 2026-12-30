# Two-dimensional spectral receiver / 二维光栅谱线接收

Run `node tests/crossedlines.cjs` from the checkout.

```js
const solve = require('./os_photonics/crossedlines.cjs')
const request = {source:'synthetic',
  device:{period_nm:875,period_y_nm:560/0.62,thickness_nm:80,indices:[[1.5,1],[1,1]]},
  lines:[[540,0.001],[560,0.001],[580,0.001],[640,0.001]],
  receiver:{axis:[0.64,0.62,Math.sqrt(1-0.64**2-0.62**2)],na:0.05}}
const out = solve(request)
console.log(out.collected_W,out.by_line.map(l=>l.detected_W),
  out.events.find(o=>o.m===1 && o.n===1))
```

Use [crossed](crossed.md) plane-wave geometry and its power-wave p,s
convention. Provide up to 32 increasing [vacuum wavelength nm, incident W]
pairs from independent lines. Each pixel index may use [materials](materials.md)
dispersion with its original source. Both exterior indices and angles
are constant. Use the same normalized stokes = [1,Q,U,V] for every line
with U+iV = 2⟨p* s⟩. Default unpolarized. The work limit is line count
times layer count times (2H+1)⁶ ≤ 150000. Check the actual spectral
response under harmonic refinement. Power weights refer to a common
illuminated area in the ideal infinite-device approximation.

设备沿用 crossed 的平面波几何和 p,s 功率波约定。lines 依波长递增，
每项为真空波长 nm 与独立谱线入射功率 W，至多 32 条。像素可使用带
来源的材料色散。外介质折射率及入射角固定。各线共用归一 Stokes 向量，
默认非偏振。计算预算为线数乘层数乘 (2H+1)⁶ 不超过 150000。应单独
加密谐波检查光谱响应。入射功率对应无限器件近似下的共同照明区域。

receiver.axis is a laboratory unit vector. Its z sign selects transmission
or reflection. Acceptance uses the physical direction and half-angle
asin(na / exterior index). missed_W is power outside the cone on that
side only. collected_W is inside before polarization selection. An optional
unit receiver.analyzer perpendicular to the receiver axis models an ideal
linear analyzer after lossless minimal rotation of each collected ray
into the axis. For analyzer e, axis a and ray k, project its Jones rows
onto e − (e·k)(a+k)/(1+a·k). detected_W is the transmitted portion and
blocked_W the remainder. Powers add across lines and distinct directions.
There is no field recombination, beam divergence or
detector calibration in this optical sum. The optional discrete QE stage below converts detected_W to an electron-rate interval.

实验室单位接收轴 z 分量符号决定透射或反射侧。接收半角为
asin(na / 出射介质折射率)。missed_W 只计该侧锥外功率，collected_W
为检偏前的锥内功率。可选 analyzer 为垂直接收轴的单位向量。假设各
光线按最小旋转无损转到接收轴后理想线检偏，等价于将分析轴按上式
反向转至各光线后作投影。detected_W 和 blocked_W 分别为通过及被挡
功率。不同级与谱线按功率求和，未模拟相干合束、发散或探测器标定。下文可选的离散量子效率步骤将 detected_W 换算为电子率区间。

## Geometric thresholds / 几何阈值

events covers retained nonzero (m,n) on the selected side. Let
g = |(m/Px,n/Py)| and u,v be incident transverse momentum in vacuum
wavenumber units along and across this reciprocal vector. Order momentum
is (u+λg,v). With exterior index N the order is open when

    (u+λg)² + v² < N².

open_nm gives this interval restricted to positive wavelengths. For
aperture_nm, intersect that outgoing semicircle with the plane a·k =
cos(half-angle) and keep physical roots only. Test membership on each
actual line, including the wavelength-independent zero order. These are
geometric events only. Material validity, basis coverage and the sampled
line range can be narrower. Exactly grazing port samples are rejected.

events 仅列所选侧截断内有开放区间的非零级。以倒格矢方向及其垂线
分解归一入射横向动量 u,v，开放条件如上。open_nm 只取正波长区间。
aperture_nm 为出射半圆与孔径边界平面的物理解。每条实际谱线另按方向
判定，含方向恒定的零级。阈值不保证材料表、基底覆盖或输入谱线范围
内均有有效解。恰好掠射时拒绝求解。

For (+1,+1) at normal incidence, λcut = 628.46 nm and the ray angle is
asin(λ/λcut). At NA 0.05 the receiver spans 545.04–573.56 nm, passing
only 560 nm at 2.648 µW. At NA 0.10 it spans 528.67–585.72 nm, passing
540, 560 and 580 nm at 8.028 µW combined. The extra power comes from
adjacent lines. 640 nm remains closed for this order. These are synthetic
H=1 estimates. Tests independently check the meridian formula, the
weak-contrast quarter-cell Born s projection and complementary analyzer
powers under oblique circular illumination.

合成例 H=1 正入射时 (+1,+1) 级截止波长 628.46 nm。NA 0.05 接收
545.04–573.56 nm，仅收 560 nm 的 2.648 µW。NA 0.10 扩到
528.67–585.72 nm，总计 8.028 µW，新增功率来自 540 和 580 nm 邻线。
640 nm 仍截止。测试独立核对子午面解析角、弱反差四分之一单元的
玻恩 s 投影和斜入射圆偏振下两个互补分析器的功率和。

## Finite spectral width / 有限线宽

```js
const solve = require('./os_photonics/crossedlines.cjs')
const rho = Math.hypot(0.64,0.62), tilt = 86*Math.PI/180
const band = {source:'synthetic',
  device:{period_nm:875,period_y_nm:560/0.62,thickness_nm:80,indices:[[1.5,1],[1,1]]},
  receiver:{axis:[0.64*Math.sin(tilt)/rho,0.62*Math.sin(tilt)/rho,Math.cos(tilt)],
    na:Math.sin(4.5*Math.PI/180)},
  spectrum_W_nm:[[620,0.00005],[640,0.00005]],atol_W:1e-9,panels:2}
const r = solve(band)
console.log(r.bounds_nm,r.detected_W,r.changes,r.detector_status,r.quadrature_status)
```

Choose either discrete lines or spectrum_W_nm, 2 to 64 increasing pairs
of vacuum wavelength in nm and absolute incident density in W/nm.
Interpolate density linearly with zero outside the supplied interval.
Require positive integrated power, material coverage across the entire
interval and positive absolute quadrature tolerance atol_W. The two
ports use constant real exterior indices. The conservative order check
uses the shortest wavelength separately on x and y. Exactly grazing
discrete inputs remain unsupported.

选择离散 lines 或 spectrum_W_nm，后者为 2 至 64 个递增真空波长 nm 与
绝对入射谱功率密度 W/nm 的数对。区间内线性插值，区间外为零。总功率
须为正，材料数据须覆盖全区间，atol_W 是正的积分绝对容差。两端折射率
为常实数。按最短波长逐轴保守检查级次覆盖。离散线仍不可恰在掠射点。

bounds_nm includes both ports' cutoff events, selected-side aperture
events and all density and tabulated-index knots. In each segment
map u in [0,1] to the fractional wavelength u²(3−2u). Integrate this
coordinate using panels (1 through 8, default 1) embedded 3/7 Gauss–
Kronrod panels, with no endpoints. The map softens square-root onsets.
Both rules integrate a linear spectrum exactly under this substitution.
The work budget counts seven optical solves per panel and segment.
Very closely spaced events can fail floating-point resolution checks.

bounds_nm 包含两端口截止、接收侧孔径边缘、谱密度与材料表节点。每段
用 u²(3−2u) 映射到归一波长，缓和平方根开启行为。采用不取端点的
嵌套 3/7 点高斯–克朗罗德求积，每段 panels 个面板（默认 1，至多 8）。
两种规则都能精确积分变换后的线性谱密度，预算按每面板七次光学求解
计算。过于接近的阈值可能低于浮点分辨率。

orders reports integrated power per selected-side order. open_incident_W
and accepted_incident_W are the exact linear-density integrals over
segments where that order propagates or reaches the pupil. They measure
spectral coverage without diffraction weighting. changes adds absolute
embedded differences per segment. detector_error_W also checks their
sum over individual detected orders before cancellation. error_W takes
the maximum including missed and blocked power. detector_status and
quadrature_status separately compare those indicators with atol_W.
These checks cannot bound missed resonances or harmonic truncation.

orders 中每级 open_incident_W 与 accepted_incident_W 为该级传播及进入
孔径的区段上入射密度积分，不含衍射效率。changes 逐段累加嵌套规则
绝对差。detector_error_W 还按探测级分别取绝对差后求和以避免抵消。
error_W 取包含漏收和检偏阻挡在内的最大变化。detector_status 与
quadrature_status 分别按 atol_W 检查，无法界定漏采窄共振或谐波误差。

The 1 mW synthetic flat band has its center at 630 nm where (+1,+1)
is closed. The receiving interval is 621.5571 to 628.4602 nm, covering
345.155 µW of incident power. At H=1 the predicted signal is 1.433788 µW.
One to two panels reduces the detected embedded change from 21.99 nW to
0.143 nW. The two-panel missed-power change is still 4.26 µW. For an
independent angular quadrature, substitute λ = λcut cos t and integrate
λcut sin t times density and order efficiency from 0 to 8.5°. Four
panels of four Gauss nodes agree within 0.5 pW using the same field solver.

合成平顶谱总功率 1 mW，中心 630 nm 的 (+1,+1) 已关闭。实际接收区间
621.5571 至 628.4602 nm 对应 345.155 µW 入射谱权重。H=1 探测功率
约 1.433788 µW。每段一面板增至两面板，探测功率嵌套差从 21.99 nW
降至 0.143 nW，但漏收功率差仍为 4.26 µW。独立角积分令 λ = λcut cos t，
在 0 至 8.5° 积分，计入雅可比 λcut sin t。四面板四点高斯对照偏差
小于 0.5 pW，两种方法共用同一电磁求解器。

## Joint directional lines and detector coverage / 联合方向谱线与探测器覆盖

Save as `rays.json` and use the installed Python interface. 将下面的输入
保存为 `rays.json`，用已安装的 Python 包复算。

Optional installed replay / 安装回放：
`node tests/crossedlines.cjs --installed-rays`

<!-- installed-rays -->
```json
{
  "task":"crossedlines", "source":"synthetic",
  "device":{"period_nm":720,"period_y_nm":420,"thickness_nm":70,"indices":[[2,1],[1,1]]},
  "receiver":{
    "axis":[-0.7651012059048665,0.014503186401625725,0.6437466911038213],
    "na":0.005, "analyzer":[-0.018952501058806963,-0.9998203852210735,0]
  },
  "rays":[
    {"wavelength_nm":590,"angle_deg":5,"azimuth_deg":12,"incident_W":1e-6,"stokes":[1,-1,0,0]},
    {"wavelength_nm":600,"angle_deg":4,"azimuth_deg":12,"incident_W":1e-6,"stokes":[1,-1,0,0]},
    {"wavelength_nm":600,"angle_deg":4,"azimuth_deg":12,"incident_W":1e-6,"stokes":[1,1,0,0]},
    {"wavelength_nm":595,"angle_deg":3.6,"azimuth_deg":12,"incident_W":1e-6,"stokes":[1,-1,0,0]},
    {"wavelength_nm":605,"angle_deg":4.4,"azimuth_deg":12,"incident_W":1e-6,"stokes":[1,-1,0,0]}
  ],
  "detector":{"source":"synthetic","qe_bands":[
    [[590,0.75,0.85],[600,0.25,0.35]],
    [[610,0.05,0.12],[620,0.02,0.05]]
  ]}
}
```

```python
import json
from os_photonics import solve
with open("rays.json") as f:
    request = json.load(f)
for H in (1, 2):
    request["device"]["harmonics"] = H
    r = solve(request)["result"]
    print(H, [v["detected_W"] for v in r["by_ray"]])
    print(r["detector"])
```

Supply rays instead of lines or spectrum_W_nm for 1–32 statistically
independent samples. Weights are incident W on the common illuminated
area, including any angular or spectral quadrature weights. Each ray
can override device angle_deg, azimuth_deg and the request's normalized
Stokes vector. Repeated wavelengths are allowed. Every Stokes vector
uses that ray's local p,s axes. by_ray follows input order and records
the incident frame, per-order pupil test and geometric events for that
direction. The calculation does not fill unsampled directions or model
interference between rays. Compare [crossedgap](crossedgap.md) for a
continuous geometry check or coherent order reception.

用 rays 代替 lines 或 spectrum_W_nm，提供 1 至 32 个统计独立的样本。
incident_W 是共同照明区域上的入射功率，包含所需的角度或光谱求积权重。
每行可覆盖器件的入射角和方位角，以及请求的归一化斯托克斯向量。
允许重复波长。偏振使用该光线自身的 p、s 基。by_ray 按输入顺序保留
入射基、逐级孔径判断及该方向的几何阈值。未采样方向不会自动补齐，
不同光线之间不相干。连续几何覆盖或相干接收可参考 crossedgap。

The optional detector accepts discrete lines or rays. Provide a source
and sorted, strictly separated calibrated wavelength intervals. Each
interval contains increasing [vacuum nm, lower QE, upper QE] knots.
Use equal endpoints for exact values. The two curves are piecewise
linear within each interval, including its endpoints. For detected
power P in W the photon rate is P λ/(hc) with λ in m. Multiply by
external quantum efficiency to bound primary electrons per second.
Sum bounds without renormalization. band_index is zero-based. Outside
calibration, including between intervals, band_index is null and QE
remains in [0,1]. uncovered_W counts post-analyzer power affected.
status is incomplete when that power is positive. Optical rejection
and missing detector calibration are recorded separately.

离散 lines 和 rays 可附加 detector。提供来源和按波长升序、严格分离的
标定区间，各区间按真空波长递增给出 [nm, 量子效率下界, 上界]。上下界
相等表示给定值。区间内分别做分段线性插值，含端点。按检偏后功率 P 和
以米计的 λ 求光子率 P λ/(hc)，乘外量子效率得每秒初级电子数范围，
直接累加，不重新归一。band_index 从零编号。标定区外及区间空档均
设为 null，量子效率取 [0,1]。uncovered_W 单列受影响的检偏后功率，
大于零时 status 为 incomplete。孔径漏收和缺少标定分别记录。

The sensor is linear with at most one primary electron per photon and
no additional angle or polarization response. The interval covers
supplied QE limits only. It excludes gain, noise, saturation, calibration
model errors, source sampling and harmonic truncation. At H=1 the
590 nm ray misses the aperture. At 600 nm s and p give 14.600 and
0.850 nW. The 605 nm ray delivers 14.371 nW in the calibration gap.
The combined interval is 3.389–8.678 × 10¹⁰ electrons/s. At H=2 it
changes to 3.503–8.971 × 10¹⁰ electrons/s. Independently check the
matched-medium polarization and photon limits with
`node tests/crossedlines.cjs`.

假设探测器线性，每光子最多一个初级电子，无额外方向和偏振依赖。
区间仅反映量子效率界限，不含增益、噪声、饱和、标定模型误差、光源
采样或谐波截断误差。H=1 时 590 nm 光线漏收，600 nm 的 s 和 p 分别为
14.600 和 0.850 nW。605 nm 的 14.371 nW 落在标定空档。合计为
(3.389–8.678) × 10¹⁰ 电子/秒。H=2 后变为 (3.503–8.971) × 10¹⁰
电子/秒。同名测试用匹配介质独立核对偏振投影及光子数界限。

## Common detector under harmonic refinement / 共用探测器的谐波对照

Run after installation, or use `node tests/crossedlines.cjs` for the
calibration vertex check. 安装后可运行下例，同名测试还会核对所有标定端点组合。

```python
from os_photonics import solve
q = dict(task="crossedlines", source="synthetic",
         device=dict(period_nm=720, period_y_nm=480, thickness_nm=90,
                     indices=[[2.3, 1], [1, 1]]),
         receiver=dict(axis=[0, 0, 1], na=0.3),
         lines=[[515, 1e-6], [585, 2.85e-6]],
         detector=dict(source="synthetic", qe_bands=[[[500,.15,.17],[600,.8,.82]]]),
         compare_detector=dict(harmonics=2, atol_e_s=1e11, minimum_e_s=4.4e12))
r = solve(q)["result"]
a = r["refinement"]
print(r["detector"]["bounds_e_s"], a["detector"]["bounds_e_s"])
print(a["delta_W"], a["delta_bounds_e_s"], a["coarse"], a["fine"], a["status"])
```

Optional compare_detector uses discrete lines or rays and a calibrated
detector. Solve H=1 and H=2 at the same operating points. The work cap
is sample count × layer count × (3⁶ + 5⁶) ≤ 150000. Equal open and
accepted order sets are required. changes follows the input sequence.
delta_W is the net post-analyzer change, fine minus coarse. absolute_sum_W
adds absolute sample changes to expose cancellation.

The unknown QE at each calibration knot is shared across both solves.
For this audit the actual QE curve is assumed linear between the same
knots, with independently selectable knot values inside their intervals.
For each knot j, sum the photon-rate differences of all samples times
their interpolation weights for j. Multiply each signed sum by its
lower or upper QE according to sign, then add to obtain the two extreme
changes delta_bounds_e_s. coefficients gives the sums. An uncovered
wavelength uses a single [0,1] variable shared across repetitions.
Subtracting independent rate intervals would allow the detector to
change during refinement.

compare_detector 仅用于离散 lines 或 rays 和带标定信息的探测器。同样
的样本分别用 H=1、2 求解，样本数 × 层数 × (3⁶ + 5⁶) 不超过 150000。
两次传播级和入选级集合须相同。changes 按输入次序记录细减粗的差异。
delta_W 为检偏后功率净变化，absolute_sum_W 则累加各样本变化的绝对值。

两次求解共用同一探测器。本对照假定实际量子效率在同一批节点之间线性
变化，各标定节点的值可在其区间内独立取值。先把每行光子率变化按插值
权重分配并汇总到各节点，得到 coefficients，再按系数正负选取效率上下界，
求得差异范围 delta_bounds_e_s。标定空档内同一波长的重复样本共用一个
[0,1] 未知量。直接相减两个独立区间会错误地允许两次使用不同探测器。

atol_e_s limits the largest absolute change in primary electrons/s.
For optional minimum_e_s each support independently reports meets
(lower endpoint ≥ minimum), below (upper endpoint < minimum) or
indeterminate. within_tolerance requires the change check to pass
and any requested decisions to be determinate and equal. A stable
below decision still means the device misses the requested minimum.
This is a two-support sensitivity test. It supplies no continuum error
bound and does not include optical-model or source uncertainties.

atol_e_s 限制初级电子率变化的最大绝对值。若提供 minimum_e_s，两种截断
分别报告满足下限、低于下限或无法判定。仅当变化通过检查且所要求的判定
明确一致时返回 within_tolerance。两次均低于门槛仍表示器件不合格。
两种截断差异无法约束连续解误差，不含光学模型或光源不确定度。

| Model / 模型 | 515 nm (µW) | 585 nm (µW) | Rate / 电子率 (10¹²/s) |
|---|---:|---:|---:|
| H=1 | 0.51658 | 2.01339 | 4.497–4.642 |
| H=2 | 0.70215 | 1.82771 | 4.232–4.376 |
| Staggered / 交错网格 6×6 | 0.91861 | 1.48295 | 3.657–3.792 |

The example's net power changes by −0.111 nW, while the sum of absolute
changes is 371.26 nW. The rate change is [−2.729,−2.585] × 10¹¹/s.
The minimum decision flips from meets to below. Check independently
with the existing transverse finite-difference solver on the transmitted
zero order. It shares axial propagation. A 4×6 stencil introduces an
extra propagating order at 515 nm and is rejected. The 6×6 stencil
agrees on the failed minimum but differs materially from H=2 in rate.
Leave the result unresolved.

本例总功率变化 −0.111 nW，样本绝对变化之和 371.26 nW。电子率变化
[−2.729,−2.585] × 10¹¹/s，判定由满足变为低于门槛。下例用独立横向
差分离散检查透射零级，轴向传播算法仍共用。4×6 网格在 515 nm 多出
传播级，程序拒绝比较。6×6 网格同样低于门槛，但电子率与 H=2 仍相差
明显，保留未解决判定。

```python
rates = [0., 0.]
for w, power in q["lines"]:
    device = dict(q["device"], task="crossed", wavelength_nm=w, staggered_grid=[6, 6])
    orders = solve(device)["result"]["staggered"]["orders"]
    zero = next(o for o in orders if o["side"] == "T" and o["m"] == o["n"] == 0)
    photons = power * sum(zero["power"]) / 2 * w * 1e-9 / (6.62607015e-34 * 299792458)
    for i in (0, 1):
        rates[i] += photons * (0.15 + 0.02*i + 0.0065*(w-500))
print(rates)
```
