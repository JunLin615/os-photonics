# Multiwavelength mirror displacement / 多波长镜面位移

```python
from os_photonics import solve
q = solve({"task":"examples"})["fringes"]
print(solve(q)["result"]["regions_nm"])
q["channels"].pop()
print(solve(q)["result"]["regions_nm"])
```

One fixed mirror baseline in vacuum at normal incidence. Specify source,
frame including a common zero plane, positive="away", range_nm and
stationary=true. Each of 1–16 resolved lines supplies an id, calibrated
vacuum wavelength_nm treated as exact, [phasefit](phasefit.md) frames in W
and independent cross_limit_W. Include calibration provenance, zero_rad
and an absolute zero_error_rad. All phase including coating and reference
phase at z=0 must be calibrated for each line. Reference phase steps
subtract from the signal phase, opposite the additive theta_rad used
in [piston](piston.md).

    measured phase = zero + 4πz/λ  (mod 2π)

Recover a phase arc per line, expand by zero error, then translate
by every integer multiple of λ/2 in the requested interval. Intersect
sorted unions without filling holes. Limit each span to 4096 periods.
regions_nm is an outer cover conditional on all stated bounds. No
likelihood or probability is assigned. Floating-point endpoint padding
is numerical protection only. Missing phase or a full-circle uncertainty
leaves a channel unused. Inspect reports, especially if frames conflict.
partial uses only the informative lines. unresolved returns the prior.
excluded means even the informative lines reject the range.
A nonempty result does not establish calibration validity. No common
wavelength drift or unknown sample dispersion is fitted.

合成控制给出稳定镜面位移 450 nm，参考相位标定误差 ±0.002 rad，
每帧平衡功率误差 2 pW。600 nm 一条线的相位跨越 ±π，先验
[−1000,1000] nm 中保留六段。加入 640 nm 后只剩约
[449.84475,450.15525] nm。两条线的共同位移周期是 4800 nm，
放宽范围到 [−5000,6000] nm 后保留三段。若第二条线的参考相位
未标定，不能据此消除多解。曝光期间的未知运动也可改变复相干相位。

### Repeatable relative motion / 相同步进曝光的重复运动

Optionally supply motion per channel. Use [piston](piston.md) source,
clock, positive, frame (identical to the baseline), history_s_nm,
interpolation, window_s and optional motion_bound. Require repeated=true.
The signed history is a displacement *relative* to the unknown static
baseline. Every phase step in that channel must have the same normalized
motion history and shutter timing. stationary=true refers to the
baseline and the resulting time-averaged phasor. Use calibrated zero_rad
for the stationary reference, excluding the supplied motion.

The cross term acquires a complex factor C from the shutter average.
Add arg C to the zero and widen its uncertainty by asin(radius/|C|).
A small numerical allowance is included. A disk containing zero cannot
resolve an order. Incomplete coverage, unknown motion between samples
or nonrepeatable steps cannot be used to correct phase. This operation
uses phase only. It does not validate the contrast or estimate motion.

合成例 600 nm，静态位移 30 nm，叠加一周期正弦运动，峰值
600/√24 nm，复相干因子约 −0.0802061。若忽略其符号，在
[−140,140] nm 内会误报 −120 nm 附近。用 128 段及独立加速度
界后得到约 [29.555,30.445] nm。再允许采样误差 5 nm，因子
误差圆覆盖原点，不能判断位移。若不同相移帧的运动或曝光时钟
不相同，这一推断不适用。

### Repeated shutter clock offset / 重复快门的时钟偏移

A motion may include the sourced [piston clock_offset](piston.md).
Require one fixed offset for **all steps** of that channel. Independent
jitter between steps invalidates the common phasor model. For each
wavelength two virtual reference phases 0 and −π/2 enclose Re C and
Im C. clock_box lists these intervals. A disk centered at the nominal
coherence enclosing all corners then widens the phase range. Each
channel is bounded separately. Correlations between channels may make
the feasible set smaller. Never infer synchronization from this cover.

```python
from math import pi, sin, cos
from os_photonics import solve
q = solve({"task":"examples"})["fringes"]
q["range_nm"] = [-100,100]
for channel in q["channels"]:
    k = 4*pi/channel["wavelength_nm"]
    channel["motion"] = dict(source="synthetic ramp", clock="trigger s",
        frame=q["frame"], positive="away", repeated=True, interpolation="linear",
        history_s_nm=[[0,-30],[1,30]], window_s=[.375,.625],
        clock_offset=dict(source="synthetic alignment",range_s=[-.25,.25]))
    for step in channel["frames"]:
        step["balanced_W"] = 2e-9*sin(k*7.5)/(k*7.5)*cos(k*45-step["phase_rad"])
print(solve(q)["result"]["regions_nm"])
```

600 与 640 nm 两条线，镜速 60 nm/s。基线 30 nm、快门延后 0.25 s
和基线 45 nm、快门无偏移的两组相移读数完全相同。两波长都只看见
基线位移与 60 nm/s 乘以时钟偏移之和。若错误假定时钟同步，区间约
[44.838,45.162] nm，漏掉 30 nm。允许 ±0.25 s 后区间约
[29.657,60.343] nm，包含整段等效解。需要独立时钟信息或不同速度
下的观测才能区分。

### One clock across ramps / 多组匀速扫描共用时钟

Use shared_clock at the top level only when both the baseline and
clock offset are stable throughout every scan. Replace each channel's
clock_offset by this common declaration. Supply two signed samples
per ramp, with known linear interpolation, no nonlinear motion error and
coverage over every shifted exposure. Continue the preceding example.

```python
for channel in q["channels"]:
    del channel["motion"]["clock_offset"]
q["shared_clock"] = dict(source="synthetic alignment",clock="trigger s",range_s=[-.25,.25])
parallel = solve(q)["result"]
lo,hi = parallel["regions_nm"][0]
assert lo <= 30 and hi >= 60
reverse = q["channels"][1]
reverse["motion"]["history_s_nm"] = [[0,30],[1,-30]]
k = 4*pi/reverse["wavelength_nm"]
for step in reverse["frames"]:
    step["balanced_W"] = 2e-9*sin(k*7.5)/(k*7.5)*cos(k*15-step["phase_rad"])
joint = solve(q)["result"]
lo,hi = joint["regions_nm"][0]
assert 29.8 < lo <= 30 <= hi < 30.2
assert .247 < joint["offsets_s"][0][0] < .25 <= joint["offsets_s"][0][1]
print("Joint clock",joint["regions_nm"],joint["offsets_s"])
```

At constant velocity v the clock shift δ multiplies the nominal phasor
by exp(i 4πvδ/λ). Each effective displacement order [l,h] therefore
requires l ≤ z+vδ ≤ h. Keep each intersection polygon in polygons_nm_s,
with vertices [baseline_nm,offset_s]. regions_nm and offsets_s are
projections and cannot be combined independently. A missing channel
can only yield partial or unresolved information. Numerical cushions
are empirical. Restrict priors to reduce combinatorial order growth.

两次同速扫描只限制 z+60δ，时钟相关性仍保留一整条斜带。把第二次
扫描改为 −60 nm/s 后，它约束 z−60δ。交集将基线限制在约
[29.838,30.164] nm，时差约 [0.24727,0.25] s。读数是独立
匀速公式生成的合成输入，不能假定真实反向扫描无回程差或基线漂移。

### Ramp calibration / 匀速扫描标定误差

For shared_clock only, add motion.ramp_error to any ramp to allow
a constant position error at a pivot timestamp and an error in constant
velocity. Use nonnegative absolute radii. Errors are independent across
scans and fixed during the phase steps of one scan. Continue the example.

```python
for channel in q["channels"]:
    channel["motion"]["ramp_error"] = dict(source="synthetic",pivot_s=.5,
                                            velocity_nm_s=4,position_nm=2)
wide = solve(q)["result"]
lo,hi = wide["regions_nm"][0]
assert 26.8 < lo < 27 and 33 < hi < 33.2
print("Ramp uncertainty",wide["regions_nm"],wide["offsets_s"])
```

At shutter midpoint t with shift δ, position error is at most
position_nm + velocity_nm_s |t+δ−pivot_s|. Split each polygon at the
absolute-value kink before clipping to the widened order. The signed
contrast of a linear ramp is sinc(2π v duration/λ). When the velocity
interval includes a nonzero integer of 2 v duration/λ, the phasor
can vanish. Skip that observation as possible_visibility_null. This
phase-only method never estimates speed from contrast.

以 0.5 s 为位置标定时刻，允许每次扫描的位置误差 ±2 nm、速度
误差 ±4 nm/s。相同读数下，基线范围扩大到约 26.84–33.16 nm，
时差约为 0.20056–0.25 s。若速度范围扩大到容许 1200 nm/s，
600 nm 那一通道在 0.25 s 曝光内可能恰好一周期，不能保证相位有效。
未覆盖实际反向过程中的加速度或非重复误差。

### Gated phase steps / 同步门控相移

Specify the same [piston gate](piston.md) in motion.gate on every
repeated exposure of a channel. The gate multiplies both powers equally.
Use balanced_W and error_W calibrated to the same exposure normalization
as cross_limit_W. No clock offset search or shared_clock is supported
with this gate. Only the argument of the weighted phasor corrects the
baseline phase. A zero phasor gives no displacement information.

安装检查 python tests/smoke.py 使用 633 nm 合成三角运动和透过率
[0,1,0]。对真实基线 30 nm，按独立公式用 2 nW 乘
sin(θ−4π×30/633)/π 生成各参考相移 θ 的平衡功率。计入 C=i/π 后，
基线外界 [29.679,30.321] nm。错当全开将无法定相，完全忽略运动
则误判为 [108.804,109.446] nm，中心偏移 λ/8。

When gate.bounds is present, use the padded coherence rectangle
from piston. Project the four corners relative to the nominal direction.
If all lie in its open forward half plane, the extreme angles occur
at corners. Otherwise mark the channel unresolved. This test can be
conservative. Do not replace a change in magnitude by a phase shift.

透过率端点在 [0,0.05]、中点在 [0.95,1] 时，相干量主要改变
幅值，仍得到 30 nm 附近的窄区间。放宽到端点 [0,0.5]、中点
[0.5,1] 时，平坦透过率 0.5 也可能成立，相干量可为零，不能定相。

### Different histories by frame / 各帧轨迹不同

Instead of channel.motion, supply motion on every frame. Use the
same piston fields but omit repeated and clock_offset. All histories
are calibrated displacements relative to the same stationary baseline
and frame. Keep external arm amplitudes and the balanced offset fixed
after exposure normalization. A missing history or an unresolved
exposure cannot be replaced with a static phase. Each complex C and
disk radius are passed to [phasefit](phasefit.md) as modulation,
and reported in steps. Do not also correct the recovered baseline
by a mean phase. This path requires synchronized clocks.

在安装检查中，600 nm 四次曝光参考相位均为零。以 30 nm 为
未知基线，各段从 d−h 到 d+h 匀速运动，单位 nm。d 依次为
0、75、150、−75，h 为 0、75、150、0。用
0.1+1.6 sinc(πh/150) cos(π(30+d)/150) nW 生成平衡功率。
第三帧相干量为零，只测共同零偏。其余帧仍能恢复
[29.818,30.182] nm。去掉全部轨迹后，同相位读数不能定相。

## Raw complementary counts / 双端计数与级次

Give a channel the [phasefit counting](phasefit.md) object with the
same wavelength_nm. Use frames with seconds, plus_e and minus_e instead
of balanced_W and error_W. For motion histories, use actual shutter
durations. Frame-dependent gates in count mode are unsupported.
For a repeated common gate, power and cross limits refer to average
power per wall-clock second. Use common background rates or a valid
calibrated drift model. No changing gain or saturation correction.

counting_union_alpha sums the preallocated alpha of all counting
channels, including unused ones. The sum must be below one. Under
the stated Poisson model and hard calibration bounds this controls the
unconditional chance that any count interval misses its true mean.
No independence between channels is required. It gives no conditional
guarantee after selecting an order, duration or a successful run.

运行 python examples/count_phase.py。合成基线 450 nm，搜索
[−1000,1000] nm，600、640 nm 各四帧，调制度 0.8，探测效率
0.7、0.6。每通道 alpha=0.025。分别预先指定每帧平均入射光子数
500 与 5000，以四舍五入的期望电子数演示。前者保留四段，
后者只余约 [444.01,455.99] nm。未作随机抽样，不能解释为
实际仪器在给定曝光下的成功概率。

## Wavelength calibration groups / 波长共同标定误差

For static power frames only, optionally partition every channel id
exactly once in wavelength_scales. Each entry has ids, source and a
positive dimensionless range=[low,high]. Within a group actual vacuum
wavelengths equal one shared unknown scale s times the nominal values.
For signed displacement z intersect the group's bands in z/s, project
each surviving interval through the full scale range, merge overlaps,
then intersect across groups. scales[].normalized_nm and period_nm in
the reports refer to the nominal wavelength coordinates.

Assume calibration phase errors, cross-power bounds and power conversion
already cover the wavelength range. No motion, clock search, modulation
or photon-energy conversion is supported in this mode. Grouping requires
evidence for a common fractional error, not just equal tolerance numbers.

运行 python examples/count_phase.py。内置 600、640 nm 静态数据
改搜 42000 至 45000 nm。共用倍率 [0.999,1.001] 后仅有
[43606.19,43693.81] nm。分成两组则有九段。例如 z=43340 nm，
各取 43340/43350 和 43340/43330 两个倍率，折回的位移相对
450 nm 恰好相差 143 个 300 nm 周期与 134 个 320 nm 周期。
若无依据地认定两路共用倍率，就会错误排除这个解。
