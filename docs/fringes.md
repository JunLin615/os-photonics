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
