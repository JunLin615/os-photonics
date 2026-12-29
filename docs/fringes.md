# Multiwavelength mirror displacement / 多波长镜面位移

```python
from os_photonics import solve
q = solve({"task":"examples"})["fringes"]
print(solve(q)["result"]["regions_nm"])
q["channels"].pop()
print(solve(q)["result"]["regions_nm"])
```

One stationary mirror in vacuum at normal incidence. Specify source,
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
wavelength drift, moving exposure or unknown sample dispersion is fitted.

合成控制给出稳定镜面位移 450 nm，参考相位标定误差 ±0.002 rad，
每帧平衡功率误差 2 pW。600 nm 一条线的相位跨越 ±π，先验
[−1000,1000] nm 中保留六段。加入 640 nm 后只剩约
[449.84475,450.15525] nm。两条线的共同位移周期是 4800 nm，
放宽范围到 [−5000,6000] nm 后保留三段。若第二条线的参考相位
未标定，不能据此消除多解。曝光期间的未知运动也可改变复相干相位。
