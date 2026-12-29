# Sequential two-line readings / 顺序曝光双线功率反演

```python
from os_photonics import solve
q = solve({"task":"examples"})["linepowers"]
print(solve(q)["result"]["powers_mW"])
q["observations"][1]["gain"] = [.95, 1.05]
print(solve(q)["result"]["zero_allowed"])
```

Specify two increasing lines_nm, source provenance, only_two_lines and
fixed_mix. The last two assertions require independent evidence. Each
observation supplies window_s on one clock, saturated=false, net_mW after
dark subtraction, absolute error_mW, two collected fractions response,
absolute response_error per coefficient and a positive gain interval.
Gain multiplies both reference powers during that exposure. Use [1,1]
only if independently justified. If color changes, the shared two-power
model is invalid. Timing metadata alone cannot verify stationarity.

For reading y±e and gain in [l,h], intersect the nonnegative power plane
with two half-planes. The lowest possible response dot power must be at
most (y+e)/l. The highest must reach (y−e)/h. Coefficient intervals are
clipped to [0,1]. Each line needs a positive lower coefficient somewhere
for a finite box. Treat coefficient and exposure intervals as independent.
Shared gain errors can make this conservative. vertices_mW describes
the polygon, with separate projections onto each power, the sum and the
first-line fraction (null if total may vanish). Bounded does not imply
identifiable. zero_allowed includes numerical near-zero at 1e−12 times
the line's upper endpoint. Thin polygons can be lost to rounding.

合成例从 [angularpair](angularpair.md) 的 520/526 nm 请求取 matrix 与
changes，分别当作名义响应与误差情景。后者没有经过标定，不代表严格误差界。
输入线功率 1 和 0.03 mW，各路读数误差 ±0.0001 mW。无漂移时第二线约
[0.01167,0.04835] mW。第二次曝光增益允许 [0.95,1.05] 时约为
[0,0.06842] mW。仅第一线 1.01 mW、两次增益 1 和 1.05 也能解释数据。
本例需要能独立约束增益的监测或同步通道，才能排除该单线解释。

`node tests/linepowers.cjs` checks the alternative source, an analytic
inverse with fixed coefficients, repeated identical apertures, inconsistent
readings and model rejections. The installed replay checks the stored
coefficients against a new optical calculation.
