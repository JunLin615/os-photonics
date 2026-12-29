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

## Simultaneous source monitor / 同步源参考

An observation may carry a monitor with the same window_s, its own
response, response_error, net_mW, error_mW and saturation flag. Both
channels share the exposure gain. A monitor gain field is rejected.
Responses include all splitting and detection factors. Independent
channel calibration intervals are assumed.

For a positive signal interval [a,b] and coefficient bounds L,H, the
reciprocal gain must lie between (L·P)/b and (H·P)/a. Require every
lower endpoint to be below every upper endpoint in the same exposure.
These are linear constraints on the two powers P. A zero lower reading
adds no upper endpoint. A zero upper reading forces L·P=0. Test the
reported vertices by intersecting the **direct** gain intervals with
`node tests/linepowers.cjs`.

```python
for row in q["observations"]:
    row["gain"] = [.95, 1.05]
    row["monitor"] = dict(window_s=row["window_s"], saturated=False,
                          response=[.1,.1], response_error=[0,0],
                          net_mW=.103, error_mW=.001)
print(solve(q)["result"]["powers_mW"])
```

两次曝光均允许 ±5% 亮度变化时，上述同步合成参考使第二线下限回到
0.007018 mW 左右。把参考误差放宽至 ±0.005 mW 又允许第二线为零。
本例中参考响应已知且光谱平坦。不同步、源谱形变化或增益不共享时，
不能直接借用参考读数校正。时间标签相同仍需独立确认真实同步。

## Pointing alternatives / 指向偏差替代解

Run `python examples/pointing_alternatives.py`. Keep the two dark-subtracted
linepowers readings fixed. Recompute aperture responses for different
pointing assumptions with angularpair. Use the sum of nominal and shifted
sample changes as the coefficient error scenario at shifted settings.
The angularpair forward powers are not used to generate new observations.
Independent common brightness drift is disabled here.

同一读数在名义方向下第二线约 0.012–0.048 mW，两孔径绕 y 同偏 0.12°
则约 0.148–0.181 mW。两孔径分别偏 +0.12°、−0.12° 时没有可行解。
这些是离散的指向假设。不能把两组区间之间的空隙当作连续偏差下的
排除区间。实际误差需独立校准，固定增益仍不足以排除指向误差。
