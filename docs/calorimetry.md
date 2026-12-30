# Two-site calorimetry / 双节点量热

Install this checkout and [OS Physics at c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
and run `python examples/calorimetry.py`. The inference routine itself
uses only Python. All optical, thermal and calibration inputs are synthetic.

A 0.1 W, 600 nm plane wave illuminates a film for 10 s. After the film,
3 µW of transmitted light reaches the mount, 5 µW escapes and the rest
reaches the transmission receiver. There is no return illumination.
Deducting reflection and collected transmission leaves 10.0106 µW.
Only 2.0106 µW heats the film. Each thermal node has C = 0.001 J/K
and bath conductance G = 0.0001 W/K to 300 K. The link is 0.0002 W/K.
The sample thermometer responds to heating at either location.

Calibrate each site separately with 10 µW for the same 10 s exposure.
Divide the thermometer rises by the substitution power. Verify the
coupled solution independently using sum and difference modes with
decay rates 0.1 and 0.5 per second. Assume ±2 K/W per response,
±10 µK per rise and ±10 nW missing optical power. These are bounded
errors, without probability or confidence levels.

| Inputs | Compatible specimen heat (µW) | Mount heat (µW) |
|---|---:|---:|
| End of exposure only | 0…3.58 | 0…6.86 |
| At 1 and 10 s | 1.981…2.040 | 2.935…3.066 |

The 15 s cooling point stays out of the fit. Its predicted rise spans
about 9.45–9.60 mK and contains 9.525 mK. Constant power refers to
the illumination interval, even for a reading during cooldown.

```python
from os_photonics.calorimetry import infer
row = dict(source="synthetic matched step", time_s=10, saturated=False,
           rise_K=[.01484378,.01486378], specimen_K_W=[4151.865,4155.865],
           mount_K_W=[2165.341,2169.341])
print(infer(source="synthetic 10 s on",missing_W=[10e-6,10.021e-6],
            readings=[row]))
```

For specimen and mount watts x,y, intersect x,y ≥ 0, x+y ≤ maximum
missing watts with two half planes per measurement. The lowest allowed
response must not exceed the largest temperature rise and the highest
response must reach the lowest rise. Project the resulting polygon onto
both axes. For unassigned power subtract **joint** x+y limits from the
optical interval and restrict to nonnegative values. Use paired vertices
for held response projections too. Input holdout rows need time, source
and both K/W intervals. They do not constrain the fit.

This assumes known linear nonnegative responses, full conversion of
the fitted powers to heat at those sites, matched heater distributions,
a common clock, baseline subtraction and no other thermal source.
Independent interval variation can overstate ambiguity for correlated
calibration errors. Unassigned power cannot identify any particular
scattering mechanism. Near-degenerate constraints need a precision check.

入射减反射和接收透射的差额包含样品、支架发热与未收集的出射光。
按相同时间波形分别在两个节点施加已知替代功率，建立样品温度响应区间。
只取曝光末端的单次读数不能分开两处发热。加入 1 s 温升后分别求两路功率范围，
预留 15 s 冷却读数。余量按同一可行解的功率和计算，无法据此判别散射机理。
所有结论依赖替代热源与光热分布匹配、线性响应及无其他发热的假设。

## Shared baseline voltage / 同一时刻的共用零点

Run `python -m os_photonics.calorimetry < readings.json` or call
`os_photonics.calorimetry.substitution(**request)`. The following
synthetic input uses volts, seconds and watts.

```json
{"source":"synthetic synchronized shots","missing_W":[0,0.00002],
 "heater_W":0.00001,"readings":[
 {"source":"synthetic channel","time_s":1,"saturated":false,
  "baseline_V":[0.49,0.51],"specimen_V":[0.70,0.71],
  "mount_V":[0.60,0.61],"illuminated_V":[0.57,0.58]}]}
```

Assume a common baseline B and positive linear gain at each time
across the blank, specimen heater, mount heater and optical shots.
Record absolute voltage intervals. Apply the same known power H to
each site separately. For site watts x and y the optical voltage is

    (1−(x+y)/H) B + (x/H) specimen_V + (y/H) mount_V.

The baseline coefficient changes sign at x+y=H. Clip the polygon in
each half separately using the appropriate baseline endpoints. Regions
may be disjoint. Returned intervals are projections' outer extrema.
The routine leaves uncertain calibration sign or saturation unresolved.
A drifting baseline, unknown H, unmatched timing, or a different thermal
distribution between the shots invalidates this model. Numerical edge
contacts are sensitive to floating point roundoff.

原始电压接口保留每个时刻四次读数之间共享的零点和增益。分别在两个位置施加
相同已知替代功率。总发热越过替代功率时，零点系数变号，因此分别裁剪两块区域。
返回区间取整体极值，中间可能存在不可行间隙。零点漂移和替代热源失配未建模。
