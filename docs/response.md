# Power tables / 功率响应表

```python
from os_photonics import solve
import json
channel = dict(angle_deg=0, polarization="s")
table = solve(dict(task="response", source="synthetic",
                   device=dict(task="film", substrate_n=1,
                               layers=[dict(n=2, thickness_nm=150)]),
                   channels=[channel], wavelengths_nm=[400,600]))["result"]
wire = json.dumps(table)
ray = dict(channel, band="signal", power_W=1, wavelength_nm=500)
print(solve(dict(task="beam", source="synthetic",
                 spectrum=json.loads(wire), rays=[ray]))["result"])
```

The os-photonics/power/1 JSON object carries the source label, device inputs, channel rows and conventions. A film or grating (s uses TE, p uses TM) is sampled at strictly increasing vacuum wavelengths. Power fractions sum over all outgoing orders on each side. No collection aperture, diffraction direction, complex phase or inferred heat is supplied to beam. Preserve source, method settings and independent convergence evidence with the model.

Beam linearly interpolates calculated R and T in wavelength only within each channel. Angle and polarization must match exactly. The left row records absolute interpolation error against direct evaluation at the interval midpoint. For this deliberately sparse film table the interpolated R is 0.18. Refine wavelengths and recheck other interior points before use. A midpoint check cannot bound missed resonances. Solver discretization is separate. External measured spectra still use exact conditions only.

功率表按真空波长线性插值，角度、偏振必须精确匹配。区间左端保存中点与直接求解的绝对差，不能保证区间内最坏误差。表内保留结构、材料与来源，光栅功率汇总全部级次，不能代替有限孔径收集效率。实测数据仍按原条件匹配。示例刻意使用稀疏采样，使用前需加密并另查求解器离散误差。

Use device.task="grating" for both polarizations. At finite slice count even a uniform slab has different TE and TM discretization errors. The interface test at 600 nm gives T=0.96001542 and 0.95998457 for 100 slices against exact 0.96. Both errors decrease by about four on doubling slices.

功率表中光栅按 s、p 自动选择 TE、TM 求解。两种离散误差可能异号，应分别加密检查，不能用二者平均值判断收敛。

## Adaptive power tables / 自适应功率表

```python
from os_photonics import solve
request = solve({"task":"examples"})["response"]
request.update(device=dict(task="film", substrate_n=1,
                           layers=[dict(n=2, thickness_nm=150)]),
               adaptive=dict(atol=0.001, max_step_nm=20, max_depth=10))
table = solve(request)["result"]
print(len(table["rows"]), table["unresolved_intervals"])
```

Adaptive tables use os-photonics/power/2 so older readers cannot silently interpolate across an unresolved interval. The nonadaptive format stays at /1. Within each channel compare interpolated R and T against three direct solves at 1/4, 1/2 and 3/4 of each interval. Bisect if the largest absolute discrepancy exceeds atol or if the width exceeds max_step_nm. The left row contains the sampling status, depth, probes and errors. A channel can require up to 2^max_depth final intervals per seed interval. Choose max_step_nm from the expected fringe scale. The calculation can miss narrow features between probes. Refine again and compare independent wavelengths before reuse.

When the depth budget runs out, beam treats the unresolved interior as uncovered, preserving exact knots. Solver discretization and material uncertainty remain independent of interpolation error.

指定 adaptive 后采用 /2 格式，旧表仍可读取。每段在四分之一、中点、四分之三位置检查直接求解与插值之差，超出绝对容差或波长步长上限时二分。用尽深度后仍不满足要求的区间内部按未覆盖处理，端点可用。三个探测点可能漏掉窄共振，应从物理条纹尺度选择初始间隔并独立复核。
