# Exposure-aware threshold intervals / 透射扫描同步误差

```json
{"task":"crossing","source":"synthetic timed scan","axis":"sample_K","level":0.5,"error_T":0.01,"error_K":0.02,"sync_s":0.1,"up":{"thermometry":[[0,340.15],[1,340.2],[2,340.25]],"exposures":[[0.5,0.9,0.4],[1.1,1.5,0.6]]},"down":{"thermometry":[[0,339.85],[1,339.8],[2,339.75]],"exposures":[[0.5,0.9,0.6],[1.1,1.5,0.4]]}}
```

Use `python -m os_photonics < request.json` or pass that object to
`os_photonics.solve`. Every path has its own clock origin shared by the
two streams up to a constant unknown offset of magnitude ≤ sync_s.

* thermometry lists [time_s, temperature_K], strictly ordered in time.
  axis identifies the coordinate for both paths. Supply either independent
  sample temperatures or commands in kelvin. error_K bounds each reading.
* exposures lists [start_s, end_s, transmission]. Supply nonoverlapping,
  ordered windows with nonnegative normalized exposure weights. A zero
  duration denotes a point. error_T bounds absolute error of each mean.
* Assume a continuous monotone rising transmission with temperature on
  each branch and monotone temperature with time in the declared direction.
  The two paths need the same physically calibrated level. The checks
  reject incompatible ordered readings but cannot verify these premises.

Orient each path in scan order, negating temperature and transmission for
cooling. An exposure mean certainly below the oriented level implies at least
one earlier-side point inside its window. Bound crossing time from below
by that window's start minus sync_s. Use the opposite bound for a mean
certainly above. below_scan and above_scan identify these windows in original
units. Use all earlier and later temperature readings with their error
intervals, without assuming a slope or interpolating inside the gap.
Subtract the cooling crossing interval from the heating interval.
No strict bracket or insufficient time coverage yields uncovered, with no
invented width. Bounds are conservative, without directed floating-point
rounding. They have no statistical confidence interpretation.

[Independent test](../tests/crossing.cjs) integrates a cubic response over
0.25 s exposures. A 4 s positive timestamp offset at 0.05 K/s makes a
zero-width transition appear to span 0.371–0.429 K. Allowing ±4 s gives
−0.029–0.829 K. Correcting the offset gives ±0.029 K.

按[两仓固定版本](thermal_scan.md)先导出 traces.json，随后换到安装本次
Photonics 的环境，运行 `python benchmarks/read_scan.py traces.json`。
读取器仅用时序观测判别，未将模拟器写入的交点或材料参数交给求解器。
这里采用瞬时观测，假设同步误差 0.05 s、温度误差 0.002 K、透射率绝对误差
0.00005。快扫指令宽度重叠，留出慢扫或独立样温宽度可以分开。
该判据不能鉴别未知传感器动态、非单调响应或材料本征机理。
