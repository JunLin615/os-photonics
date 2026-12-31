# Rotating camera and moving shutters / 旋转相机与运动遮挡

Install NumPy, SciPy, OS Photonics and OS Optics (tested at
[b13db29](https://github.com/JunLin615/os-optics/tree/b13db29eb43cc641a0f6746c14c2733fd69b2b44)).
Run offline from a writable directory. Inputs are plain JSON. The native scene is read only.

安装上述包后可在任意可写目录离线复算。JSON 输入使用只读原生工程。

```sh
python -m os_photonics.space_shutter --example > camera.json
python -m os_photonics.space_shutter < camera.json > exposure.json
```

```python
from os_photonics import space_shutter
job = space_shutter.example()
for n in (1, 2, 4):
    result = space_shutter.solve(**dict(job, subdivisions=n))
    print(result["status"], result["source_J"], result.get("readout"))
```

## Conventions / 约定

* Each rectangular pulse supplies start and duration in seconds and
  `field_sqrt_J[y][x][polarization][real,imag]` on the native source's x,y axes,
  with square samples spaced by `pitch_nm`. Sum squared magnitudes for the
  isolated pulse energy. All pulses share wavelength, source, branch and
  exp(−iωt) carrier referenced to global time zero. Divide by √duration and
  sum complex envelopes before propagation. `interference_J` is the difference
  from the isolated energy sum and may be negative.
* `branch` contains prescribed native R/T component and face choices.
  Use transparent isotropic media and centered circular planar absorbing disks
  normal to every leg. Each disk translates in its plane. Supply world mm
  displacements `mask_mm` by component and detector center `offset_mm` on
  common piecewise linear `times_s` beginning at zero. The sensor turns around
  its own center about a fixed world `axis` by unwrapped `angles_rad`.
  Use a standalone forward native observation with optional circular aperture.
* 每个矩形脉冲给出起点、时长（秒）及按行、列、偏振、实虚排列的复振幅（√J），
  间距 nm。两分量取原生光源局部 x、y，平方和为独自入射能量。共源、共波长、
  共指定反透路径，载波 exp(−iωt) 以全局零时刻为准。各场除以时长平方根
  后先相加再传播。干涉能可负。
* 介质透明各向同性。各圆盘吸收面垂直于每一段主光线，仅在面内平移。
  同一时轴从零开始分段线性插值，遮挡件和相机位移均为世界坐标 mm，
  相机绕过自身中心的固定世界方向转动，输入连续展开的弧度值。
  探测面为独立正向观测面，可加中心圆孔径。

## Integration and limits / 积分与限制

At each traversal subtract the chief group delay from disk edge crossing
times for all grid nodes. Split the source clock at these events, motion knots
for the disks and pulse edges. Divide each interval into `subdivisions` parts.
Each slice records visits and heat, prefix losses and its detector field.
Solve the forward envelope crossing independently at each pixel for the leading,
middle and trailing times. Sample the vector angular spectrum and normal flux
at the middle arrival. Approximate the received intensity by a box conserving
this slice energy between the two edge arrivals. Integrate the single-pole
response over each pixel gate analytically (`tau_s=0` gives direct overlap).
Supply per-pixel arrays for responsivity A/W, dark current A, gate start/end s
and threshold C. `above_threshold` compares total charge including dark with ≥.
Outside the optical aperture only dark signal remains.

逐程以主光线群延迟把圆盘边缘经过格点的时刻换回源时钟，连同圆盘运动节点和
脉冲边缘分段。每段再等分，记录逐次遮挡、吸热、前级损耗和接收场。
逐像元求前沿、中点、后沿到达时刻。以中点姿态重建矢量角谱与法向通量，
将该段能量均摊于两沿之间，解析积分单极响应，零时间常数直接取交叠。
逐像元输入响应度 A/W、暗电流 A、门起止秒、时间常数秒、门限 C。
含暗电荷大于或等于门限即触发，孔径外只计暗电流。

The grid uses periodic propagation, point-sampled masks and the common chief
envelope delay. No material pulse spreading, moving-boundary work, heating
feedback or edge currents. Compare temporal subdivisions and spatial windows
separately. Backward and aliased energies are maxima across sampled pixel
orientations and are diagnostics, not additive losses. The terminal deficit
subtracts rejected orders and collected energy from final-leg energy.
`uncovered_source_J` counts whole slices lacking a resolved crossing, even
when only some pixels miss. A conservative rim speed bound may give
`unresolved_crossing`. Incomplete trajectories, ambiguous ordering and
unresolved gain suppress the entire readout.

采用周期角谱、格点遮挡和共主光线包络群延迟。未计材料展宽、运动功、
热回馈及边缘电流，需分别细化分段和空间窗。反向与混叠能取像元各姿态
最大值，不可相加。末段缺额扣除被拒绝级和接收能量。部分像元未追及时，
未覆盖源能按整段记。边缘速度保守界可能导致交点未决。轨迹不足、顺序不明
或增益未决时均不给电荷结论。

## Synthetic check / 合成核对

Two 1 pJ pulses overlap for half their duration at 600 nm with π/3 relative
phase. The 2.5 pJ source includes 0.5 pJ interference. With one subdivision,
the disk absorbs 500.394 fJ on two passes combined. The camera collects
1280.455 fJ. Total photocharge at 1, 2, 4 subdivisions is
555.866080, 555.865951, 555.865882 fC. Five of nine pixels reach 90 fC.
Removing the aperture produces unresolved excess up to 0.035095 fJ per slice.
See `tests/space_shutter.py` for analytic plane wave, timing, cancellation,
independent gate quadrature and failure checks.

两束 600 nm、各 1 pJ、相差 π/3 的合成脉冲半程重叠，源能量含 0.5 pJ
干涉项。圆盘往返吸热共 500.394 fJ，相机收 1280.455 fJ。三档细分光电荷
见上，9 个像元中 5 个达到 90 fC。去孔径后单段最多多出 0.035095 fJ，
保留未决。脚本核对解析平面波、时间、相消、独立门积分和失败分支。
