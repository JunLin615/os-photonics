# Finite detector pixels · 有限面积探测器像元

Run `node tests/detector.cjs` from a checkout. The synthetic uniform
1 mm square spot carries 2 W. An array of two pixels with 80% active
width collects 0.8 W each, leaving 0.4 W in gaps.
在仓库根目录运行上述测试。下例 1 mm 方形均匀光斑总功率为 2 W。
两个像元的感光宽度各占节距的 80%，每个接收 0.8 W，间隙共损失 0.4 W。

```js
const detector = require('./os_photonics/detector.cjs');
const result = detector({
  source:'synthetic', power_W:2,
  psf:{x_m:[0,0.001],y_m:[0,0.001],psf_per_m2:[[1e6,1e6],[1e6,1e6]]},
  center_m:[0.0005,0.0005], shape:[1,2],
  pitch_m:[0.0005,0.001], active_m:[0.0004,0.001]
});
console.log(result.pixel_W,result.gap_W,result.outside_fov_bounds_W);
```

## Geometry and calibration

Use a [PSF result](psf.md) or supply the same strictly increasing x_m and
y_m coordinate arrays with at least two nodes each. psf_per_m2 is a
nonnegative optical density in m⁻² normalized to **unit integral over the
whole focal plane**. Do not renormalize a cropped field. power_W is the
total optical power reaching that plane before clipping or pixel gaps.
Their product is irradiance in W/m². Do not input raw camera counts.
Preserve the source label, calibration, original input and measurement
uncertainties. The example is synthetic.

The detector is parallel to the focal axes. center_m = [x,y] gives
its geometric center in the same coordinates. shape = [rows,columns].
Column indices increase toward +x, row indices toward +y. pitch_m and
active_m are [width,height] in metres. Each sensitive rectangle is
centered in its pitch cell. Omitting active_m fills every cell. The
field of view spans the full pitch cells including end gaps. No charge
diffusion, gain, quantum efficiency, saturation or noise is modeled.

## Integration and coverage

Integrate the bilinear interpolant over each intersection of a PSF
grid rectangle with an active rectangle. Endpoint weights give the
exact integral of the interpolant even for unequal spacings and
subpixel translations. No extrapolation occurs. A null node invalidates
each adjoining rectangle. Missing coverage is distinct from zero density.

- pixel_covered_W contains the known contribution. pixel_coverage is
  the covered fraction of each active area. pixel_W is null for each
  incomplete pixel. active_W and gap_W are null when the corresponding
  combined regions have missing area. Coverage comparisons use a 10⁻¹²
  fractional tolerance for geometric roundoff.
- covered_active_W and covered_gap_W together give covered_fov_W.
  Add covered_outside_fov_W to obtain window_W, the integrated power over
  all valid PSF rectangles. Tiny subtraction differences can occur.
  fov_coverage includes gaps. uncovered_fov_m2 reports missing field area.
- remaining_W = power_W − window_W is signed. When the whole detector
  is covered, missing optical power lies outside it. Otherwise any of
  that power could lie inside the uncovered field. outside_fov_bounds_W
  and active_bounds_W are separate conservative intervals, conditional
  on the supplied normalization and the interpolated density. They omit
  calibration and integration errors. If window_integral exceeds one by
  more than 10⁻¹² the status is excess_integral and both bounds are null.
  The computed integrals remain available for diagnosis.
- diagnostics.coarsening repeats the integration retaining every second
  node plus the endpoints. It reports the sum of absolute pixel differences
  and signed fine-minus-coarse window and field differences in watts.
  Missing nodes or a 2×2 grid disable the comparison. This is a sensitivity
  check. Refine the original PSF, enlarge its window and compare against
  measurement uncertainty before drawing conclusions. Inherited partial
  pupil and sampling status still matter even for complete spatial coverage.

## 几何、覆盖和误差

可直接传入 psf 结果，或提供递增的 x_m、y_m 和 psf_per_m2，每轴至少
两个采样点。密度单位 m⁻²，按整个焦平面积分为 1 归一化。不要对裁剪后
的局部视场重新归一化。power_W 为裁剪和像元间隙损失前到达整个焦平面
的总光功率，两者相乘得到 W/m²。不要直接输入相机计数。应保留来源、
定标和测量不确定度。

center_m 为阵列几何中心 [x,y]，与焦平面坐标一致。shape 为 [行数,列数]，
行沿 +y，列沿 +x。节距和感光尺寸按 [宽,高] 给出，单位米。每个感光矩形
在节距单元内居中，默认填满。视场包括完整节距单元和边缘间隙。
未建模电荷扩散、增益、量子效率、饱和或噪声。

将 PSF 网格的双线性插值在相交矩形上精确积分。不向外推断。空采样点
使相邻网格矩形均不参与积分。pixel_covered_W 为已知贡献，pixel_coverage
为已覆盖感光面积比例。覆盖不全的 pixel_W 为空。active_W 和 gap_W
分别要求感光区和间隙完整覆盖。面积比较使用 10⁻¹² 相对容差。

已知视场内感光功率与间隙功率之和再加已知视场外功率得到 window_W。
remaining_W 为总功率减去该积分的有符号差。若视场全覆盖，未采样功率
都在视场外。否则其归属未知，分别报告视场外与感光区功率的保守上下界。
这些范围以输入归一化及插值为前提，不含测量或积分误差。若窗口积分
超过 1 且超出容差，保留原始积分与差值，状态为 excess_integral，界限为空。

无缺测且可以抽稀时，保留端点并隔点重算。coarsening 返回逐像元绝对
差之和及窗口和视场的细网格减粗网格功率差，单位瓦。请独立加密原始
PSF 并扩窗。接收面覆盖完整也不能消除原入瞳缺失或采样不足的影响。
