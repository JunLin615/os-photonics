# Encircled energy · 圆域包围能量

Run `node tests/encircled.cjs` from a checkout. A synthetic uniform
2 mm square with 4 W total power gives fractions 0, π/16 and π/4 at
the three radii below. The largest circle collects π W.
在仓库根目录运行上述测试。下例合成均匀方斑边长 2 mm，总功率 4 W。
三个半径的包围能量占比分别为 0、π/16 和 π/4。最大圆内功率为 π W。

```js
const encircled = require('./os_photonics/encircled.cjs');
const result = encircled({
  source:'synthetic', power_W:4, center_m:[0,0], radii_m:[0,0.0005,0.001],
  psf:{
    x_m:[-0.001,0.001], y_m:[-0.001,0.001],
    psf_per_m2:[[250000,250000],[250000,250000]]
  }
});
console.log(result.samples);
```

## Coordinates and normalization

Supply a [PSF result](psf.md) or its x_m, y_m and psf_per_m2 arrays.
Use increasing axes of at least two nodes each, columns along +x and
rows along +y. Set center_m explicitly in the same focal-plane frame.
There is no automatic peak or centroid alignment. radii_m must increase
strictly from any nonnegative starting radius. All lengths are metres.

Use nonnegative intensity density in m⁻² normalized to unit integrated
energy over the entire plane. Keep absolute normalization when cropping.
A null node removes every adjacent rectangle, without interpolation
across holes. Optional power_W gives total watts reaching the full
plane. covered_W and power_bounds_W then use watts. Keep the source
label, input data, reference center and calibration uncertainties.

## Reading the result

- covered_fraction integrates the supplied density on the valid part
  of the disk. coverage is the valid **area** fraction, null at radius
  zero. missing_area_m2 covers invalid rectangles inside the disk.
  outside_window_m2 counts the part beyond the rectangular grid.
- window_integral includes all valid cells, whether inside or outside
  the requested circles. remaining_fraction = 1−window_integral remains
  signed. window_missing_m2 counts missing area within the rectangular
  window. Input coverage status, sampling warning and difference from
  a supplied PSF window_fraction appear under diagnostics.
- For a fully covered circle the two fraction_bounds coincide. Otherwise
  the upper bound adds all remaining nonnegative energy to the known
  portion. Bounds at different radii share the same unknown energy.
  If the window integral exceeds one by more than 10⁻¹², status becomes
  excess_integral and bounds are null. No computed energy is rescaled.
  Bounds assume correct input normalization and interpolation. They
  exclude sampling, calibration and numerical error.

## Circle integration

Each valid rectangle carries a bilinear interpolant. Integrate fully
covered rectangles by their corner mean times area. For a boundary
rectangle, split the x interval at circle intersections with horizontal
edges and at x=0 relative to the aperture center. Integrate along the
vertical chord exactly using its midpoint, then set x = r sin(t) and
integrate in t by eight-point Gauss–Legendre quadrature. The substitution
removes the vertical tangent at the circle rim.

quadrature_difference and area_difference_m2 sum absolute cellwise
differences against a four-point rule. They measure only the sensitivity
of circle integration for the same interpolant. Refine the input grid and
enlarge the window separately. No finite-window estimate compensates for
an unmeasured pupil, missing PSF tails or inaccurate registration.

## 坐标、归一化与结果判读

输入 psf 的结果或其三个网格数组。坐标轴递增且每轴至少两点，列沿
+x，行沿 +y。center_m 为同一焦平面下的圆心，不自动对准峰值或质心。
半径以米为单位，从非负值严格递增。

输入密度单位为 m⁻²，按整个焦平面能量积分为 1 归一化。裁剪后不可
重新归一化。空采样点使相邻矩形全部无效，不跨缺口插值。可选 power_W
为全平面总光功率，给出时同时报告圆内瓦数与范围。请保留来源、完整
输入、圆心及定标不确定度。

covered_fraction 为圆内已知能量占比，coverage 为有效面积占比，零半径
时面积占比为空。missing_area_m2 为圆内无效网格面积，outside_window_m2
为圆超出矩形窗口的面积。window_integral 为全部有效单元积分，
remaining_fraction 为 1 减去该值的有符号差。

圆域完全覆盖时上下界相同。否则保守上界假定全部剩余非负能量都可
落入未覆盖区域。不同半径共享同一份未知能量。窗口积分超过 1 且超出
10⁻¹² 容差时，保留原始积分，界限为空。界限假设归一化和插值可信，
未计入采样、定标或求积误差。

采用双线性插值。完整单元取四角均值乘面积。边界单元按圆与水平边的
交点及相对圆心 x=0 处切分，沿竖直弦精确积分，再令 x=r sin(t) 消除
边界奇异斜率，以八点高斯求积计算。与四点结果的逐单元绝对差之和
仅反映固定插值下的求积敏感性。还需独立加密原始采样和扩展窗口。
