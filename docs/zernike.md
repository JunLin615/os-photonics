# Irregular pupil Zernike fit · 不规则入瞳泽尼克分解

Run `node tests/zernike.cjs` in a checkout. This synthetic example
recovers piston and two signed tilt coefficients [0, 1, −1] nm.
The missing fourth sample contributes no data.
在仓库根目录执行上述测试。下例合成数据恢复平移及两个倾斜项系数
[0, 1, −1] nm，第四个采样点缺测，不参与拟合。

```js
const decompose = require('./os_photonics/zernike.cjs');
const result = decompose({
  frame:'bench', source:'synthetic', center_m:[0,0,0], radius_m:0.001,
  points_m:[[0,0,0],[0.001,0,0],[0,0.001,0],[-0.001,0,0]],
  area_m2:[1e-7,1e-7,1e-7,1e-7], opd_m:[0,2e-9,-2e-9,null],
  modes:[[0,0],[1,1],[1,-1]]
});
console.log(result.coefficients_m,result.sample_status,result.coverage);
```

## Data and aperture

Take points_m and the **array** area_m2 from the original
[wavefront](wavefront.md) request and opd_m from its result. Using
residual_m instead analyzes the already plane-removed field. OPD and
coordinates are in metres. Unwrap phases before converting them to OPD.
No extra reflection factor, sign change, interpolation or piston removal
is applied. Use one bench xy plane, including center_m. Provide the
reference disk radius_m and optional nonnegative inner_radius_m.
Boundaries are included. Supply an optional boolean mask per point
(true admits a sample) for irregular shapes or obscurations. Use positive
physical quadrature areas in m², with clipped cell areas calculated by
the caller where needed.

sample_status records masked, outside, missing (null OPD), or used,
in that priority order. Only used rows enter the solve. No predictions
are made for excluded samples. coverage = used_area_m2 / aperture_area_m2,
where the denominator sums all supplied unmasked areas inside the
annulus, including missing OPD. Empty denominators give null. This
fraction cannot detect locations omitted entirely from the input.

## Basis and numerical diagnostics

Specify distinct [n,m] pairs with integer 0 ≤ n ≤ 30, |m| ≤ n and
even n−|m|. The azimuth φ increases from +x toward +y. Normalize radius
r by radius_m about center_m. With a=|m|, the radial function is

    R_n^a(r) = r^a P_((n−a)/2)^(0,a)(2r²−1),

using Jacobi polynomials. Multiply by √(n+1) for m=0 or √(2(n+1))
times cos(mφ) for positive m and sin(aφ) for negative m. Thus the x
and y tilts are 2x/radius_m and 2y/radius_m in centered coordinates.
Each mode has unit RMS over a uniform full disk. On a masked, annular
or irregularly sampled pupil these modes generally lose orthogonality.
Use residual_rms_m from actual samples. Do not add squared coefficients
as a substitute for sampled variance.

The solver multiplies rows by √(area / used_area) and applies column-
pivoted Householder QR. pivots are accepted diagonal magnitudes of R.
pivot_order gives zero-based input mode indices. Stop when a pivot is
at most rank_rtol × max(1, first pivot), with rank_rtol default 10⁻¹⁰.
Unit-disk normalization sets the absolute reference scale. Rank deficiency
returns null coefficients and fitted values. Reduce modes or acquire more
independent samples. For full rank, coefficients_m follows input order,
residual_m = opd_m − fitted_m, and condition_inf_R is the product of the
infinity norms of R and its inverse. Check sensitivity to sampling, mask,
order and rank threshold. These diagnostics provide no statistical
uncertainty estimate. Preserve inputs, source and diagnostics.

## 输入、归一化和诊断

从 wavefront 请求取 points_m 和逐点面积数组 area_m2，从结果取 opd_m。
若传入 residual_m，则分解已去除平面的波前。光程差及坐标均用米，
面积用平方米。不会额外乘反射因子、改变符号、插值或去除均值。若
从相位换算，请先解包裹。center_m 与各点须位于同一 bench 水平面。

给定外半径 radius_m 和可选内半径 inner_radius_m，包含边界。可选
布尔 mask 按点定义任意形状，true 允许参与。面积权重须为正，边缘
单元请先计算实际有效面积。按掩膜、孔径范围、空光程差依次排除。
coverage 分母为所提供的孔径内未遮挡面积之和，包括空光程差点。
未提供的位置无法计入。排除点的拟合值和残差保留为空。

显式指定互异的 [n,m]，径向阶数 0 至 30，|m| 不超过 n，二者同奇偶。
方位从 +x 向 +y 增大。按上式计算径向函数，正 m 取余弦，负 m 取
正弦。各项在均匀整圆上均方根为 1，不规则或环形入瞳上通常不正交。
请使用实际加权残差，不能直接把系数平方和当成采样方差。

按面积归一化加权，采用列主元 Householder QR。主元不超过
rank_rtol × max(1, 首主元) 时停止，默认比例 10⁻¹⁰。秩亏时不返回
系数或预测值。满秩时系数按输入顺序排列，残差为输入减拟合值。
condition_inf_R 为三角矩阵及其逆的无穷范数之积。请比较网格、掩膜、
阶数和阈值变化，保留输入与诊断。这些诊断不提供统计置信区间。
