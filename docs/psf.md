# Scalar focal PSF · 标量焦平面点扩散函数

Run `node tests/psf.cjs` from a checkout. This synthetic example
uses midpoint quadrature on a 1 mm square pupil and evaluates a line
through the focal plane. The on-axis Strehl is one. The first null
is 50 µm from the axis. 在仓库根目录运行上述测试。下例用中点求积采样
边长 1 mm 的合成方孔，并求焦平面截线。轴上 Strehl 为 1，首个暗纹
距光轴 50 µm。

```js
const psf = require('./os_photonics/psf.cjs');
const grid = Array.from({length:16},(_,i)=>(i-7.5)*1e-3/16);
const points_m = grid.flatMap(y=>grid.map(x=>[x,y,0]));
const result = psf({
  frame:'bench', source:'synthetic', center_m:[0,0,0],
  points_m, area_m2:points_m.map(()=>1e-6/256), opd_m:points_m.map(()=>0),
  wavelength_nm:500, focal_length_m:0.1,
  x_m:[-50e-6,-25e-6,0,25e-6,50e-6], y_m:[0]
});
console.log(result.axial_strehl,result.psf_per_m2);
```

## Coordinate and field conventions

Use the original [wavefront](wavefront.md) points_m and area_m2 array
with its output opd_m. Alternatively use residual_m for the field after
the specified best-plane correction. Apply no additional reflection
factor. Supply a planar bench xy pupil with points and center_m at the
same z. Subtract center_m from each point to get x,y. Propagation is
toward +z, exp(−iωt), with focal coordinates X,Y measured in metres from
the nominal focus along the same +x,+y axes. For a folded path, provide
the already unfolded pupil and axes. x_m and y_m must increase strictly.
Rows follow y_m and columns follow x_m.

Assume a coherent scalar field, an ideal paraxial lens and a homogeneous
lossless medium of index n (default 1). Set f = focal_length_m, λ₀ to
wavelength_nm converted to metres, and L = λ₀ f/n. Supply relative real
nonnegative field amplitude a (amplitude array, default 1), positive
area weights A in m² and signed OPD D in metres. If input is irradiance,
take its square root first. The normalized complex amplitude is

    F(X,Y) = Σ A a exp[2πi (D/λ₀ − (xX+yY)/L)] / (L √Σ A a²).

field_per_m returns [real,imaginary] per metre with the common propagation
and focal quadratic phase removed. psf_per_m2 is |F|². Multiply by
optical power in watts through the included pupil for W/m². A constant
piston rotates the complex field. A linear path slope g shifts the ideal
peak by fg/n. Use [focus](focus.md) when vector polarization or high
numerical aperture matters.

## Coverage, peak search and energy

Boolean mask=false or zero amplitude removes a point. Null OPD at an
otherwise open point gives partial_pupil and its index in missing_indices.
The returned field and reference then use **only** known samples.
coverage is their area fraction of the supplied open points. It cannot
detect absent locations. No spatial interpolation or reconstruction of
the missing aperture occurs. Keep inputs, provenance and refinement data.

ideal_peak_per_m2 = (Σ A a)²/(L² Σ A a²) uses the same sampled aperture
and illumination with flat phase. axial_strehl evaluates the ratio at
(0,0), even off the requested grid. sampled_strehl is the largest ratio
on that grid only. peak_xy_m is the first row-major maximum. The grid
can miss a shifted or narrow peak, particularly if peak_on_edge is true.
Vary extent and spacing. The result contains no continuous peak search.

The continuous Fourier normalization gives unit integrated intensity
over the entire ideal focal plane. Irregular point quadrature is valid
only over a resolved window. window_fraction uses a two-dimensional
trapezoidal integral there and is null for a line or point. It is never
clipped or used to renormalize the image. Values above one can indicate
replica contributions or under-resolution. max_fringe_step_cycles uses
the largest pupil baseline and largest focal step along each axis. Over
half a cycle triggers focal_undersampling. Independently refine the pupil
quadrature to resolve aperture edges, rapid OPD changes and the focal
phase at the largest requested coordinate. No automatic bound covers
those errors. Check both radius-to-focal-length ratios for paraxial use.

## 坐标、能量和峰值判读

沿用 wavefront 原请求的 points_m 和逐点面积 area_m2，光程差用其输出
opd_m。改用 residual_m 相当于先校正最佳拟合平面。不要再次乘反射
因子。center_m 与瞳面各点位于同一 bench 水平面。以中心为原点，
沿 +z 传播，时间约定 exp(−iωt)。折叠光路请先展开。焦点为焦平面
坐标原点，x_m、y_m 沿同名正轴递增，以米计，结果按行 y、列 x 排列。

采用相干标量近轴透镜模型。上式 λ₀ 为真空波长换算到米，L=λ₀ f/n，
D 为光程差，A 为正面积权重。amplitude 为非负相对场振幅，默认 1。
辐照度输入须先开方。复场省略公共传播和焦平面二次相位。归一化强度
单位为 m⁻²，乘参与计算的通光功率即得 W/m²。整体相位不改变强度，
光程斜率 g 使峰平移 fg/n。高数值孔径或偏振敏感时请用矢量聚焦。

掩膜为假或振幅为零的点视为遮挡。其余点若缺失光程差，则仅按已知
区域计算并报告 partial_pupil。coverage 为所提供开放区域中的已知面积
占比。不会补造缺测数据。理想峰值按同一孔径和照明的平坦相位计算。
axial_strehl 总是在光轴处单独计算。sampled_strehl 仅取请求网格的最大
比值，多个相同最大值取行优先的首个。峰在边缘时尤其需要扩窗加密。
没有搜索连续极值。

连续模型在整个焦平面上的积分为 1。window_fraction 是有限窗口的
二维梯形积分，单行或单列时为空，不截断也不用于重新归一化。大于 1
可能来自采样不足或周期副本。按最大瞳面基线和焦面步长估计条纹相位
变化，超过半周期时报警。仍需独立加密瞳面以分辨边缘、光程起伏及
离轴相位，并检查近轴适用性。请保留来源、输入和加密结果。

The output carries phase_reference = "psf", wavelength_nm, n and
focal_length_m. Keep these with the complex field for downstream
[fiber projection](fiberlaunch.md). The field omits the quadratic
Fresnel factor. Treating it as a physical facet field changes overlap.

输出包含相位约定 psf、真空波长、折射率与焦距。保存复场时应保留这些
参数。直接把省略二次相位的复场当作光纤端面场会改变耦合结果。
