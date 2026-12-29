# Spatial coating phase and reflected PSF · 非均匀膜系与反射焦斑

Run `node tests/coatedpupil.cjs` in a checkout. In this synthetic
two-point quadrature, each region reflects 4% of its power. The matched
150 nm spacer reverses the reflected phase at 600 nm. The two amplitudes
cancel on axis. Setting opd_m to [0,300e-9] restores an axial Strehl of 1.
在仓库根目录运行上述测试。下例合成双点求积中，每个区域都反射 4%
功率。150 nm 匹配间隔层在 600 nm 下使反射相位翻转，两区轴上相消。
将 opd_m 改为 [0,300e-9] 后，轴上 Strehl 恢复为 1。

```js
const solve = require('./os_photonics/coatedpupil.cjs');
const result = solve({
  frame:'bench', source:'synthetic', wavelength_nm:600,
  stack:{substrate_n:1.5,layers:[{n:1}]}, thickness_nm:[[0],[150]],
  angle_deg:0, polarization:'s', power_W:1,
  points_m:[[-0.00025,0,0],[0.00025,0,0]], center_m:[0,0,0],
  area_m2:[1e-7,1e-7], opd_m:[0,0],
  focal_length_m:0.1, x_m:[0,60e-6], y_m:[0]
});
console.log(result.reflected_W,result.psf.axial_strehl,result.psf.peak_xy_m);
```

## Geometry and reference

Use [film](../README.md) material specifications for a common isotropic
stack, ordered toward the substrate. Each thickness_nm row replaces all
layer thicknesses for the corresponding sample, in nm. For a bare
interface pass an empty row per point. Use a single signed angle_deg,
vacuum wavelength and polarization (s or p) throughout. The return medium
has the same real index as the incident medium.

Reference every complex reflection coefficient r to the same nominal
entrance plane. Assume exp(−iωt), +z into the stack and fixed tangential
electric basis (+y for s and +x for p, including reflection). Provide
points_m, center_m and positive area_m2 on an already unfolded equivalent
pupil perpendicular to the return chief ray, following [psf](psf.md).
At oblique incidence project the footprint to that pupil first. Avoid
a second cosine weighting. The geometric carrier from the chief ray is
removed. Distances in the returned image plane are in metres.

Use external OPD only. For a common front surface, thickness changes
already alter r and need no extra propagation factor. If the front face
moves locally by Δz along the inward normal, include the extra
2 n cos(angle) Δz in opd_m once, along with other wavefront errors.
Do not double-count displacement already in [wavefront](wavefront.md).
For vacuum wavelength λ₀ in metres, the reflected pupil field is

    amplitude × r × exp(2πi OPD / λ₀).

The solver stores r separately and passes its phase as a path modulo λ₀.
Use the same fixed polarization basis if combining fields externally.

## Power and coverage

power_W is the incident optical power in this component across the
illuminated samples. Optional amplitude is relative nonnegative field
amplitude (default 1). An optional boolean mask excludes false entries.
Distribute watts in proportion to area_m2 × amplitude². Local reflected,
transmitted and layer absorption powers add over areas. The focal sum
uses coherent complex amplitudes. T includes substrate entry. The
PSF uses flat phase with the same reflected amplitude for its Strehl
reference. Irradiance in W/m² equals psf.psf_per_m2 times psf_power_W.

Null thickness rows give unknown_incident_W and null full power totals.
The covered totals and covered_layer_absorbed_W include only known
stacks. A null OPD still permits a local power calculation. Its reflected
power goes to missing_phase_W unless |r| is at or below amplitude_floor
(default 10⁻¹⁴), which goes to weak_reflection_W. These contributions
are omitted from the focal sum. A partial_pupil PSF describes the known
subset only. Missing coherent fields can increase or decrease local
intensity. Without a resolved field psf and irradiance_W_m2 are null.
The signed balance_error_W checks closure over known stacks only.

Treat every column as locally planar with slowly varying lateral
properties. No scattering at thickness steps, shadowing, walkoff,
polarization coupling, finite angular cone or vector focusing is included.
The two-point test checks interference algebra only. Refine spatial
quadrature and focal sampling separately and retain the inputs, source
and diagnostics. No measured data are used.

## 坐标、相位与功率

各点共用各向同性膜系的材料与层序。thickness_nm 每行按层给出该点全部
厚度，单位 nm，覆盖模板厚度。裸界面每点用空数组。各点采用同一有符号
入射角、真空波长和 s 或 p 分量，返回介质与入射介质相同且无损。

以名义入口面为公共参考，采用 exp(−iωt)，沿 +z 进入膜系。反射仍用固定
切向电场基底，s 为 +y，p 为 +x。点坐标、中心和面积须位于已经展开、
垂直于返回主光线的等效瞳面。斜入射时先投影足迹，不重复乘余弦。
已去掉主光线的几何载波。坐标单位米，面积单位平方米。

仅输入外部光程差。公共前表面下的厚度差已包含在复反射振幅中。若前
表面沿内法线移动 Δz，则将 2 n cos(入射角) Δz 加入 opd_m 一次。不要
重复添加 wavefront 已计入的位移。按上式将局部复振幅和外部光程差相乘。

power_W 为该偏振分量在有效瞳面上的总入射功率，按面积乘相对振幅平方
分配。可选 mask 为假的点不参与。反射、透射、逐层吸收按功率累加，
焦斑按复场相干叠加。透射计入进入基底的功率。Strehl 参考使用相同的
反射振幅分布及平坦相位。归一化 PSF 乘参与相干求和的反射瓦数得到
W/m²。

厚度行为空值时不推断膜系响应，总反射等全量结果为空，单列已知区域
及未知入射瓦数。缺失光程差时仍能计算局部功率。低于或等于阈值的
弱反射及缺相位的功率分别报告，不参与焦斑计算。局部缺测时，已知
子集的焦斑不能作为完整焦斑的下界。无可解析场时不输出 PSF。

仅适用于横向缓变的局域平面近似和标量近轴聚焦。未考虑台阶散射、
遮挡、横移、偏振耦合、有限角锥和矢量聚焦。双点示例仅检验干涉公式。
请分别加密瞳面及焦平面采样，并保存输入、来源和诊断。本例无实测数据。

## Pixel displacement / 像元位移

Run `python examples/wedge_pixels.py` with the installed package. A uniform
1 mm square at 600 nm reflects from index 1.5 through a linearly varying
air thickness (0 to 300 nm). With the common entrance plane fixed, the
round trip adds one cycle across x. For 100 mm focal length the peak
moves +60 µm, one pixel. Compare [detector](detector.md) integrals with
the continuous square's separable sinc² pattern, evaluated by midpoint
quadrature with 4096 points per pixel per axis.

At 32×32 pupil points and 16 focal steps per pixel, central pixel power
changes from 23.889 to 2.453 mW. The right pixel receives 23.889 mW.
Total reflected power stays 40 mW. Both grids are refined together, so
the observed error trend does not separate the two quadrature effects.

安装后运行上述脚本。1 mm 方瞳在 600 nm 下透过厚度从 0 增至 300 nm
的空气楔，照向折射率 1.5 的反射界面。往返相位沿 x 增加一周，100 mm
焦距对应焦斑向右移动 60 µm。总反射功率仍为 40 mW，中心像元功率
从 23.889 降至 2.453 mW。连续方瞳的 sinc² 解析图样按每轴每像元
4096 点独立积分。此处同时加密瞳面与焦面，未分离两者的积分误差。
