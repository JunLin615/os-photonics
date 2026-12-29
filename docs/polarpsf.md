# Spatial Jones pupil and focal Stokes density · 琼斯瞳面与焦面偏振

Run `node tests/polarpsf.cjs` from a checkout. Two synthetic pupil
samples receive unpolarized light. A sign change of the y component
across the pupil makes the two sampled focal positions x and y polarized.
An x analyzer passes 0.5 W overall and extinguishes the second position.
在仓库根目录运行上述测试。下例非偏振光照明两个合成瞳面采样点，
其中一点的 y 分量反号。两个焦面位置分别呈 x 和 y 线偏振。x 检偏器
总共通过 0.5 W，在第二个位置消光。

```js
const solve = require('./os_photonics/polarpsf.cjs');
const x=[1,0], z=[0,0];
const result = solve({
  source:'synthetic', frame:'bench', wavelength_nm:500, angle_deg:30,
  port:'reflection', stokes_W:[1,0,0,0], analyzer:[x,z],
  points_m:[[-0.00025,0,0],[0.00025,0,0]], center_m:[0,0,0],
  area_m2:[1e-7,1e-7], opd_m:[0,0],
  jones:[[[x,z],[z,x]],[[x,z],[z,[-1,0]]]],
  focal_length_m:0.1, x_m:[0,50e-6], y_m:[0]
});
console.log(result.stokes_W_m2,result.analyzer_W_m2,result.analyzer_W);
```

## Basis and propagation

Use one vacuum wavelength, incidence angle in degrees, plane of incidence
xz and common phase reference planes. For each pupil sample provide
jones[point][output][input][real,imaginary] from [oblique](oblique.md).
Choose r with port reflection or t with port transmission. Matrices act
on tangential electric fields in fixed x,y order, including reflection.
Use a common unfolded output frame. Do not mix a beam-following p sign,
different ray bases or independently chosen local phase origins.

Use the [stokes](stokes.md) convention exp(−iωt) and real positive
incident_n (default 1). For transmission also specify positive real
substrate_n with a propagating exit. The code converts each Jones entry
to normal-power waves by multiplying by √(Y_out,i / Y_in,j), where
Y = (n²/q,q) and q = √(n²−n_in² sin²θ_in). The two transverse output
channels then use a scalar paraxial [PSF](psf.md) in the selected output
medium. Do not supply already power-normalized Jones matrices.

The incident [I,Q,U,V] in watts defines a 2×2 coherency matrix with
diagonals (I±Q)/2 and xy entry (U+iV)/2. Its two eigenmodes carry
(I±√(Q²+U²+V²))/2 watts. Each mode has a single input polarization
coherent across the full aperture. Apply the local matrix and the common
external phase exp(2πi OPD/λ_vac) once. Preserve spatial phase and restore
each channel's field scale before forming the focal coherency matrix.
Add the two modes incoherently. The optional analyzer is a unit complex
vector in the output power basis. It projects the field with its conjugate
transpose. No analyzer leaves the corresponding outputs null.

## Geometry and power

Supply a projected pupil perpendicular to the unfolded chief ray.
points_m, center_m and area_m2 use bench coordinates, with a common z.
Use the same pupil measure for input power and output diffraction,
with any required geometric registration applied beforehand. x_m and
y_m locate focal columns and rows. External opd_m excludes phase already
in the matrices. Keep all lengths in metres except wavelength_nm.
Use nonnegative real relative field amplitude (default 1).

Incident watts refer to all supplied samples before masking, apportioned
by area × amplitude². False mask entries remove blocked_W. A null OPD
or Jones matrix on an illuminated open sample gives missing_incident_W
and records its index. For partial_pupil, covered_output_W and
covered_analyzer_W are integrals over the known subset. Full power totals
are null. Missing fields could increase or decrease the local signal.
With no usable data the images are null, whereas a completely blocked
pupil gives zero images.

stokes_W_m2 contains four components per focal point. analyzer_W_m2
contains the selected irradiance. These densities in W/m² are not
renormalized to the sampled window. output_W and analyzer_W integrate
over the ideal full plane by pupil power conservation. Inspect the
per-channel sampling diagnostics, repeat at finer pupil and focal
resolution and verify matrix passivity separately. A large incidence
angle can be modeled in the local matrices but the focusing cone must
remain paraxial. No longitudinal focal field, multiple angular modes,
lateral scattering or partial spatial coherence is modeled. Preserve
inputs, provenance and numerical checks. No measured data are supplied.

## 基底、传播与功率

采用 exp(−iωt)，光线共用真空波长、入射角和 xz 入射面。各点 jones
为 oblique 的切向电场反射矩阵 r 或透射矩阵 t，分别对应 reflection
和 transmission。矩阵按 [点][输出][输入][实部,虚部] 排列。反射也固定
使用 x,y 次序，不翻转 p 符号。各点需要统一展开坐标、横向基和相位
参考面。入射介质折射率默认 1，透射时须给出实数基底折射率并满足
传播条件。程序按上式用端口导纳转成功率波，不要重复归一化。

输入 Stokes 单位为 W，相干矩阵 xy 项为 (U+iV)/2。将相干矩阵分成
两个互不相干的本征模式，每个模式在全瞳面上空间相干。逐点应用
琼斯矩阵和外部相位，分别对两个横向分量作标量近轴衍射，恢复实际
场幅后计算交叉项，最后按模式相加。可选检偏器为输出功率基底下的
单位复矢量，以共轭转置投影。

提供已投影到展开主光线垂直平面的坐标和面积，使用同一瞳面测度，
事先完成所需几何配准。外部光程差不重复包含矩阵已有相位。除波长
用 nm 外，长度用米，面积用平方米。入射功率按遮挡前的面积乘相对
振幅平方分配。掩膜为假时计入遮挡。有效入瞳内缺少矩阵或光程差时
只对已知部分求和，未知入射功率单独报告，全量输出功率留空。完全
缺测时图像为空，完全遮挡时图像为零。

焦面 Stokes 和检偏后辐照度单位为 W/m²，不在有限窗口内重新归一化。
全平面功率由瞳面积分计算。请独立检查矩阵无源性、采样及收敛。局部
入射角可以较大，聚焦仍须满足近轴近似。未处理纵向焦场、角度分布、
横向散射和部分空间相干。请保留输入、来源及数值证据。本例无实测数据。
