# Guided channel GD and GDD / 导波端口群延迟与色散

```js
const guidegdd=require('./os_photonics/guidegdd.cjs');
const p=[1,1,1,2,2,1,1,1];
const input={wavelengths_nm:[1000],polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,p,p,p],from:'left_TE0',to:'right_TE0'};
const r=guidegdd(input).centers[0];
console.log([r.base.gd_fs,r.base.gdd_fs2,r.comparison]);
```

For this synthetic straight segment the selected transmission has GD ≈
1.09224 fs and GDD ≈ 0.06285 fs². Adding two cells per side shifts them
by −0.01487 fs and +0.05066 fs². The second derivative is particularly
sensitive to the transverse walls. Run `node tests/guidegdd.cjs` for
analytic material and waveguide dispersion, trimming, cutoff and rejection
checks.

合成直段透射的群延迟约 1.09224 fs，群延迟色散约 0.06285 fs²。横向每侧
补两格后分别变化 −0.01487 fs 和 +0.05066 fs²。二阶导数对横向盒壁尤其敏感。
测试含材料与波导色散的独立解析对照、参考面移动、截止与拒绝情形。

## Geometry and reference phase / 几何及相位参考

Use [guidebox](guidebox.md) grids, real lossless leads, propagation
along z and exp(−iωt). Cell entries may also be material specifications
accepted by materials.indexAt, with zero extinction and coverage of every
evaluation wavelength. Material tables must not have a slope discontinuity
inside a derivative stencil. wavelengths_nm lists vacuum center wavelengths.
from and to select an incident and outgoing channel by their box labels.
Repeated labels select reflection. This computes a single complex matrix
element's phase derivatives. They can differ from [proper delays](portdelay.md)
and need not describe a pulse peak in a strongly filtering device.

trim_steps = [left,right], default [0,0], moves each reference plane
inward by that many uniform longitudinal steps. The original references
are the first and last row centers. At **each** frequency subtract
m_in θ_in + m_out θ_out, using the requested step counts m and the actual
discrete mode phase steps θ. Thus reflection traverses the trimmed lead
twice. Trimming through a material change is rejected. reference_planes_nm
is in [from,to] order.

沿用 guidebox 网格、实数无损介质和负时间指数。材料可用实折射率或材料库
规格，须覆盖所有采样点且消光为零。差分区间内材料表若存在斜率突变则拒绝。
wavelengths_nm 给出真空中心波长列表。from、to 分别指定入射和出射盒模，
同名表示反射。只计算所选复散射元素的相位导数，一般不等于延时矩阵的
本征延迟，强滤波时也不能直接预测脉冲峰值。

trim_steps 按左、右顺序指定向内移动的均匀网格步数，默认均为零。原始参考面
是首末行中心。逐频率用各通道实际离散相位步长扣除两段相位，反射时同一段
计入两次。不能跨越材料变化。返回坐标按 from、to 顺序排列。

## Frequency and basis checks / 频率与基底检查

At angular frequency ω = 2π × 299.792458 / λ in rad/fs, sample offsets
[−1,−½,0,½,1,1/√2] × h, h = relative_step × ω (default 0.001).
Apply the signs of real primary-field overlaps with the central input
and output profiles. min_overlap (default 0.95) refers to the squared
normalized shape dot product. A change in the complete propagating set,
a selected channel near or crossing the cladding light line, weak overlap
or a missing channel suppresses the derivative. Each center is tracked
locally. Recheck channel identity across separated center wavelengths.

With φ(t) the principal phase increment from the center to offset t h,
compute centered slopes and second differences at h and h/2. Return
(4 fine − coarse)/3 for both GD = dφ/dω and GDD = d²φ/dω². Step deltas
report fine minus coarse. Reject amplitudes below amplitude_floor (10⁻⁷),
phase increments reaching phase_limit_rad (π/2), or a phase mismatch
above max_check_rad (10⁻⁴) at the unused 1/√2 off-grid point relative
to the local quadratic model. Higher dispersion can also trigger this
check. Hidden phase turns still require independent step changes.

在实际角频率上按上述六个偏移求解。相位比较前，用相对中心输入和输出主场
的实重叠符号对齐。形状内积模方阈值默认 0.95。传播集合变化、选定通道跨越
包层光线或接近该线、弱重叠和通道缺失时不输出导数。不同中心之间仍需核对
模式身份。粗细两种步长使用中心相位增量作一阶和二阶差分，以 Richardson
外推给出 GD 和 GDD。同时检查低振幅、大相位步长和非等距独立点相对于二次
相位模型的残差。高阶色散也可能触发拒绝；仍需改变步长排查漏掉的整圈相位。

The wide solve repeats all samples at fixed pitch, extending each row's
outer cells by padding_cells (default 2, both widths ≤40 cells). Compare
equal labels only after confirming shape overlap and mode type. Deltas
are wide minus base. Both boxes reflect transversely. These sensitivity
checks are not error bounds. Vary both pitches and the window separately.

独立宽盒逐行延展外侧材料，默认每侧两格，扩后不超过 40 格。确认中心的形状
重叠和模式类型后才报告宽盒减原盒的差值。两者横向均反射。这些差异不是
误差上界，还须独立改变纵横间距和窗口。
