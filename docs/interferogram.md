# Phase-stepped scattering microscopy / 相移散射显微成像

```python
from math import pi
from os_photonics import solve

axis = [-1e-6, 0, 1e-6]
image = dict(task="scatterimage", source="synthetic", irradiance_W_m2=1e6,
             device=dict(task="voxeliter", wavelength_nm=532, pitch_nm=20,
                         cells=[dict(ijk=[0,0,0], n=1.5)]),
             axis=[0,0,1], x_axis=[1,0,0], na=0.8, magnification=20,
             x_m=axis, y_m=axis,
             detector=dict(shape=[1,1], center_m=[0,0], pitch_m=[2e-6,2e-6]))
reference = dict(source="synthetic", field_sqrt_W_per_m=[[0.01,0],[0,0]],
                 frequency_per_m=[0,0])
request = dict(task="interferogram", image=image, reference=reference,
               phase_rad=[0, pi/2, pi, 3*pi/2])
result = solve(request)["result"]
print([frame["active_W"] for frame in result["frames"]])
print(result["pixels"][0][0], result["diagnostics"]["coarsening"])
```

## Signal and reference

Supply a [scatterimage](scatterimage.md) request including detector geometry.
The scattered wave alone supplies the signal. Alternatively use image.task
`sampled` with source, wavelength_nm, optional background_n (default 1),
x_m, y_m, detector and field_sqrt_W_per_m[y][x][component][real,imaginary].
Use the same fixed image x,y axes and phase origin for both arms.
Optional image.analyzer is a unit Jones vector applied to both beams.
For supplied samples the caller must establish a common basis and phase.

Assume exp(−iωt), identical optical frequency and medium, perfectly stable
mutual coherence and complete overlap over the sampled image. The reference
is a plane wave R exp[i(2π f·r + φ)]. R is reference.field_sqrt_W_per_m
in √W/m at image zero and zero phase. Squared norm is normal power density
in W/m². frequency_per_m gives signed x,y spatial cycles per metre.
Use paraxial directions in both arms. reference_sine reports λvac |f|/n.
The input reference is already at the detector. Include beam splitter
phases and path difference in R or phase_rad, accounting for the common
lens phase suppressed by scatterimage. No path matching, transmission of
the illumination, temporal coherence loss, noise or photoelectric response
is inferred. The infinite reference has no finite whole-plane power.

## Pixel model and checks

Intersect each rectangular active pixel with the image window. Let S be
the bilinear interpolant of the complex signal, after any common analyzer.
For each covered part the program returns signal_W, reference_W and cross_W,
with cross_W a [real,imaginary] pair.

```text
C = ∫ Σ Sⱼ conj(Rⱼ) exp(−i2π f·r) dA
P(φ) = ∫ (|S|² + |R|²) dA + 2 Re[C exp(−iφ)]
C = (P(0) − P(π) + i(P(π/2) − P(3π/2))) / 4
```

The signal integral uses two Gauss points per dimension on each intersection.
The reference cross term integrates the two linear basis functions analytically
using sinc and its derivative. Both are exact for the interpolated model.
visibility is twice |C| divided by the phase-independent power, null for
zero power. peak_phase_rad is arg C, null at visibility ≤ visibility_floor
(default 1e−12). A small negative roundoff contribution removed from a
frame is recorded in roundoff_W. Pixel rows run along increasing y and
columns along x. Only the covered portion contributes to pixel_covered_W.
Incomplete pixel_W entries and incomplete active_W totals are null.
Check coverage, geometric fov_m2, active_m2 and covered_active_m2.
Pixels omit detector gaps. No extrapolation beyond the window is performed.

The [detector](detector.md) integral in intensity_interpolation_W uses
bilinear intensity interpolation of the signal only. It can differ from
the squared interpolated field. Angular refinement checks are forwarded
from scatterimage. Coarsening keeps every other image sample and both
endpoints. all_phase_l1_bound_W bounds the sum of absolute **differences
between the two sampled models** at any phase. Neither model certifies
physical convergence. reference_cycles_per_max_gap describes carrier
variation. The analytic reference integral resolves full fringes even
on a sparse grid, but cannot recover missing signal detail. The limit
is one million phase-pixel pairs, two million combined grid intervals
and twenty million axis comparisons.

Run `node tests/interferogram.cjs`. Synthetic checks include cancellation
of equal fields at π, orthogonal polarization, a whole fringe within one
pixel and a linear field giving C=−i/(2π) W. In the dipole example the
3×3 grid gives 2.40425 fW at zero phase and 0.08169 fW at π. Refining to
17×17 over the same 2 µm square gives 2.43060 and 0.08661 fW. The dark
phase is particularly sensitive to field interpolation.

## 中文说明

image 可直接使用含像元几何的 scatterimage 请求，仅取散射场。也可指定 task 为 sampled，
提供来源、真空波长、背景折射率（默认 1）、坐标轴、探测器和复场，顺序为
[y][x][偏振分量][实部、虚部]。两臂必须在同一介质、频率、像面坐标和相位基准下稳定
相干，假设在窗口内完全重合。可选 image.analyzer 为两臂共用的单位琼斯检偏向量。

采用 exp(−iωt)。参考平面波在原点、相移为零时的复振幅为 R，单位 √W/m，
模平方为法向功率密度 W/m²。frequency_per_m 为沿两轴的有符号空间频率（周期/米）。
两臂均须近轴。reference_sine 给出参考光方向正弦。参考光应为到达探测面的场，
须在 R 或 phase_rad 中计入分束器相位、光程差以及 scatterimage 省略的共同透镜相位。
未模拟光路匹配、透射照明、时间退相干、噪声或光电转换。无限平面波只在有限区域积分。

在每个有效像元与窗口的交集内，按上式对双线性复场积分。信号平方采用每轴两点高斯求积；
交叉项以 sinc 及导数精确积分参考条纹。cross_W 是复数，四步相移可按上式复算。
visibility 为两倍交叉项模除以相位无关功率，暗场时为空。可见度不超过 visibility_floor
（默认 1e−12）时峰值相位为空。roundoff_W 记录消除微小负舍入量的总瓦数。
pixel_covered_W 保留已覆盖部分。覆盖不全的 pixel_W 和总 active_W 为空。检查几何视场、
有效面积和已覆盖面积。未计像元间隙，不外推缺失场。

intensity_interpolation_W 来自只对信号强度做双线性插值的 detector，可能与先插值复场
再平方不同。保留原始角度收敛诊断与像面隔点粗化结果。all_phase_l1_bound_W 只限定
两个离散模型在任意相位下的逐像元绝对差之和。解析参考光积分无法恢复信号欠采样。
合成检验包含等强反相、正交偏振、整周期相消和线性场。示例 3×3 网格在 0 与 π 相位下
分别为 2.40425 和 0.08169 fW。同窗口加密到 17×17 后为 2.43060 和 0.08661 fW。
暗相位对复场插值更敏感。
