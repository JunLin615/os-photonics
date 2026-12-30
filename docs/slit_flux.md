# Coherent slit flux / 相干狭缝通量

After installing with NumPy run `python -I tests/slit_flux.py` and
`python benchmarks/escape_slit.py`. See the
[synthetic registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236712223).
The receiver integrates the signed normal Poynting flux on a plane in
air. No material screen, feedback from an aperture or detector physics
is included. This is a different geometry from the finite x coating strip.

In os_photonics.slit_flux, fields(u,v,s,p) uses one common u=kx/k₀
and arrays of v=ky/k₀ with positive kz. Time dependence is exp(−iωt).
s is along z cross k, p along s cross k (at normal incidence s=y).
Inputs are complex forward amplitudes at y=0 on the receiving plane,
normalized so a single plane wave carries |s|²+|p|² normal flux density.
The four output columns are Ex, Ey, Hx, Hy in scaled units absorbing
impedance and the time-average factor. Pass the array as amplitudes
to integrate with v, vacuum wavelength_nm, center_nm, width_nm and
positive quadrature order. Include quadrature weights in amplitudes.
For spectral density normalized by ∫(|s|²+|p|²)dv=1, multiply fields
by dv/√wavelength_nm on a uniform grid. Parseval then gives unit
all-y power per incident power per unit x. Local interference terms can
be signed. Check both angular and spatial quadrature.

The benchmark keeps x infinite with uniform D510 central thicknesses.
Each line has a Gaussian flux amplitude exp[−(π waist v/λ)²] normalized
on the propagating interval. Rotate polarization from the central ray by
the shortest arc. Cascade coherent s,p film and glass ports to the rear
air face at z=0 for output phases. The v dependence of the glass phase
includes transverse propagation through every return. No x clipping,
evanescent input or broad-band qualification is inferred.

At a centered 2000 nm window the two signal lines average 0.00652–0.07284
over nine geometries. None meets 0.70, although five pass the 0.08
pump electron share alone. Without y clipping five meet both conditions.
The largest absolute per-line power change under joint refinement is
below 3.6e−7. This is a numerical sensitivity check, not a rigorous bound.

固定 kx，以传播区内正向通量归一，计算背面空气侧电磁场的法向
通量，沿 y 在指定窗口积分。支持复振幅叠加，离散积分权重由调用方
计入。合成 D510 使用中心均匀膜，x 无限，保留玻璃内横向传播及相干
往返。三种厚度与三种腰宽中，2 µm 窗口信号全部未达标。无限宽有
五例同时达标。网格差不含严格截断界，不推断真实光阑效率或宽带性能。

## Multiple windows / 多窗口

Use windows with the same weighted amplitudes on a uniform ascending
grid. Pass dv, wavelength_nm and paired lists centers_nm and widths_nm.
A common shift of v cancels in each product. Zero padding to twice the
sample count gives linear correlations. Lag m contributes the factor
W sinc(m dv W/λ) exp(2πi m dv C/λ) for width W and center C, with
sinc(x)=sin(πx)/(πx). This integrates the discrete spectrum analytically.
It still repeats in y with period λ/dv. Refine before interpreting a
large width or offset as an isolated beam.

Run `python benchmarks/escape_windows.py` for the [window study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236748255).
The centered and shifted 2 µm windows agree with direct quadrature to
1e−10. All 108 grid comparisons change by less than 4.1e−7 per line.
For widths 2, 10, 30, 100, 300 and 1000 µm, respectively 0, 0, 1, 10,
10 and 10 of 18 cases meet both targets. At glass depth 500 µm, waist
5 µm and width 30 µm, moving the center by 5 µm lowers mean signal
from 0.72225 to 0.68305. Neither alignment exceeds the pump limit.
These sampled results do not establish a minimum or monotonicity.

等间隔角谱用零填充相关和解析积分复算多个窗口。离散谱沿 y 周期
重复，须检查加密。全宽 30 µm 时仅 1/18 同时达标，该例中心偏移
5 µm 后信号从 0.72225 降至 0.68305。后三档各 10/18 同时达标，
未证明单调性或连续区间保证。

## Continuous displacement / 连续偏移

Run `python benchmarks/escape_offset.py` for the
[registered common-center test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236775266).
Use correlations to separate the folded weights from window placement.
For fixed width, offset_model returns a function of center and a bound
on the absolute second derivative. Each sinusoid contributes at most
its amplitude times its squared angular frequency. For a cell of length
h, subtract h²/8 times the resulting bound from the smaller endpoint
margin. Apply the same center to all lines before evaluating margins.
Nonnegative powers and a positive signal permit cross multiplication
of the share limit. Search outward from zero on both sides, subdividing
uncertain cells without assuming monotonicity.

For the 500 µm glass and 5 µm waist, both grids give the following
symmetric offset radii. Direct 64-node spatial quadrature confirms all
four below-limit probes to within 1e−10 per line.

| Width (µm) | Covered radius (nm) | Failing center (nm) | Mean signal there |
|---|---|---|---|
|28|1645.5078125|−1646.1181640625|0.69999785|
|30|3767.08984375|−3767.7001953125|0.69999912|
|32|5000|untested beyond| |

These interpolation bounds concern discrete angular sums only and omit
roundoff. No claim applies to continuous angular discretization error.

各色共用中心，以二阶导数界控制偏移插值余项。对 30 µm 窗口，
两档网格均覆盖 ±3767.08984375 nm，直接积分在 −3767.7001953125 nm
低于信号门槛。32 µm 留出覆盖整个 ±5 µm 区间。未计浮点舍入和
角谱离散误差。

## Omitted angular tails / 截断角谱尾项

Use `os_photonics.angular_cutoff.bound` with wavelength_nm, waist_nm,
width_nm, u=kx/k₀ and sigma=m. Retain |v| ≤ m/(k₀ waist) within
|v| < h = √(1−u²). Keep the original propagating normalization.
Assume a passive transmission acting separately at each direction.

The Gaussian incident flux outside the cutoff c is at most
P = erfc(m/√2)/erf(h k₀ waist/√2), or zero for c ≥ h.
For either tangential field, Cauchy–Schwarz bounds the omitted amplitude
times √λ by M = √(2P acos(c/h)). This uses the integral of
1/√(h²−v²) on the two omitted intervals. A retained field has the
corresponding bound √π. Expanding the Poynting product therefore
bounds the absolute error by W M (2√π + M)/λ at any window center.
Dropping the cross terms could badly understate this error.

Run `python benchmarks/escape_cutoff.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236890991).
At W=32 µm and m=4,6,8,10 the bounds reach 1e−5 on 3,3,5,9 of nine
line/waist pairs. The 500 nm waist already includes every propagating
wave at m=4. At m=8 the sampled change is below 2.5e−9 despite four
inconclusive bounds. At m=10 the largest bound is below 1.47e−9.
These continuous tail estimates exclude quadrature and rounding errors.

高斯谱按原全传播区通量归一，截断后不再分配尾功率。利用逐方向无源
假定与柯西不等式保留干涉项。32 µm 窗口在十倍谱标准差下九组截断
误差界均小于 1.47e−9。八倍时数值变化虽小，仍有四组界未达标。
未包含保留角域积分误差或浮点舍入。

## Retained angular interval / 保留角域

Run `python benchmarks/escape_disks.py` with python-flint 0.9.0 and
`python benchmarks/escape_gauss.py` with NumPy. See the
[registration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236925626)
and the [common denominator](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236939706)
follow-up. Only 500 µm glass, 5 µm waist, m=10 and the three specified
input lines apply. Windows up to 32 µm wide and centers up to 5 µm
from the axis have |y| ≤ 21 µm.

On each angular panel extend v to a disk of three times its half-width.
Complex balls covering the disk test square roots on the right half
plane and denominators away from zero. The two signs use reflected
disks with identical magnitude estimates. For the glass variant,
write t=T/D and reverse=R/D before entering glass. With entry and exit
reflections r and b and one-way delay p, the final denominator has
modulus at least |D−rR|−|b(R−rD)| |p|². Evaluate |p| from the imaginary
part of the longitudinal wave number. Only magnitudes enter the field
bounds. This avoids enclosing rapidly changing real phase by a rectangle.

For either vector field scaled by √λ, let M bound the angular integrand
norm including the spatial phase throughout the disk. The Taylor tail
after degree 31 is at most M 3⁻³²/(1−1/3) on the panel. Integrating
this and bounding the positive 16-node Gauss sum costs twice that
amount times the panel width. Sum before applying the same flux product
bound as for omitted tails. The ideal retained integral has scaled norm
at most √π by passivity. The two angular error bounds add.

Both the recursive and common denominator methods resolve only 1/9.
The glass variant resolves 7/9, with retained angular errors below
2e−13. At 1024 panels 650 and 800 nm remain unresolved. Both finer
grids resolve all three colors. Direct 64-node spatial integration
compared with the midpoint spectrum and correlation integral agrees
to 3.5e−14 across 54 samples. This numerical comparison covers neither
all window positions nor implementation rounding. The analytic remainder
concerns ideal angular quadrature, excluding floating-point evaluation
and spatial quadrature.

用复邻域排除平方根支路及分母零点。玻璃传播相位分离后，按折射波
纵向波数的虚部估计模长。1024 分段两色未决，2048、4096 分段均
三色达标。两种原递推各 1/9 给出上界。保留角域解析余项与截尾项
可相加，均不包括实际浮点实现及空间积分误差。独立数值复核 54/54。

## Spatial integration / 空间求积

Run `python benchmarks/escape_spatial.py` for the
[spatial extension](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8236976173)
with 2048 angular panels as above. Let c be the angular cutoff,
w_min=√(1−u²−c²), and N² the incident Gaussian flux integral before
normalization. For either tangential field the sum of coefficient norms
is at most B=2c/(N√(λ w_min)). This follows from the positive angular
weights summing to 2c, incident amplitude at most 1/N, and passivity.
In the flux product the phase variation from a spatial segment midpoint
is at most z=k₀ c W/J for J equal segments. The real-axis Taylor
remainder for each exponential after degree 2n−1 gives a composite
n-node Gauss error at most 2W B² z^(2n)/(2n)!.

At 28, 30 and 32 µm, both tested centers and all three wavelengths,
four segments with 48 nodes give a spatial bound below 2.09e−32.
Adding the earlier two angular bounds still gives less than 1e−5.
Two segments with 48 nodes resolve only 12/18, one with 64 resolves
none. Yet the single 64-node and four 48-node numerical outputs differ
by less than 1.1e−15. These bounds exclude rounding of nodes, weights,
field evaluation and accumulation. They do not apply to midpoint sums.

有限角谱的各平面波对沿空间方向为指数项，按实轴泰勒余项和高斯
求积正权控制积分误差。四段各 48 点，18 项均有足够小的空间界。
单段 64 点即使数值相符，当前界仍全部未决。三项合计不含实际浮点
舍入，也不适用于中点求积。

## Joint angular and position limits / 联合角谱与偏移

Run `python benchmarks/escape_continuous.py` for
[the joint test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237068591).
Keep the same 2048 angular panels with 16 nodes, 500 µm glass, 5 µm
waist and ten-sigma cutoff. On [−R,R] with R=21000 nm, interpolate
the flux density at n Chebyshev roots. Its nth derivative has magnitude
at most B² (2 k₀ c)ⁿ by the same coefficient bound as above. The monic
node polynomial has maximum 2(R/2)ⁿ, giving an integrated error at most
2W B² (R k₀ c)ⁿ/n! at any allowed center. Add the angular tail and
retained integration errors. Integrate the polynomial exactly in the
Chebyshev basis, then subtract endpoint values. The curvature of this
approximate window function is bounded by twice the maximum absolute
density derivative, using |T′ⱼ| ≤ j² on the unit interval.

The two-center comparisons with four-segment direct quadrature all
differ by less than 6e−16. With 128 roots the 28 and 30 µm failure
locations remain unresolved at 1 nm resolution. With 192 roots the
28 µm symmetric tolerance lies between 1645.5078125 and 1645.81298828125 nm.
The 30 µm tolerance lies between 3767.39501953125 and 3767.7001953125 nm.
In both cases a negative offset at the upper radius violates the signal
limit even including the analytic errors. Both orders cover the whole
±5000 nm range at width 32 µm. All statements exclude implementation
roundoff, including polynomial construction and coefficient evaluation.

以切比雪夫根插值法向通量，对每个子窗使用统一的空间积分余项，叠加
连续角谱截尾和保留区间积分误差。128 点时两项边界仍未决。192 点时
30 µm 窗首失效半径夹在 3767.3950 至 3767.7002 nm，32 µm 窗覆盖
±5 µm。未包浮点舍入，不代表真实孔或有限 x 条带。

## Finite rectangular receiver / 有限矩形接收面

For a finite coherent angular sum call `os_photonics.slit_flux.rectangles`
with positive wavelength_nm, direction cosine spacings du and dv, and
amplitudes shaped (Nu,Nv,4) ordered as in fields. Include integration
weights in amplitudes and zero any unused entries. The absolute angular
origin cancels in the flux. Supply one (x,y) center in centers_nm, one
(width,height) in sizes_nm and one counterclockwise angle in angles_rad
per rectangle. The width axis is (cos θ,sin θ). The signed normal flux
uses area in nm². For example, amplitudes in √W/nm yield watts.
A doubled FFT grid gives linear lags. Each lag is multiplied by the
center phase and the two sinc integrals along the rectangle axes.
The finite sum is periodic. Zero padding does not remove replicas due
to coarse angular sampling.

Run `python -I tests/rect_flux.py` for direct field quadrature, period
power and a one-row slit limit. Run `python benchmarks/escape_rect.py`
for the [D510 challenge](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237913031).
At the front plane use a 5 µm parameter w, an amplitude Gaussian
exp(−(πw/λ)²[(u−sin θ)²+v²]) cut at ±4λ/(πw) per axis and normalized
to unit incident power. Transport the central electric vector by
shortest rotation. The uniform coating and coherent glass are infinite.
Only the rear receiver is bounded, centered at (265,0) µm. The
384×96 to 768×192 changes across the three line powers and both
metrics range from 7.38e−5 to 3.20e−4 in maximum norm. All 18 are
unresolved at 1e−5. Retain the separate broadband specification.

按 u、v 网格给出含权重的四分量场，返回绕指定中心逆时针旋转的
矩形内有符号法向通量。双轴补零只分离线性相关，不消除角谱采样
导致的周期副本。合成 D510 在三种玻璃厚度、100 和 160 µm 宽、
32 µm 高、0/5/15 度下全部未决。此处光束和接收面均为二维，膜面
仍无限均匀。三色附加条件不能代替宽带要求。

Run `python benchmarks/escape_rect_grid.py` for the
[axis comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237937750).
At 500 µm glass, doubling just the u count changes the five outputs
by 7.42e−5 to 1.21e−4 in maximum norm across the six windows. Doubling
just v changes them by less than 9.41e−7. Keeping 192 v nodes and
requiring pairwise agreement of 768, 1152 and 1664 u nodes leaves
all 18 cases unresolved. Maximum differences range from 3.89e−5
to 1.66e−4. The last two grids alone differ by less than 6.17e−6
per line. This is insufficient under the three-grid rule.

500 µm 玻璃分轴加密显示主要变化在入射面方向。更细两网格的逐色
差已小于阈值，保留预定三网格两两比较后 18 项仍均未决。尚需用
独立角谱离散或分程计算排查相干返回的采样混叠。

### Direct spatial check / 独立空间核对

`os_photonics.chord_flux.integrate` takes a single center_nm, size_nm,
angle_rad, u and v direction cosine vectors, wavelength_nm and weighted
amplitudes in the same convention as rectangles. The product grid may
be nonuniform but all pairs must propagate. Split at the four corner
abscissas, project the fields first along x, then along each vertical
chord. Integrate the real flux by composite Gauss with the supplied
order per panel and maximum panel_nm. Check the area independently.
Convergence depends on directional bandwidth. This is a numerical rule.

Run `python -I tests/chord_flux.py` for six angles against explicit
nonuniform pairs and `python benchmarks/escape_chords.py` for the
[finite spectrum check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238004354).
At 500 µm glass, with the same 768×192 amplitudes, 16 nodes per
panel and panels up to 4 µm, all 18 line-window combinations agree
within 1.20e−13. This isolates receiver integration only.

按旋转矩形顶点横坐标分段，用竖弦直接积分矢量场，允许非等间距
直积角谱。500 µm 玻璃、同一有限角谱下逐色逐窗均符合 1e−8 核对要求。
两种方法共用入射场与膜系计算，不能消除原三网格未决。

Run `python benchmarks/escape_rect_gauss.py` for the
[nonuniform angle comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8238056214).
Keep 192 transverse midpoint nodes at 500 µm glass. Compare 96, 128,
160 panels of 16 Gauss nodes along u using chords with the 1664-node
midpoint FFT. Renormalize each input using its own angular weights.
All six windows remain unresolved. The largest pairwise differences
per window span 2.55e−5 to 3.02e−5. The 160-panel 160×32 µm window
has signal 0.70527 at zero rotation and 0.66679 at 15 degrees.
Those samples alone do not classify the design.

入射面方向另用三档非均匀高斯节点与竖弦积分，横向仍为 192 个
中点。与 1664 个中点的 FFT 一起比较，六窗最大差均过大。即使
最细样本在旋转前后跨越信号阈值，也保留未决。
