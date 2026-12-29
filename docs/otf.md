# Incoherent optical transfer · 非相干成像光学传递函数

Run `node tests/otf.cjs` in a checkout. This synthetic 1 mm square
pupil gives MTF 1, 0.5 and 0 at 0, 10 and 20 cycles/mm along x.
在仓库根目录运行上述测试。下例合成方孔边长 1 mm，沿 x 的空间频率
为 0、10、20 周期/mm 时，MTF 依次为 1、0.5、0。

```js
const otf = require('./os_photonics/otf.cjs');
const result = otf({
  source:'synthetic',
  pupil:{field:[[[1,0]]],dx_m:0.001,dy_m:0.001,
         wavelength_nm:500,focal_length_m:0.1},
  frequencies_per_m:[[0,0],[10000,0],[20000,0]]
});
console.log(result.samples);
```

## Sign and scale

Assume linear shift-invariant incoherent imaging with a scalar intensity
point spread function I in the focal plane. For image-plane frequencies
[fx,fy] in **cycles per metre** multiply cycles/mm by 1000. Use

    OTF(f) = ∫ I(X) exp(−2πi f·X) d²X / ∫ I(X) d²X.

Each sample returns the complex otf [real,imaginary], its modulus mtf
and phase_rad in [−π,π]. Phase is null for mtf at or below phase_floor
(default 10⁻¹²). No unwrapping or recentering occurs. A translation d
of the PSF multiplies the OTF by exp(−2πi f·d). Do not infer coherent
field transfer or object-space resolution without the appropriate model.

## Exact rectangular overlap

Supply a finite, rectangular pupil grid. field[row][column] is a
constant complex amplitude [real,imaginary] over a cell of width dx_m and
height dy_m, zero outside the array. Increases in column and row follow
+x and +y. Use zero-valued cells for obscurations. For OPD in metres
include exp(2πi OPD/λ₀), with λ₀ the vacuum wavelength converted to
metres. The paraxial focal length is f₀ in metres and n is the positive
medium index (default 1). Let L = λ₀ f₀/n.

    OTF(f) = ∫ P(x) conj(P(x+L f)) d²x / ∫ |P(x)|² d²x.

At fractional cell displacements the four neighboring integer-lag
correlations are weighted by exact rectangular overlap areas. No periodic
replicas enter. For a clear rectangle with side lengths Dₓ,Dᵧ, the MTF
is the product of max(0, 1−|fᵢ|L/Dᵢ) on each axis. support_bound_per_m
uses the outer array extent and may overestimate actual support.
pupil_intensity_integral_m2 integrates squared dimensionless amplitude.
Accuracy for a continuous pupil still requires resolving phase and edges.

## Sampled PSF

Replace pupil with psf set to the result of [psf](psf.md), or supply
x_m, y_m and nonnegative psf_per_m2 inside psf. Use strictly increasing
coordinates with at least two samples per axis. Keep rows along +y and
columns along +x. Trapezoidal integration supports uneven spacings.
The DC denominator is the measured window integral. Inspect window_integral
before interpreting the normalized result. Missing tails can bias all
frequencies even though the zero-frequency transfer equals one.

edge_weight_fraction measures the contribution of the outermost rows
and columns. inverse_extent_per_m gives the inverse window spans. The
step limits are 1/(2 × largest spacing) on each axis. Frequencies beyond
either limit are flagged, still evaluated and potentially aliased.
For uneven sampling this is a warning heuristic. Input pupil status
and undersampling diagnostics from psf are preserved when supplied. Expand
the window, reduce spacing and refine the input pupil independently.
For a shifted rectangular-pupil sinc² profile in the test, extending
the half-window from 8 to 96 first-null distances reduces absolute MTF
error at half cutoff from 0.00639 to 0.000528. No measured data are used.

## 坐标、归一化与采样

假设线性平移不变的标量非相干成像。输入频率 [fx,fy] 位于像面，单位
为周期/米。周期/mm 数值须乘 1000。按上式用负指数作傅里叶变换，以
零频积分归一化。otf 为复数实虚部，mtf 为其模，phase_rad 为主值弧度。
MTF 不超过 phase_floor 时相位为空。默认阈值 10⁻¹²。不自动展开相位
或移动中心。像点平移 d 会叠加 −2π f·d 的相位。

矩形瞳模式下，行沿 +y，列沿 +x，每个单元内复振幅为常数，间距单位
为米，网格外及遮挡处场为零。光程差相位按真空波长计算。以介质波长
乘焦距得到 L，按位移 L f 计算有限瞳自相关。非整数位移采用四个相邻
整数位移的实际矩形重叠面积，单元模型内精确。支持范围按网格外形估计，
实际可能更小。连续瞳面需另行加密以分辨相位和边缘。

另一种输入将 psf 设为焦平面 PSF 计算结果，或给出其 x_m、y_m 和
psf_per_m2。每轴至少两个递增坐标。二维梯形积分可处理非等距坐标。
有限窗口内的零频积分用作分母，即使遗漏尾部，归一化零频仍为 1。
请检查窗口积分、最外圈积分占比、窗口跨度倒数和输入欠采样标记。
超过任一轴最大间距对应的半采样频率时标记警告，不截断结果。非等距
采样时该指标仅作提示。请分别扩窗、缩小步长和加密瞳面，保留来源及
加密结果。本例无实测数据。
