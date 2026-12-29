# Finite-wavelength TM strip limit / 有限波长贴面条纹对照

```js
const run = require("./os_photonics/striplimit.cjs")
const sample = {"task":"striplimit","wavelength_nm":532,"substrate_n":1.5,"thickness_nm":60,"width_nm":180,"depth_cells":3,"tm_cell":"square"}
const r = run(sample)
console.log(r.status,r.plane.slope,r.strip.slope,r.width_bias,r.grid.mesh_bias)
```

The observable is the complex **derivative of center Ex at zero relative
permittivity contrast** χ = (n_strip/background_n)² − 1. Keep vacuum
wavelength, width and thickness in nm fixed. Normal incidence along +z, unit
x-polarized incident electric amplitude referenced at z=0, exp(−iωt). The
homogeneous rectangle extends from −thickness_nm to 0 and touches a transparent
half-space at z=0. Infinite along y. This benchmark includes diffraction and
retardation to first order in χ. Multiple scattering in the strip enters
higher orders. It cannot establish a finite-contrast absorption error.

观测量为条纹中心复场 Ex 对相对介电率反差 χ 在零点的导数。固定真空波长、宽度和厚度
（nm）。沿 +z 正入射，x 偏振入射电场在 z=0 取单位幅度，时间因子 exp(−iωt)。
矩形底面接触透明半空间，沿 y 无限。该算例在反差一阶保留衍射和传播相位。条纹内部多次
散射属于更高阶，不能由本例推断有限反差下的吸收误差。

## Three independent quantities / 三个对照量

1. plane evaluates the infinite film with [film](film.md). Propagate both
   internal traveling waves to the center and include the incident phase
   at the film entrance. spectral_slope independently takes the q=0 limit
   in the integral below.
2. strip is the continuous finite rectangle derivative, integrating the
   unperturbed incident plus reflected field over the physical material.
   No grid self-term or dipole polarizability enters this calculation.
3. Optional grid uses [substrate2d](substrate2d.md) with gap_nm=0 and
   tm_cell equal to point (default), image or square. For both numerical
   derivatives use symmetric ±contrast_step (default 10⁻⁴), then half
   the step. Retain the finer slope.

plane 用膜系正反行波传播到中心，补回入射面的参考相位。另用下述积分的 q=0 极限核对。
strip 是有限矩形连续解的反差导数，在真实材料范围内积分背景场。可选 grid 调用
substrate2d，支持三种 TM 离散规则。膜系和网格斜率采用对称差分，反差步长默认 10⁻⁴，
再减半，输出细步长结果。

```
width_bias = strip.slope − plane.slope
grid.mesh_bias = grid.slope − strip.slope
grid.total_bias = grid.slope − plane.slope
```

Sum signed complex biases before taking the norm. Width bias is the physical
edge effect. Changing pitch cannot remove it.

两种偏差按复数相加再取模。有限宽度引起的边缘效应不能靠加密网格消除。

## Continuous formula / 连续解公式

Let a,b be half width and half thickness multiplied by the host wavenumber.
For m = substrate_n/background_n, q = kx/k, w = √(1−q²), v = √(m²−q²)
with nonnegative imaginary parts, write

```
r = (m−1)/(m+1), rp = (m²w−v)/(m²w+v)
E = exp(−ib) − r exp(ib)
L(p,d) = ∫₀ᵈ exp(ipt) dt
F = E [L(w−1,b) + L(w+1,b)]
B = exp(iwb) [L(w−1,2b) − r L(w+1,2b)]
H(q) = iw [F − rp B]
strip.slope = ∫₀^∞ H(q) sin(qa)/(πq) dq
plane.spectral_slope = H(0)/2
```

F and B integrate the direct and reflected x components of the TM dyadic
over depth. The lateral integral gives the sine factor. Subtract
−2E q²/(1+q²), restore its analytic transform −E exp(−a), then integrate
the remaining spectrum, which decays as q⁻⁴ before the sine factor. Split
at both light lines. Double the tail endpoint in Im(v) and refine integration
panels together. The Gauss helper is shared with substrate2d. The integrand,
source integration and tail subtraction are independent. For a matched
substrate the test additionally uses the real-space Hankel kernel, integrating
the second x derivative by parts onto the two vertical edges.

a、b 为条纹半宽、半厚乘背景波数。F 与 B 分别为直达、反射 TM 并矢的 x 分量沿深度的
积分。横向积分产生正弦因子。扣除高频渐近项后将其解析变换加回，在两个传播界限处分段，
同时增加尾端截止及积分面板。高斯节点函数与 substrate2d 共用，被积式、源积分与尾项处理
独立。背景匹配时另用实空间汉克尔核，并将横向二阶导数分部积分至两条竖边。

## Numerical scope / 数值范围

Use 1 ≤ m ≤ 4, 0.05 ≤ a ≤ 40, 0.05 ≤ b ≤ 3 and contrast_step from 10⁻⁶
to 10⁻². For grid comparisons specify odd depth_cells giving an odd integer
width in pitches and ≤128 cells, subject to substrate2d's domain limits.
Omit depth_cells for wide strips. consistency combines derivative step
changes, spectral film disagreement, strip quadrature change and twice
the largest substrate field refinement change divided by contrast_step.
Above atol (default 10⁻⁵) or if a substrate solve fails its convergence
check, status is unresolved. This diagnostic tests numerical consistency.
It excludes physical width and grid biases and gives no certified bound.

网格比较要求厚度和宽度均为奇数格，最多 128 格，并遵守 substrate2d 的尺寸限制。
宽条纹可省略 depth_cells。consistency 取差分步长变化、无限宽两解差、条纹积分变化、
网格场加密变化相对最小差分步长的最大值。超过 atol（默认 10⁻⁵）或任一网格求解未通过
检查即标记 unresolved。该检查不含宽度与网格物理偏差，也不保证误差上界。

Run `node tests/striplimit.cjs`. Synthetic sample above at 532 nm, 60 nm
thickness and 180 nm width gives plane slope 0.109549 + 0.219923i and
strip slope 0.051659 + 0.146450i. The width error is 0.093539. Increasing
the width to 6480 nm gives 0.001980. Edge effects may oscillate.

上例为合成数据。宽度由 180 nm 增至 6480 nm，宽度偏差的模由 0.093539 降至
0.001980，边缘效应可能振荡。下表为 180 nm 宽时的网格偏差模。

| tm_cell | pitch 60 nm | pitch 20 nm |
|---|---|---|
| point | 0.032617 | 0.001558 |
| image | 0.028869 | 0.001552 |
| square | 0.010259 | 0.001038 |
