# Open TE aperture spectrum / TE 孔径连续角谱

```js
const radiation = require('./os_photonics/radiation.cjs');
const result = radiation({wavelength_nm:1000,n_core:1.6,n_clad:1.45,
  thickness_nm:800,exit_n:1,order:0,window_widths_nm:[6000,12000,24000]});
console.log(result.radiated_W_m,result.reactive_var_m);
```

This synthetic example gives 0.613275 W/m and −0.0006621 var/m.
Run `node tests/radiation.cjs` to reproduce independent spatial quadratures,
parity, angular normalization and window comparisons.

**The tangential electric field is prescribed.** The calculation predicts
outgoing flux in a homogeneous lossless half-space for that aperture.
It does not match the magnetic field across a facet or solve reflection.
The source enforcing this field can supply more or less power than the
guided reference. Do not interpret the result as a transmission fraction
or the power difference as absorption. See [facet](facet.md) for
self-consistent matching inside a finite box.

合成算例得到 0.613275 W/m 和 −0.0006621 var/m。上述测试可复算独立空间积分、
奇偶性、角谱归一化和窗口对照。

**切向电场是指定的边界条件。** 本计算求该孔径在均匀无损半空间中的出射通量，
没有在端面两侧匹配磁场，也没有求反射。维持给定电场的源可以提供高于或低于
参考导模的功率。结果不能直接作为透射率，差额也不能作为吸收。有限窗口内的
自洽匹配见 [facet](facet.md)。

## Conventions / 约定

Use the [symmetric TE mode](modes.md) of the requested order (default 0),
normalized to 1 W/m of invariant y width. At z = 0 prescribe Ey of this
mode over the entire x axis. Use exp(−iωt), outgoing +z, positive real
exit_n and vacuum wavelength in nm. With half-thickness a, t = x/a,
p = kx a and K = k₀a, normalize the scalar profile ψ by ∫|ψ|² dt = 1.
The complex transform F = ∫ ψ(t) exp(−ipt) dt / √(2π) obeys

    (p²+w²) F = (u²+w²) F_core

from the transverse Helmholtz equation. Here u,w are the guided mode's
transverse phase and decay parameters. F_core integrates only |t| ≤ 1.
This analytic transform accounts for both tails without an FFT window.

At b = K exit_n the longitudinal wavenumber changes from real to
imaginary. For peak phasors the complex axial flux E × H* / 2 weights
|F|² dp by conj(√(b²−p²))/(K n_eff). The positive imaginary root gives
negative reactive_var_m and zero real evanescent power. propagating_norm
and evanescent_norm are spectral squared norms without flux weighting.

指定[对称平板 TE 模式](modes.md)，默认基模，沿 y 每单位宽度参考功率
1 W/m。在 z = 0 整条 x 轴指定该模式的 Ey。采用 exp(−iωt)，沿 +z 出射，
外介质折射率为正实数，真空波长单位 nm。以半厚度 a 无量纲化横向坐标和波数，
按上式计算归一化傅里叶变换。u、w 为模式横向相位与衰减参数，F_core 仅对芯区
积分。解析变换保留两侧完整尾场。

p 的绝对值超过 b 后纵向波数变为正虚数。复坡印廷通量采用电场与共轭磁场的
叉积除以二，故倏逝部分的无功量为负，实功率为零。传播和倏逝部分的场范数不含
通量权重。

## Sampling and finite windows / 采样与有限窗口

angles_deg selects samples from −90° to +90° measured from +z toward +x.
For p = b sin θ, density_W_m_rad includes the Jacobian b cos θ.
normalized_per_rad divides by total radiated power. Returned angular
samples do not set integration resolution. The solver uses symmetric
midpoint quadrature with p = b sin θ and p = b cosh s on the two positive
branches. It returns the finer result at twice panels (default 512)
and absolute changes under doubling. Inspect parseval_error = 1 minus
the two spectral norms. Increase panels near cutoff and increase p_max
(default max(64,4b,4u)) to test the evanescent tail.

For |p| ≥ P = p_max > u, the unnormalized core integral has magnitude
at most 2/((1−u/P)|p|) by its two sinc terms. This gives |F| ≤ C/|p|³.
tail_bounds integrates this envelope squared over both omitted tails
with and without the reactive weight. It excludes quadrature error.

angles_deg 从 +z 朝 +x 计角。每弧度功率密度包含变量代换的雅可比因子，
normalized_per_rad 按总辐射功率归一化。输出角度点不控制积分精度。
程序分别对传播支和倏逝支使用正弦与双曲余弦变量代换，按中点积分，
返回 panels 加倍后的结果和两次之差。检查两部分范数之和与 1 的偏差。
截止附近增加积分点，并增大 p_max 检查尾场。依据芯区两个 sinc 项得到
傅里叶振幅上界 C/|p|³，对两侧遗漏尾部积分得到 tail_bounds，不包含求积误差。

Each optional window_widths_nm entry projects the clipped aperture
onto same-parity Dirichlet harmonics up to p_max. outside_norm measures
clipping, omitted_norm the remaining basis truncation. In the example
the absolute radiated flux differences at 6, 12 and 24 µm are 8.32e−5,
2.69e−5 and 8.89e−6 W/m. This trend need not be monotonic near grazing
channels. If the clipped field is nonzero at a wall, its jump can make
the boxed reactive integral cutoff dependent. tail_bounds applies to
the open continuum only.

每个可选窗口将裁切后的孔径投影到同奇偶性的零边界谐波，截止于 p_max。
outside_norm 表示窗口外范数，omitted_norm 为窗口内遗漏基函数对应的范数。
示例在 6、12、24 µm 窗口下辐射通量绝对偏差分别为 8.32e−5、2.69e−5、
8.89e−6 W/m，掠射通道附近不保证单调。边缘场不为零时，截断跳变可能导致
箱内无功量依赖频谱截止。尾部上界只适用于开放连续谱。
