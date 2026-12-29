# Asymmetric slab modes / 非对称平板导模

```js
const aslab = require('./os_photonics/aslab.cjs');
const guide = {wavelength_nm:1000,n_core:2,n_bottom:1.45,n_top:1,
               thickness_nm:500,x_nm:[-250,0,250]};
for (const polarization of ['TE','TM']) {
  const result = aslab({...guide,polarization});
  console.log(result.fundamental_cutoff_nm,result.modes.map(m => m.n_eff));
}
```

At these synthetic indices TE has two bound modes (1.874035, 1.504020)
and TM has one (1.817282). Their fundamental cutoff thicknesses are
75.2502 and 144.8717 nm respectively. Run `node tests/aslab.cjs` for
symmetric reduction, independent boundary propagation, flux integration,
cladding exchange and cutoff checks.

合成折射率算例有两个 TE 导模（有效折射率 1.874035、1.504020）和一个
TM 导模（1.817282），基模截止厚度分别为 75.2502、144.8717 nm。
运行上述测试可复核对称极限、独立界面传播、通量积分、包层互换及截止条件。

## Inputs and phase / 输入与相位

Use a real nonmagnetic lossless slab centered at x = 0. Supply full
thickness and vacuum wavelength in nm. The positive real n_core must
exceed both semi-infinite n_bottom (negative x) and n_top (positive x).
Fields are invariant in y with exp(iβz−iωt). x_nm is an optional array
of positions in nm. At an interface the sample uses the core limit.

As in [symmetric slab modes](modes.md), each mode carries 1 W/m per
unit y width. Peak complex entries are [real, imaginary]. For TE,
E_V_m, H_A_m and Hz_A_m denote Ey, Hx and Hz. For TM, E_V_m, H_A_m
and Ez_V_m denote Ex, Hy and Ez. All other components vanish. The
integrated fractions bottom_fraction, core_fraction and top_fraction
use forward Poynting flux. TM Ex can jump at the boundary. Integrate
on either side separately when checking power from samples.

采用无损非磁平板，芯层居中于 x = 0，输入全厚及真空波长，单位 nm。
负 x 半无限包层为 n_bottom，正 x 侧为 n_top。折射率均为正实数，
n_core 必须严格高于两侧包层。沿 y 不变，相位约定 exp(iβz−iωt)。
可选 x_nm 为采样坐标，界面处取芯侧极限。

与[对称模式](modes.md)相同，每个模式按 y 方向单位宽度 1 W/m 归一化。
峰值相量为 [实部,虚部]。TE 返回 Ey、Hx、Hz，TM 返回 Ex、Hy、Ez，
其他分量为零。三层功率比例按正向坡印廷通量积分。TM 的 Ex 在界面可跳变，
采样验算功率时应分段积分。

## Roots and cutoff / 本征根与截止

Let c denote n_core, s the larger cladding index, d the full thickness,
k the vacuum wavenumber and j either cladding. Parametrize the bound
range by n_eff² = s² + (c²−s²) sin² θ. Define

    h = k √(c² − n_eff²)
    αj = k √(n_eff² − nj²)
    φj = atan2(fj αj,h)
    fj = 1 (TE) or c²/nj² (TM)
    h d = order π + φbottom + φtop

The left side decreases and the right increases for 0 < θ < π/2.
Evaluate the phase equation at θ = 0 to obtain cutoff thickness at the
stated wavelength and fixed indices. Bound modes require strictly
greater thickness. If the fundamental is below cutoff, modes is empty.
next_cutoff_nm identifies the next order's threshold from the phase
count. A mode can be excluded if its index rounds to an endpoint.
Check warnings and residual_rad. These do not bound material uncertainty.

In the core take Ey (TE) or Hy (TM) proportional to cosine for even
orders and sine for odd orders with argument h x + (φtop−φbottom)/2.
This fixes sign continuously from the symmetric limit. Asymmetric
modes generally lack parity. Continue with the corresponding decaying
exponential on each side. The squared core shape integrates to
d/2 + (sin(2φbottom)+sin(2φtop))/(4h), and each tail contributes
cos²(φj)/(2αj). Multiply by n_eff/Z0 (TE) or Z0 n_eff/n² (TM) and
halve to convert the peak squared scalar field to axial power.
The solver excludes radiation, absorption, gain and leaky modes.

令 c 为芯层折射率，s 为较大包层折射率，d 为全厚，k 为真空波数。
令有效折射率平方为 s² + (c²−s²) sin² θ，则相位方程左侧随 θ 递减，
右侧递增。取 θ = 0 得当前波长及折射率下的截止厚度，导模要求厚度严格
超过该值。基模未达阈值时模式列表为空。next_cutoff_nm 按相位计数给出
下一阶阈值。有效折射率舍入至端点时可能排除该模式，应查看 warnings
和 residual_rad，两者均不包含材料不确定度。

芯区 TE 的 Ey 或 TM 的 Hy 取余弦（偶数阶）或正弦（奇数阶），自变量为
h x + (φtop−φbottom)/2。此约定从对称极限连续延伸，一般非对称模式没有
确定奇偶性。两侧按各自衰减常数接续指数尾场。按上式解析积分并乘对应
功率权重完成归一化。本模型不含辐射、吸收、增益或泄漏模。
