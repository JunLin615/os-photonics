# Gaussian alignment tolerance / 高斯束耦合容差

```js
const fibertol=require('./os_photonics/fibertol.cjs');
const input={wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  waist_nm:5000,offset_nm:[500,0],tilt_xy:[0.01,0],defocus_nm:10000,relative_loss:0.01};
const r=fibertol(input);
console.log([r.power_fraction,r.aligned_fraction,r.tolerances,r.diagnostics]);
```

Synthetic LP01 example. The aligned power fraction is 0.992965 and the
combined perturbed fraction is 0.959430. Near alignment, 1% relative loss
corresponds to approximately 491 nm displacement, 0.0101 transverse direction
cosine, or 9.22 μm axial displacement, one at a time. Check direct_relative_loss
for the independently integrated loss at each quadratic estimate.

合成 LP01 示例的对准耦合功率占比约 0.992965，同时施加三项扰动后约 0.959430。
对准点附近，单独施加约 491 nm 横移、0.0101 横向方向余弦或 9.22 μm 焦偏，
相对损失约 1%。每个二次估计均另用积分给出 direct_relative_loss。

## Geometry / 几何

Use [fiber](fiber.md) parameters for a fixed LP01 receiver centered on
the +z axis. For a normalized Gaussian receiving mode instead set
receiver to gaussian and supply receiver_waist_nm. Both waists are 1/e
**field** radii. The incident medium n defaults to 1. Peak power waves
are co-polarized, with exp(−iωt) and unit power over the complete plane.
No interface reflection, polarization conversion or finite stop is modeled.

The incident waist center is b = offset_nm in its original plane.
The transverse incident direction cosines t = tilt_xy are about the bench
origin. Positive z = defocus_nm places the facet downstream of the waist.
For k = 2πn/λ₀, w = waist_nm, zR = kw²/2 and u = z/zR, the field at
transverse position x is

    sqrt(2/π) / [w (1+iu)] × exp[−|x−b−zt|² / (w² (1+iu))]
      × exp[ik(t·x−z|t|²/2)].

The carrier exp(ikz) is omitted. This paraxial solution includes curvature,
Gouy phase and beam walkoff. Require 2/(kw) ≤ 0.25 and |t| ≤ 0.2.
A shift of the receiving fiber in [fiberlaunch](fiberlaunch.md) has the
opposite relative sign. For nonparaxial input inspect [vectorlaunch](vectorlaunch.md).

接收光纤固定于 +z 轴。默认 LP01，另可用归一化高斯接收场。两种束腰均为
场振幅 1/e 半径，入射介质 n 默认 1。采用同偏振、负时间指数、整平面单位
功率归一，不含端面反射、偏振转换或有限光阑。b 表示入射束腰中心，t 为以
坐标原点为相位基准的入射横向方向余弦。z 为正表示接收端在束腰下游。
上式省略公共载波，包含波前曲率、古伊相位和倾斜走离。接收光纤位移与入射束
位移的相对符号相反。近轴条件以外应核查矢量模型。

## Local sensitivity / 局部灵敏度

Take moments μ = ⟨ρ⟩ and ν = ⟨ρ²⟩ of ρ = |x|²/w² using the normalized
product of the aligned real launch and receiver amplitudes. Expanding
the overlap power about alignment gives the quadratic relative loss

    2(1−μ)|b|²/w² + μ(kw)²|t|²/2 + (1−2μ+ν−μ²)u².

Solve each term alone for relative_loss (default 0.01, maximum 0.1).
These local estimates are not guaranteed acceptance limits. Outside
positive curvature, angular or check-window support no estimate is
reported. Use the combined integral for coupled perturbations.

按对准时实振幅乘积归一后取无量纲半径平方的一、二阶矩。将功率重叠在
对准点展开，得到以上二次相对损失。每次只解一项，目标损失默认 0.01，
最大 0.1。曲率不为正、角度超限或复核窗口不足时不报告该项容差。估计值
不能作为保证界，同时扰动应看完整复场积分。

## Error checks / 误差检查

Split radial Simpson integration at the core radius with logarithmic
outer sampling and periodic azimuthal quadrature. radial_panels defaults
to 256 per region (32–2048), azimuths to 64 (16–512), both divisible by
four. The integration disk covers the shifted beam center plus six expanded
radii. Outside radius R the overlap magnitude is at most
exp[−((R−|b+zt|)/W)²] by Gaussian tail power and Cauchy–Schwarz,
where W = w sqrt(1+u²). This bound excludes mesh and model errors.
A broad receiver can have substantial power outside the disk even if
the overlap tail is negligible. Do not renormalize the window.

Power checks, jointly halved quadrature, and the LP01 radial reference
are compared with quadrature_tolerance (default 10⁻⁵). Failure returns
unresolved. Refine independently to test aliasing. Run
`node tests/fibertol.cjs` for matched Gaussian analytic limits, Cartesian
fiberlaunch comparison including complex phase, and undersampling rejection.

芯区和外区分别径向积分，外区对数取点，方位周期求积。窗口包含偏移后束心
外六个扩展半径。窗外振幅界来自高斯尾功率与柯西不等式，不含积分或模型误差。
接收模很宽时窗外接收功率可较大，不应局部重归一。默认用 10⁻⁵ 核验功率、
降采样差异及 LP01 径向对照，失败返回未解析。仍应独立加密排查混叠。
测试含匹配高斯解析极限、笛卡尔复相位对照和欠采样拒绝。
