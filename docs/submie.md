# Sphere above a substrate at normal incidence / 正入射下基底上方的球体

```js
const solve = require("./os_photonics/submie.cjs")
const sample = {"task":"submie","wavelength_nm":532,"radius_nm":60,"n":[1.5,0.02],"height_nm":90,"substrate_n":1.5}
const r = solve(sample)
console.log(r.status,r.feedback_change,r.beyond_electric_dipole)
```

Synthetic microscopy reference for one passive, isotropic nonmagnetic
sphere in a homogeneous transparent host above a planar transparent
dielectric. The sphere center is (0,0,height_nm) with height h strictly
larger than radius R. Vacuum wavelength and lengths in nm, positive
absolute n or [n,κ], background_n defaults to 1. Plane wave of unit
electric amplitude at the center before reflection, exp(−iωt), travels
along −z toward z=0 as for [interfacebody](interfacebody.md). Normal
incidence only. By symmetry integrated powers are independent of transverse
linear polarization. Cross sections in nm² refer to incident irradiance.
Multiply by irradiance in W/m² and 10⁻¹⁸ for W.

显微镜合成对照，单个被动、各向同性、非磁球位于透明介质中，下方为透明介质半空间。
球心 (0,0,h)，高度严格大于半径。真空波长和长度用 nm。球体用正折射率或 [n,κ]，
上方折射率默认 1。时间因子 exp(−iωt)，入射沿 −z 指向 z=0，球心处反射前场幅度为 1。
仅支持正入射，积分功率与横向线偏振方向无关。截面乘入射辐照度 W/m² 和 10⁻¹⁸ 得 W。

## Angular spectrum / 角谱

Let k denote host wavenumber, d=kh, m the substrate/host index ratio,
q the transverse wavenumber divided by k. Use outgoing w=√(1−q²),
v=√(m²−q²) and angles relative to the downward axis. Each l from 1 to L
has electric then magnetic channels. Use [Mie coefficients](mie.md)
t_i = a_l or b_l, loss_i = Re(t_i)−|t_i|² evaluated via the internal
Wronskian, parity σ_i=(−1)^(l−1) for electric and (−1)^l for magnetic,
and c_l=(2l+1)/(l(l+1)). Angular pairs (s_i,p_i) are (π_l,τ_l) for electric
and (τ_l,π_l) for magnetic. Continue the polynomials to complex w.
For unknown regular excitation f_i define

```
S(w) = Σ_i c_l t_i f_i s_i(w)       P(w) = Σ_i c_l t_i f_i p_i(w)
rs = (w−v)/(w+v)                     rp = (m²w−v)/(m²w+v)
D_i = 1 + σ_i (1−m)/(1+m) exp(2id)
f_i = D_i − σ_i/[l(l+1)] ∫ exp(2idw) [rs s_i(w) S(w) − rp p_i(w) P(w)] dw
```

The contour runs from i∞ to zero to one. Reflect each outgoing plane
wave and project back to regular spherical harmonics. Angular parity at
−w gives opposite signs for s,p. There is no complex conjugation in
this projection. Scale the unknowns by (kR)^l/(2l+1)!! for elimination.
The twice-evanescent tail stops at 2d(Im w−√(m²−1))=6L+48.
Eight Gauss nodes per panel come from voxeliter. Its discrete dipole
operator is not used.

k 表示上方波数，d=kh，m 为下方与上方的折射率之比。q 为横向波数除以 k，
w、v 取出射根。每阶依次取电与磁两通道，角函数按向下法线计算。把出射平面波
经菲涅耳反射投影回球心的正则波。路径 i∞→0→1，投影不取复共轭。正反向角函数
的奇偶性给出上式符号。以 (kR)^l/(2l+1)!! 缩放未知量再消元。复用 voxeliter
高斯节点和 mie 球体系数，未用体素离散球面。

For upper radiation integrate |S(−w)+rs exp(2idw) S(w)|² and its p
counterpart with π dw/k² over 0<w<1. For lower radiation integrate
the transmitted intensities |ts S|²+|tp P|² with
π v exp(−2d Im w) |dw|/(k² |w|), ts=2w/(w+v) and tp=2mw/(m²w+v).
ordinary_nm2 covers q<1 and supercritical_nm2 covers 1<q<m.
Powers exclude incident and specular beams. Modal loss and work use
2π(2l+1)/k² times loss_i |f_i|² and Re(D_i* t_i f_i), respectively.

上方直接和反射散射场相干叠加，下方分普通与超临界透射。功率不含入射或镜面背景。
逐阶吸收数组按电一、磁一、电二、磁二等顺序排列。做功与吸收加总散射独立比较。

## Comparisons and limits / 对照与范围

- free gives isolated-sphere powers at the same order.
- electric_dipole retains the exact dynamic a₁ and its repeated feedback.
  beyond_electric_dipole subtracts that solution from the complete one.
- single_pass sets f=D but retains reflection and transmission at detection.
  feedback_change subtracts that approximation from the complete solution.
  Its work need not close. These two differences overlap and must not be added.

free 是同阶自由球。electric_dipole 只保留精确动态电偶极和相应重复反馈。
single_pass 只用背景激励求散射，同时保留检测端反射透射，做功不一定闭合。
两个差量分别由完整结果减去对应简化模型，不能相加。

Use 0.001 ≤ kR ≤ 4, d ≤ 12, 1 ≤ m ≤ 4 and the Mie internal limits.
order L defaults to 10 (4–14), panels N to 4 (1–16). Compare (L,2N)
to (L−2,2N) and (L,N). Check total scattering and absorption changes
individually, plus channel changes and balance errors relative to total
scattering plus absorption. Above rtol (default 10⁻⁵) return unresolved.
These tests cannot bound weak channels, narrow resonances or small-gap
tail errors. Check higher orders. No roughness, multiple interfaces,
oblique incidence, near-field map or microscope detector is modeled.

尺寸及数值范围如上。分别检查降两阶和基础面板数减半，单独比较总散射与总吸收相对变化，
另按散射加吸收归一化通道变化和闭合差。超过容差返回 unresolved。弱通道、窄共振与
小间隙仍需加密。未计表面粗糙、多界面、斜入射、局域场图及探测器。

## Synthetic checks / 合成检验

Run `node tests/submie.cjs`. The example gives 836.370877 nm² scattering
and 486.482526 nm² absorption. Feedback changes these by +12.406342
and +6.129181 nm². Beyond the electric dipole, total scattering changes
by +5.799471 nm² but upper radiation by −32.779662 nm². Raising order
to 14 and base panels to 8 changed both totals by less than 10⁻⁸ nm².

Tests include the isolated Mie limit, dynamic a₁ with an independent
Green tensor, a finite-contrast electrostatic sphere at kR=0.0011 and
a weak sphere at finite wavelength. The latter computes supercritical
power directly from its Born volume transform 3(sin z−z cos z)/z³,
z²=2(kR)²(1−w) for incident illumination and 2(kR)²(1+w) for reflected
illumination. Relative agreement is within 10⁻⁶ at n=1+10⁻⁷i.

样例总散射和吸收分别为 836.370877、486.482526 nm²。将阶数提高至 14、基础面板数
增至 8，两项分别变化不到 10⁻⁸ nm²。测试含无界背景、动态电偶极独立格林张量、
有限反差低频静电多极和有限波长弱散射球体积积分。另含低阶截断反例，功率闭合仍可
伴随明显的离散误差。
