# Vector step-index fiber / 阶跃光纤矢量基模

```js
const fiberhe=require('./os_photonics/fiberhe.cjs');
const input={wavelength_nm:1550,n_core:1.45,n_clad:1.444,radius_nm:4100,
  points_nm:[[0,0],[4100,0]]};
const r=fiberhe(input);
console.log(r.n_eff,r.core_power_fraction,r.dispersion.group_index,
  r.longitudinal_electric_fraction);
```

## English

A straight circular nonmagnetic isotropic fiber has radius_nm core radius
and infinite cladding. Use vacuum wavelength_nm and positive real indices
n_core > n_clad evaluated at that wavelength. Values and lossless
[material](materials.md) tables or models are accepted without extrapolation.
Original material inputs and their sources remain in the result.

The HE11 pair is degenerate. polarization_rad (default 0) selects the
linear member with positive transverse E along that angle measured from
+x at the origin. Use exp(iβz−iωt). Optional points_nm are [x,y] in the
z=0 cross section, up to 16384. E_V_m and H_A_m give three Cartesian
peak phasors [real,imaginary] in SI. Interface samples use the inner
limit. The normal electric field may jump. Integrate Re(E × H*)·z/2 for
1 W. core_power_fraction integrates this signed axial flux;
longitudinal_electric_fraction uses ε|Ez|² over ε|E|².

With ρ=r/a, u²+w²=V²=(k₀a)²(n₁²−n₂²), take the normalized longitudinal
radial function F = J₁(uρ)/J₁(u) in the core and K₁(wρ)/K₁(w) outside.
Set Ez = −i F cos φ and Z₀ Hz = −i d F sin φ up to a common real scale,
with φ relative to the chosen polarization. Let b=w²/V²,
X=u J₀(u)/J₁(u), Y=−w K₀(w)/K₁(w). Then

    P = b X + (1−b) Y
    Q = b n₁² X + (1−b) n₂² Y
    (P−1)(Q−n_eff²) = n_eff²
    d = n_eff/(1−P)

This follows from matching Eφ and Hφ. Bisect log(w/u) on the fundamental
branch below the first J₀ zero, after removing the common cutoff factor.
The HE11 mode itself has no positive cutoff. The implementation restricts
0.8 ≤ V ≤ 5 and rejects unresolved very small w. Above V ≈ 2.404826 the
returned mode need not be alone. No higher modes, leaky modes, finite
cladding or self-consistent entrance reflection are solved.

Angular integrals for J and hyperbolic integrals for K are refined from
48 to 96 nodes for the root. Transverse power uses separate Simpson
integrals inside and outside, with a logarithmic exterior coordinate
through wρ=w+28. panels defaults to 512 (64–4096 in multiples of four).
Diagnostics compare half the radial panels. Energy velocity gives an
independent group-index estimate via cU/P, using time-average density
[∂(ωε)/∂ω |E|² + μ₀ |H|²]/4. Compare to c dβ/dω. The two centered
frequency steps use relative frequency_step (default 0.0002) and half
that. Material derivatives use the same index stencil. A knot, edge or
unresolved stencil withholds group delay while retaining the center mode.

The synthetic example gives n_eff 1.446842, core power 0.786823 and
longitudinal electric fraction 0.001301. At the same wavelength with
a 350 nm radius, n₁=1.8 and n₂=1, the latter reaches 0.251178. Check
node tests/fiberhe.cjs for the [scalar](fiber.md) weak limit, independent
Cartesian curls and power integration, and known material rescaling.

## 中文

圆形阶跃芯、无限包层、直线无损非磁光纤。芯半径和真空波长用 nm。
折射率可用实数、带来源的材料表或模型，严禁外推。取 HE11 简并对中的
线偏振成员，中心横向电场沿 polarization_rad（从 +x 起算，默认零）。
在 z=0 给出 points_nm 各 [x,y] 的六分量复峰值场，单位 V/m 和 A/m，
时间因子 exp(−iωt)，边界取芯侧值。按轴向时均坡印廷通量归一到 1 W。
芯功率比例与纵向电场能量比例分别按通量和 ε|E|² 计算。

上式由切向场连续推得，在 J₀ 首个零点以内求基模。HE11 自身无正截止。
数值范围为 0.8 ≤ V ≤ 5，包层衰减量过小时拒绝报告。V 超过约 2.404826
时可能还存在其他模式。只求基模，不包含有限包层、弯曲或端面反射。
根求解比较两级特殊函数积分，场积分分芯层与对数包层，比较两级径向网格。

群折射率同时由传播常数频率导数与含材料色散的储能速度计算。两者的
材料斜率共用频率采样。材料表结点、边界或求导范围不足时保留中心模式，
不报告群时延。合成例中芯功率占 0.786823，纵向电场能量比例为 0.001301。
同波长下改为 350 nm 半径、芯层和包层折射率 1.8 和 1，该比例达 0.251178。
测试包含弱导极限、笛卡尔旋度、独立功率积分及已知材料缩放规律。
