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


## Finite-NA polarimetry / 有限孔径偏振收集

```js
const run = require("./os_photonics/submie.cjs")
const beam = {"task":"submie","wavelength_nm":532,"radius_nm":60,"n":[1.5,0.02],"height_nm":90,"substrate_n":1.5,"collection":{"inner_na":1.1,"na":1.4,"stokes":[1,1,0,0],"analyzer":[-1,0,0]}}
for (const height_nm of [90,140]) {
  const r = run({...beam,height_nm})
  console.log(r.scattering_nm2,r.collection,r.electric_dipole.collection)
}
```

Optional collection selects a full-azimuth objective on side "substrate"
(default) or "upper". It accepts inner_na (default zero) through na,
where NA=n_side sin θ measured from the outward normal of that side.
Use normalized incident stokes [1,Q,U,V], default [1,0,0,0].
In the fixed lab x,y frame Q=|Ex|²−|Ey|² and U+iV=2 Ex* Ey, with *
denoting conjugation. These same lab axes apply on both sides. The
optional analyzer is a three-component unit Stokes direction, e.g.
[−1,0,0] selects y. Omit it for total collected power.

可选 collection 指定完整方位角的理想物镜，默认位于基底侧 substrate，也可选
上方 upper。接收范围从 inner_na（默认零）到 na，NA 为接收侧折射率乘该侧出射
法线夹角的正弦。入射 stokes 为归一化四分量，默认非偏振。两侧均用固定实验室
x,y 坐标，圆偏振符号依上式。可选 analyzer 为三维单位 Stokes 方向，例如
[−1,0,0] 选 y。省略时不检偏。

The ideal objective rotates rays to its axis, keeping the azimuthal
basis fixed. The Jones matrix per azimuth φ is
R(φ) diag(P,S) R(−φ). P and S denote radial and azimuthal amplitudes
after transport. On the upper side the earlier p amplitude changes sign to align
with the lab radial direction. On the substrate side multiply transmitted amplitudes
by v/w and include the one-way decay. Integrate in receiving longitudinal
wavenumber divided by k (w above or v below). Split the substrate at
the critical circle and smooth endpoints by a sin² substitution.

With radial integration weight π/k², set A=∫|P+S|²/2, B=∫|P−S|²/2.
The exact azimuthal Stokes integral is [A+B,AQ,AU,(A−B)V].
s_nm2 and p_nm2 resolve the local azimuthal and radial channels,
distinct from a lab polarizer. collected_nm2 is the first Stokes
component, selected_nm2 the analyzer projection. fraction divides
collected_nm2 by total scattering on both sides, null for zero scattering.
This is integrated power with no interference between different
directions, specular background, detector model or focal-plane cropping.

理想物镜将各光线转到光轴，保持方位基不变。上方 p 振幅反号以对齐实验室径向，
下方透射幅乘 v/w 并计入单程衰减。沿接收侧纵向波数积分，在临界圆处分段。
完整方位角解析积分见上式。s_nm2 和 p_nm2 分别是局部方位、径向通道。
collected_nm2 为收集截面，selected_nm2 为检偏后截面，fraction 是收集截面占
两侧总散射截面之比，零散射时为 null。不含方向间干涉、镜面背景、探测器和焦面裁剪。

Inspect collection.status separately, including in electric_dipole.
Order and panel changes are the largest changes in the integrated
components, normalized by collected_nm2 for comparison with rtol.
An almost extinguished analyzer may need much higher relative precision.
Both the scattering solve and collection must pass.

单独检查 collection.status，电偶极对照中亦同。各积分分量的最大降阶与面板变化
相对于收集截面同 rtol 比较，同时要求主解通过。接近消光的检偏读数应另行加密复核。

### Height and collection / 高度与收集比例

For the synthetic x-polarized example, substrate NA 1.1–1.4, y analyzer,
the **total rises while the annular signal falls**. Height is the center
coordinate, not the surface gap. All cross sections below are in nm².

样例为 x 偏振、基底侧 NA 1.1–1.4、y 检偏。球心升高后总散射增加，环带信号反而减小。
表内高度为球心坐标，截面单位 nm²。

| h nm | total / 总散射 | collected / 环带 | selected / 检偏 | fraction / 收集比例 |
|---|---:|---:|---:|---:|
| 90 | 836.370877 | 91.872667 | 14.613595 | 0.109847 |
| 140 | 987.729637 | 48.903406 | 7.857203 | 0.049511 |

An independent bound holds in the electric dipole limit. Divide
supercritical annular power by all ordinary substrate power at each
height. This removes the common induced dipole magnitude. For increasing
height by Δh the ratio of those normalized readings is a positive
weighted mean of exp(−2k Δh √(q²−1)), q=NA/background_n. For this band
and Δh=50 nm the two edges bound the ratio in [0.314369,0.582035]
(rounded), and the electric-only solve gives 0.450212. Higher modes
are not subject to this dipole bound. The tests also verify the
homogeneous electric dipole's exact opposite-circular fraction
(1−cos θ_max)³/16 on both sides and compare a crossed linear analyzer
with direct azimuth sampling in [interfaceimage](interfaceimage.md).

独立极限取电偶极解。在每个高度将超临界环带功率除以普通透射总功率，消去诱导偶极
幅值的共同影响。升高 Δh 后，两高度归一化读数之比是上式衰减因子的正权平均。
本例两边界给出约 0.314369 至 0.582035 的范围，电偶极解为 0.450212。
高阶多极不受该偶极界限约束。另测均匀介质反向圆检偏解析比例，并同 interfaceimage
直接方位采样核对正交线检偏比例。
