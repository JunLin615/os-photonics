# First circular TE and TM branches / 圆纤首支 TE 和 TM 模

```js
const fiberhigher=require('./os_photonics/fiberhigher.cjs');
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1};
const r=fiberhigher(p);
console.log(r.V,r.cutoff_radius_nm,r.single_mode);
for (const m of r.modes) console.log(m.name,m.n_eff,m.core_power_fraction);
```

## English

Use the [fiberhe](fiberhe.md) straight, isotropic, lossless step-index fiber
with infinite cladding and relative permeability one. Supply vacuum
wavelength and core radius in nm and real indices or [material](materials.md)
specifications evaluated there. The radius threshold holds the wavelength
and both indices fixed. This solver covers 0 < V ≤ 5, with
V = k₀ a √(n₁²−n₂²). Only the first axisymmetric TE and TM branches
are returned. A complete multimode basis also needs hybrid branches.

The first zero j = 2.404825557695773 of J₀ marks both cutoffs.
Below it only the HE11 polarization pair is guided (single_mode true).
Above it single_mode is false, even if the source has zero overlap with
both higher modes. Within |V−j| ≤ 10⁻¹² the numerical guard returns
cutoff_band, null single_mode and no fields. Exactly at cutoff the
azimuthal tail goes as 1/r, giving logarithmically divergent power.
This guard excludes roundoff ambiguity only. Compare margin_V with
the actual input uncertainty. Near cutoff prefer index_gap = n_eff−n₂
computed by rationalization and inspect decay_length_nm = a/w. A finite
cladding can invalidate this idealization.

For exp(iβz−iωt), choose G = Eφ for TE or Z₀ Hφ for TM. Set d = 1
for TE and d = n² locally for TM. With ρ = r/a the regular and decaying
solutions are J₁(uρ)/J₁(u) and K₁(wρ)/K₁(w), up to a common amplitude.
The longitudinal field requires continuity of (G′+G/ρ)/d, giving

    P = u J₀(u)/J₁(u), Q = w K₀(w)/K₁(w)
    P + (d₁/d₂) Q = 0, u²+w² = V².

Bisect w²/(V²−j²) below the first J₁ pole, expanding P about j near
cutoff. Use a 24-term J series and midpoint integration of
exp(−w cosh t) cosh(νt) for Kν up to arcosh(1+50/w).
Diagnostics include the residual divided by V²−j² and the fractional
w change from 96 to 192 panels. The normalized confinement b=w²/V².
For boundary amplitude one, the integrals of ρ G²/d inside and outside are

    [1−P(2−P)/u²]/(2d₁), [Q(Q+2)/w²−1]/(2d₂).

Their sum times πa² n_eff/Z₀ (a in m) gives axial power. Each returned
mode has unit forward power. Optional points_nm (up to 16384 Cartesian
[x,y] pairs) give peak phasors E_V_m and H_A_m as Cartesian complex
pairs at z=0, core side on the interface. G is positive there.
Cladding fields past wρ=700 are set to zero.

The synthetic example yields cutoff radius 396.380 nm and TE01/TM01
indices 1.193152 and 1.082400. Core power fractions are 0.666742 and
0.352188. Run `node tests/fiberhigher.cjs` for independent radial
shooting, the logarithmic cutoff limit, curls, interface conditions and
direct power quadrature. Feeding either field into [fiberport](fiberport.md)
with area weights leaves about 1 W unassigned by HE11 even in this
lossless guide.

## 中文

沿用 fiberhe 的直线、无损非磁、各向同性阶跃光纤与无限包层。真空波长与
芯半径用 nm，折射率可用实数或指定波长处无损的材料模型。固定波长与折射率
给出截止半径。支持 0 < V ≤ 5，仅求轴对称 TE01 和 TM01，多模完备基还需混合模。

J₀ 首零点 j 是两支共同截止。低于该值仅有 HE11 两偏振，高于则不可假定单模，
与是否实际激励高阶模无关。|V−j| ≤ 10⁻¹² 时返回 cutoff_band，single_mode 为
null，不返回模式。恰在截止时包层场按 1/r 衰减，功率对数发散。上述容差只处理
舍入误差，应将 margin_V 与输入不确定度比较。近截止用有理化的 index_gap
查看有效折射率与包层之差，核查衰减长度 a/w 是否允许无限包层近似。

取 exp(iβz−iωt)，TE 用 G=Eφ、d=1，TM 用 G=Z₀Hφ、d=n²。
由 G 和 (G′+G/ρ)/d 连续得到上式，在 J₁ 首极点以内二分求解。
以 V²−j² 缩放残差，并比较 96 与 192 点包层函数积分。用上式分区积分轴向
坡印廷通量，每模归一到 1 W。可选 points_nm 至多 16384 个 [x,y]，
给出 z=0 的笛卡尔复峰值场，单位 V/m 和 A/m，界面取芯侧且 G 为正。
wρ 超过 700 后包层场置零。

合成例截止半径 396.380 nm，两模有效折射率为 1.193152、1.082400，
芯功率比例为 0.666742、0.352188。测试独立求解径向微分方程，检查截止渐近式、
旋度、界面与功率。将任一高阶模按面积求积送入 fiberport，HE11 未分配功率
约 1 W，即使在无损光纤中也不能将此余量直接归于辐射。
