# Oblique crystal stacks · 斜入射晶体膜系

Run `node tests/oblique.cjs` from a checkout. The following synthetic
layer has power reflectances about 0.03046 and 0.09281 for incident
tangential x and y fields. 在仓库根目录运行上述测试。下例为合成膜层，
沿 x 和 y 的入射切向电场分别得到约 0.03046 和 0.09281 的功率反射率。

```js
const solve = require('./os_photonics/oblique.cjs');
const stack = {
  wavelength_nm:600, angle_deg:35, incident_n:1, substrate_n:1.5,
  layers:[{n_o:1.5, n_e:1.7, axis:[1,1,1], thickness_nm:100}]
};
console.log(solve(stack));
```

## Input and interpretation

Use vacuum wavelengths and physical thicknesses in nm. Take exp(−iωt),
+z from the isotropic incident half-space (default index 1) through
successive layers into the isotropic exit half-space. Both external
indices are positive real numbers. Signed angle_deg (default zero)
runs from the normal toward +x, with |angle_deg| < 90. Total internal
reflection is allowed. Exact port cutoff is unsupported.

Each uniaxial layer uses the normalized laboratory optic axis a supplied
as a nonzero real [x,y,z] vector. Set ordinary n_o and extraordinary n_e
at this wavelength as numbers or [n,k] for n+ik, n>0, k≥0. Relative
permittivity is n_o² I + (n_e²−n_o²) a aᵀ. In the normal incidence
[in-plane model](anisotropic.md), choose n_u = n_e and n_v = n_o for
an in-plane axis u=a. No magnetic permeability contrast, roughness,
partial coherence or spatially varying axes within a layer.

Jones r and t map incident tangential electric field at the entrance to
reflected field there and transmitted field at the exit. Matrix indexing
is [output][input][real,imaginary] in fixed x,y order (tangential p,s)
including reflection. Powers R,T,A are for separate x and y incident
columns. Use q = kz/k0 with nonnegative real and imaginary parts, and
Y = diag(n²/q,q) for either external port. For a coherent input e use

    R = Re[(r e)† Y_in (r e)] / Re[e† Y_in e]
    T = Re[(t e)† Y_out (t e)] / Re[e† Y_in e].

The exit evanescent field carries zero normal power. layer_A[layer][input]
is the drop in real normal Poynting flux divided by incident flux. A sums
these contributions. Roundoff may give tiny negative values. balance_error
= 1−R−T−A checks boundary consistency but cannot bound internal field error.

## Numerical limits

Eliminating longitudinal components in Maxwell's equations gives a
four-component Berreman system for [Ex,Ey,Z₀Hy,−Z₀Hx]. For each layer
subdivide until the generator has infinity norm ≤ ½, then use a degree-16
Taylor series for that short step. Express the step as a two-port
scattering matrix in virtual waves with admittance Y_in at both faces.
Pair equal steps recursively using the multiple-reflection sum
(I − r_back,left r_front,right)⁻¹. Terminate at the physical exit,
sweep reflections backward, then reconstruct interface fields forward.
This avoids growing transfer products even with evanescent waves.

Diagnostic scopes changed with this solver. max_transfer_condition now
covers only short transfer steps, boundary_condition covers Y_in + Y_out,
and max_feedback_condition covers transfer-to-scattering conversion and
internal reflection solves. All are infinity norm estimates. A value
above 10¹⁰ or more than 32 doublings per layer (layer_doublings) triggers
rejection. These guards do not bound phase drift in long transparent paths,
resonant enhancement or relative error near zeros. Transmission may
underflow. Do not infer a delay or invert a nearly blocked channel.

A synthetic regression uses the following modification of the first example.

```js
console.log(solve({...stack, incident_n:1.5, layers:[
  {...stack.layers[0], n_o:[1.5,0.4], thickness_nm:10000}
]}));
```

For x and y inputs R ≈ [0.004132, 0.026626] with ten doublings.
Tests split this layer at 2713 nm and check weighted reciprocity at
opposite angles. Independent references include an absorbing isotropic
stack, a lossless tunnelling gap (relative transmission check), and a
rotated three-layer polarizer at normal incidence. No measured data are used.

## 输入、归一化与数值限制

真空波长和几何厚度均用 nm。采用 exp(−iωt)，沿 +z 从各向同性入射
半空间（默认折射率 1）依次穿过各层到达各向同性出射半空间。两端
折射率为正实数。入射角从法线向 +x 计为正，默认 0°，绝对值小于 90°。
允许全反射，不支持端口恰好截止。

单轴层的非零实向量 axis=[x,y,z] 在实验室坐标中给出，内部归一化
为光轴 a。寻常和非寻常折射率 n_o、n_e 取当前波长的数值或 [n,k]，
表示 n+ik，n>0、k≥0。相对介电张量为 n_o² I + (n_e²−n_o²) a aᵀ。
面内光轴法向入射时，可用 n_u=n_e、n_v=n_o 对照面内模型。未考虑
磁响应、粗糙度、非互易、部分相干与层内光轴变化。

r 和 t 以首界面的入射切向电场为输入，分别在首、末界面取反射与透射
电场。矩阵按 [输出][输入][实部,虚部] 排列，反射也固定用 x、y 基底。
R、T、A 各列对应独立 x、y 入射。相干叠加须用前述端口导纳公式。
倏逝出射场的法向功率为零。layer_A 为每层法向能流下降量与入射能流
之比，A 为总和。舍入可引起微小负值。能量闭合残差不能约束内部场误差。

四分量 Berreman 法将各层二分至生成矩阵无穷范数 ≤ ½，短段矩阵指数
用 16 阶泰勒展开求得。两端使用相同的入射导纳构造虚拟行波，将短段
转为双端口散射矩阵。每次倍增通过内部多次反射求和连接两个相同段，
避免连乘指数增长的传输矩阵。接入实际出射导纳后反向求各界面反射，
再正向重建各界面场。

诊断范围已变更。max_transfer_condition 仅覆盖短段，boundary_condition
对应两端导纳之和，max_feedback_condition 覆盖散射转换及内部反馈求解。
无穷范数条件数估计超过 10¹⁰ 或单层倍增次数 layer_doublings 超过 32 则
拒绝。此检查无法界定长程透明通道相位漂移、共振增强或零附近相对误差。
极小透射可下溢，近截止透射通道不宜求逆或推算时延。

上述第二例为合成厚层，倍增 10 次，反射率约为 [0.004132, 0.026626]。
测试在 2713 nm 处分层复算并以相反入射角检查导纳加权互易性。独立对照
包括各向同性吸收膜、无损倏逝隧穿透射相对误差及法向三层旋转偏振器。
本例无实测数据。

## Biaxial dispersion and coherent heating / 双轴色散与相干吸收

```json
{"task":"oblique","wavelength_nm":532,"substrate_n":1.52,"angle_deg":40,"layers":[{"principal_axes":[[0.8,0.6,0],[-0.36,0.48,0.8],[0.48,-0.64,0.6]],"principal_n":[[1.7,0.03],1.5,[1.6,0.01]],"thickness_nm":200}],"excitation":{"source":"synthetic","jones":[[0.7071067811865476,0],[0,0.7071067811865476]],"intervals":32}}
```

Instead of axis, n_o and n_e, supply three real orthonormal laboratory
principal_axes as rows, with three corresponding principal_n materials.
All indices support the [material](materials.md) models evaluated at the
vacuum wavelength. The tensor is Σ n_j² a_j a_jᵀ. This assumes shared
real axes for refraction and absorption. For circular eigenstates use the separate model below. [crystalfocus](crystalfocus.md) rotates each axis into every ray frame.

Optional excitation uses a power-normalized complex [p,s] vector (p has
positive tangential x at incidence). Supply source and intervals per
layer divisible by four. profile retains cross terms in R,T,A for this
state. The original R,T,A arrays still describe separate x,y inputs.
A backward reflection sweep followed by a forward pass reconstructs
the field at each plane. With incident normal flux normalized, integrate
(2π/λ) Im(E*·εE) per nm using Simpson weights. Multiply absorption_per_nm
by incident **normal** irradiance in W/m² and 1e9 for W/m³.

示例总吸收为 0.0699231。profile.layers 的 A 是层间净能流差，integrated
是体积分，volume_error 为后者减前者。depth_change 是细网格减半分辨率积分。
load_error 比较整层与分段反射算子。须对厚层和强吸收层加密深度，
留意两种步长同时漏采。每层 z_nm 从堆栈前表面计量，界面两侧分别报告。

## Biased dielectric / 偏置介电层

```json
{"task":"oblique","wavelength_nm":600,"substrate_n":1,"layers":[{"bias_axis":[0,0,1],"n_plus":[1.6,0.01],"n_minus":[1.5,0.04],"n_parallel":1.55,"thickness_nm":425}],"excitation":{"source":"synthetic","fields":true,"intervals":64,"jones":[[0.7071067811865476,0],[0,0.7071067811865476]]}}
```

Use `python -m os_photonics < request.json`. Each layer uses exactly one
material description. For this one, normalize the signed axial vector
bias_axis to b. Choose a right-handed orthonormal frame u,v,b. The
permittivity has eigenvectors (u+i v)/√2, (u−i v)/√2 and b with
eigenvalues n_plus², n_minus² and n_parallel². All three accept passive
[material models](materials.md). They specify constitutive properties,
not propagation indices for arbitrary directions. Reversing b swaps the
circular projectors. This models local gyrotropy with a prescribed bias,
without solving a magnetic field, reciprocal optical activity or arbitrary
non-normal tensors. The lab frame is held fixed.

The thermal field uses (ε−ε†)/(2i) applied to E. Elementwise imaginary
parts would incorrectly interpret lossless rotation and miss circular
dichroism. [crystalheat](crystalheat.md) accepts the same layers.
[crystalfocus](crystalfocus.md) rotates b into the ray frame.
[jonestable](jonestable.md) samples these layers with bias fixed.
For dispersive pulses see [polarization delay](pmd.md) and [polarpulse](polarpulse.md).

沿 +z 偏置，在法向分别输入 (x+i y)/√2 与 (x−i y)/√2，合成吸收率为
0.085718 与 0.311023。[测试](../tests/biased.cjs) 比较两个独立标量膜系的复振幅和
体热源，另验翻转偏置、倾斜偏置、圆偏振折射率相等时退化为单轴层。
例中偏置及材料数值均为合成，未建立外场强度至材料参数的标定。

### Weak loss / 弱吸收

For the supported normal permittivity tensors use orthonormal material
eigenvectors uⱼ and ηⱼ = 2 Re(nⱼ) Im(nⱼ). The density is
(2π/λ) Σ ηⱼ |uⱼ†E|². With fields enabled, `loss_channels` gives
√ηⱼ uⱼ†E for interference between rays in the same material frame.
Only take inner products in a common basis. The transverse basis of
a degenerate ordinary subspace is arbitrary. Crystal heating uses
these amplitudes for cross terms. The field solver remains unchanged.

At normal incidence in air, take one 600 nm layer at λ=600 nm with
bias +z, n₊=1+i 10⁻²⁰, n₋=1.7 and axial index 1.6. Launch (x+i y)/√2.
Reflection is second order in extinction in power. The first-order
absorbed fraction 4π 10⁻²⁰ agrees with `profile.layers[0].integrated`.
Flux subtraction A can have either sign at roundoff. Inspect both
depth refinement and field convergence before using an integral.
A computed field leaking into a strongly absorbing eigenmode may
still dominate a nearly dark signal. These synthetic numbers test
numerical cancellation only.

弱损耗时，先沿材料本征偏振投影电场，再对各分量的耗散求和。
净通量相减得到的 A 可能受舍入误差支配。体积分仍受场求解与深度采样
误差影响，尤其要检查强吸收分量中的微小串扰。

### Standing waves between sampling planes / 采样面之间的驻波

Set `excitation.integral=true` to add `panel_A` (fractions in each
successive depth interval), their sum `volume_A`, and
`simpson_error = integrated − volume_A` per profile layer. These are
for one prescribed incident Jones vector. The sampled plane values
are unchanged.

On a short step with scaled generator infinity norm at most 1/2, map
the four incoming port amplitudes to the loss channels at eight
Gauss–Legendre nodes. Sum weighted conjugate products into a Hermitian
form H. If L and R map the external incoming waves to the incoming
waves of the left and right halves, doubling sends H to
L† H L + R† H R. Evaluate the resulting form with the actual left
forward and right backward waves of each panel. This avoids long
transfer products. It adds fixed-size matrix operations per doubling.
The short-step quadrature and floating-point propagator have finite
accuracy. Check segmentation and independent flux where resolvable.
Roundoff may affect a nearly null quadratic form.

In air at 600 nm take 2400 nm of isotropic n=2+i 10⁻²⁰ at normal
incidence. To leading order the internal fields are 3/4 forward and
1/4 backward. Mean squared field is 5/8, while all five planes on a
four-panel grid see unity. Both Simpson grids agree at 1.6 times the
analytic fraction 20π 10⁻²⁰. The accumulated form gives 6.2831853
× 10⁻¹⁹. A second installed check uses a tilted biased layer on an
absorbing uniaxial layer at 43° and compares each integral with flux.

取四个等宽区间，等距采样恰好全部落在驻波波腹，减半采样数也看不出
误差。开启积分选项后，短段内先积耗散，再按散射组合关系逐段累积。
返回各段吸收与总和。合成厚膜例中原采样结果高估 60%。

## Oriented Lorentz oscillators / 非正交色散与吸收轴

For a reciprocal dielectric with differently oriented resonances use
one `oriented_lorentz` in place of principal or circular indices. In
the laboratory frame ε = ε∞ I + Σ χⱼ aⱼ aⱼᵀ. A real nonzero `axis` is
normalized to aⱼ. Each `term` is [strength f, resonance wavelength λ₀
in nm, γ/ω₀]. For r=λ₀/λ, χ = f/(1−r²−i r γ/ω₀). Use 1–32 positive
oscillators, real positive ε∞, an explicit source and valid_nm.
There is no orthogonality requirement. The dispersive and loss tensors
may have different principal axes. The term weights Im χ are positive.
The exposed loss_channels now have one entry per oscillator in input
order. Spatial interference uses the same channels at every angle.

```python
from os_photonics import solve
sample = {"task":"crystalheat","stack":{"layers":[{"thickness_nm":180,"oriented_lorentz":{"source":"synthetic","valid_nm":[480,700],"epsilon_inf":2.25,"terms":[{"axis":[1,0,0],"term":[0.02,515,0.08]},{"axis":[1,1,0],"term":[0.04,620,0.12]},{"axis":[0,0,1],"term":[0.03,580,0.1]},{"axis":[1,-1,1],"term":[0.07,550,0.15]}]}}],"substrate_n":1.52},"wavelength_nm":532,"period_nm":1200,"source":"synthetic crystal","orders":[{"m":-1,"jones":[[0,0],[1,0]],"normal_W_m2":50000000},{"m":1,"jones":[[1,0],[0,0]],"normal_W_m2":50000000}],"volume":{"shape":[16,8],"length_y_m":0.00001,"center_m":[0,0,0],"loss_atol":0.00001},"intervals":32}
print(solve(sample)["result"]["volume"]["total_W"])
print(solve(dict(sample,integral=True))["result"]["volume"]["total_W"])
```

示例为 532 nm、四个合成振子、两束相干光。一个周期入射 1.2 mW，
计算得到吸收约 263.421 µW。两种深度积分分别与净通量核对。
另在 35° 单束 p 偏振入射时，各振子贡献与 Im χⱼ |aⱼ·E|² 成正比，
总吸收率约 0.2464684。单振子退化为单轴介质，反转振子方向或将其
拆分成两个同频半强度振子不改变复振幅。执行 `node tests/oblique.cjs`
及安装后的 `python tests/smoke.py`。没有真实光谱拟合或域外外推。

For `oblique`, set both `excitation.integral` and
`excitation.oscillator_integrals` true. In every oriented layer
`profile.layers[i].oscillator_A` gives incident power fractions in term
order. `partition_error` subtracts volume_A from their sum. Project the
field of the **complete stack** onto one oscillator at a time before forming
the dissipated power and doubling the segment. Deleting oscillators would
also change the internal field. This decomposition depends on the supplied
material model. Coincident axes and resonances can share strength without
affecting external scattering.

```python
for wl in (532, 620):
    result = solve(dict(sample["stack"], task="oblique", wavelength_nm=wl,
        angle_deg=35, excitation=dict(source="synthetic", jones=[[1,0],[0,0]],
        intervals=8, integral=True, oscillator_integrals=True)))["result"]
    print(wl, result["profile"]["layers"][0]["oscillator_A"])
```

沿用上例，532 nm 时第一项吸收约占入射功率的 16.981%，620 nm 时
第二项占 14.752%。安装检查另用 128 段辛普森求积核对每项。
分量依据给定模型定义，不表示仅从反射和透射就能辨识各微观损耗。

## Local thermalization / 局部转热比例

After installing the package, run
`python -m os_photonics.oscillator_heat < examples/oscillator_heat.json`
or call `os_photonics.oscillator_heat.bound(case)`. This separate
single-layer calculation uses the specified normal incident power (W),
angle, unit Jones vector and oriented resonances. Each term is assigned
to group 0 or 1 by position in groups. For row i the two group absorptions
Aᵢ and Bᵢ in W multiply common unknown local heat fractions x and y in
[0,1]. Constrain Aᵢx+Bᵢy by each unsaturated heat_W interval. Evaluate
the held-out target at vertices of the resulting bounded polygon.
The inequalities use exact rational arithmetic on the supplied and
calculated floating values. The numerical optical solve and model
discrepancy are outside these hard bounds. Group absorption rows list the
measurements first and target last. other_W is absorbed energy per second
outside the specified local heat channel. No secondary absorption, delayed
heat or mount response is modeled. This does not change crystalheat.

合成对照取 x=0.8、y=0.2，每次入射 100 µW。仅 532 nm 量热误差
±0.1 µW，580 nm 下热功率范围为 2.617–18.146 µW。再用 620 nm
量热，范围缩为 5.636–5.831 µW，覆盖独立留出的 5.7332 µW。
在同一模型假设下可确认低于 6 µW。若两组由完全相同的振子组成，
则交换 x、y 后所有光谱和热读数均不变。可预测总发热不等于
能单独辨识两种转热比例。分组和跨波长比例恒定都是额外假设。

### Wavelength dependence / 转热比例随波长变化

Set `max_change_per_nm` to two nonnegative upper bounds on the absolute
change of each heat fraction per vacuum nm. Default [0,0]. This is a
Lipschitz assumption on energy conversion, separate from optical dispersion.
Each observation cuts the unit square by a strip. Moving along the ordered
wavelengths expands the surviving polygon by an axis-aligned rectangle
with half-widths equal to rates times wavelength separation. Tighten the
coordinate extrema before expansion and clip back to [0,1]². The only
possible edge normals come from the previous polygon or the rectangle.
Intersect results from both directions at the target. Backtracking gives
`profiles_at_limits` in wavelength order. Straight segments between these
nodes provide admissible continuous functions. No claim is made about
the physical origin of the chosen rates.

对同一输入增加 `"max_change_per_nm": [0.0001,0.0001]` 时，580 nm
热功率上界约 5.912 µW。两项均改为 0.00025 时，上界约 6.034 µW。
因此第二种条件下无法确认 ≤6 µW。各观测必须在一条共同曲线上成立。
例如 532 nm 零发热和 533 nm 至少 10 µW（各入射 100 µW），即使
两组比例每 nm 都允许改变 0.03，仍不可能同时满足。只从两端单独
外推到 580 nm 会漏掉这个矛盾。

### Same-line polarization controls / 同波长异偏振量热

Each reading can override `jones` with a unit complex [p,s] vector at
fixed incidence. The target keeps the case-level vector. This assumes
that the two fractions depend on group and wavelength alone. Field
coupling is recomputed for every input polarization. Preserve relative
phase when specifying a coherent mixture.

```python
from os_photonics.oscillator_heat import bound
from pathlib import Path
import json
case = json.loads(Path("examples/oscillator_heat.json").read_text())
def reading(state, uW):
    return dict(case["target"], jones=state, saturated=False,
                heat_W=[(uW-.1)*1e-6, (uW+.1)*1e-6])
s = reading([[0,0],[1,0]], 3.967618893)
mix = reading([[.8,0],[.6,0]], 5.369557114)
for rows in ([s,s],[s,mix]):
    print(bound(dict(case, readings=rows))["heat_W"])
```

合成 580 nm、35°、每次 100 µW。目标为未参与约束的 p 偏振。
重复 s 偏振观测不能确认目标发热 ≤6 µW。改用 s 和同相
[0.8,0.6] 两个输入时得到 5.522–5.944 µW。全部同波长，
因此结果不依赖波长斜率上界。把混合态错记为 s 会得到不相容报告。
输入态本身的标定误差尚未包含在内。

### Unknown target polarization / 目标偏振未知

Set `all_polarizations=True` on the case. The original heat_W still
refers to the stated Jones vector. The additional polarization.min and
polarization.max give numerical extrema over all unit Jones vectors,
with each endpoint's state, group fractions and feasible profile.
At fixed state the heat is linear in the two fractions, so a vertex of
the reachable polygon attains the extremum. At each vertex recover the
Hermitian power form using p, s, (p+s)/√2 and (p+i s)/√2. Its extreme
eigenvectors supply the Jones states. Incoherent mixtures at the same
power give convex averages. The eigensolve uses floating point and
does not enclose optical model or roundoff error.

沿用上一节的 s 和混合态两次标定。目标 p 的上界为 5.944 µW，
s 的上界不超过 4.068 µW。未知偏振时热功率为 3.824–5.984 µW。
只检查 p、s 会错误确认 5.96 µW 上限。可用
`bound(dict(case, readings=[s,mix], all_polarizations=True))["polarization"]`
取出对应状态。安装测试直接以两个极值态重新求解完整膜内场。

### Orthogonal leakage / 正交偏振泄漏

Instead of all_polarizations, set `max_orthogonal_fraction` in [0,1].
For a unit nominal Jones state a, this limits 1−|a†v|² in the unknown
unit target state v. The fraction is a **power** ratio to total incident
power. Rotate the heat form into [a, orthogonal]. If the unconstrained
eigenvector is outside the allowed region, use the maximum permitted
orthogonal power and align its relative phase with the cross term for
the maximum, opposite for the minimum. These extremes also cover
mixtures with the same average leakage bound: in Stokes space the cut
unit ball has pure extreme points. The calibration observations still
use their stated exact Jones states.

上例名义 p 偏振，令 `max_orthogonal_fraction=0.0001`，最坏发热
约 5.949941 µW。上限放宽至 0.001，最坏发热约 5.960581 µW，
超过 5.96 µW。只按泄漏功率混合 p、s 两个热读数会漏掉交叉项。
安装复算还覆盖椭圆名义态、零泄漏以及两个极值态的直接场求解。

### Coplanar angular distribution / 同平面角分布

On any observation or the held-out target, `angular_weights` is a list
of 1–16 [signed angle in degrees, positive weight] pairs. This overrides
stack.angle_deg. Normalize by the sum of weights, each proportional to
power through the layer plane. Use the same incident medium and apply
the specified power-normalized Jones coefficients in each local p,s basis
(+x tangential p, +y s). Directions add incoherently. If optimizing
polarization, one common state applies to all rays. Average the power
forms before finding extrema. This discrete model makes no claim about
unmeasured angles, skew rays, footprint shifts or coherent overlap.

上例仍用 35° 两次标定。在目标中加入
`"angular_weights": [[20,1],[50,1]]`，总功率仍为 100 µW。
两束光平均入射角为 35°，p 偏振热功率上界为 6.090 µW，
而仅计算平均角为 5.944 µW。若改为 [[-35,1]]，上界超过
8 µW。晶体含倾斜振子，翻转入射方向须保留实验室轴和角度符号。

### Absorbing exit half-space / 有损半无限基底

```sh
echo '{"task":"oblique","source":"synthetic","substrate_n":[3.7,0.12],"wavelength_nm":600,"angle_deg":56}' | python -m os_photonics
```

The direct Python/JSON oblique task additionally accepts substrate_n
as [n,k] with both entries strictly positive and a nonempty source.
For a fixed complex pair give an index valid at this specific vacuum wavelength. The incident port remains real. With exp(−iωt), choose the outgoing
q = sqrt((n+ik)²−s²) with positive real and imaginary parts for conserved
tangential wave number s in vacuum units. Use admittances q+s²/q and q
for tangential Ex and Ey. Keep the same positive x direction for reflected
p. A beam-following convention may reverse its sign.

T measures Poynting flux just inside the substrate, equal to substrate_A
for this infinite absorber. Do not add the two. A and layer_A count
only finite layers. R+A+T=1 for each input polarization. No residual
transmitted power reaches infinity. No heat localization, backside,
luminescence, or oxide is implied. Supply any known oxide as a finite
layer. A constant test index is synthetic and cannot establish agreement
with a specific wafer.

The example gives R ≈ [0.1296734,0.5354900]. The installed check compares
complex Fresnel amplitudes including a weak absorber beyond the lossless
critical angle. With a tilted anisotropic coating the same exit also agrees
in all four complex reflections and deposited powers with a 20 µm backing
whose residual transmission is below 1e−20.

### Optical power by substrate depth

```sh
python -m os_photonics.substrate_depth < examples/substrate_depth.json
```

Specify the stack, unit incident power Jones pair in positive tangential
p,s coordinates, normal power incident on the footprint in W, and bin
edges in nm from the coating exit along +z. For a plane wave in an
isotropic semi-infinite absorber the normal flux decays as exp(−αz),
α = 4π Im(q)/λ. Integrate each bin with expm1, keeping the residual
tail_W beyond the final depth. The independent electric loss check uses
k₀ Im(ε) |E|² integrated to infinity, including Ez = −s Ex/q. Compare
bins_W plus tail_W to substrate_W, and add coating_W and reflected_W
once to recover incident_W.

The synthetic 1 mW coated example at 56° leaves 145.3202 µW of optical
loss beyond 500 nm. The test replaces the half-space with matching
finite slabs split at all three boundaries, then a 20 µm backing.
No heat yield, lateral footprint, backend reflection or temperature
is assumed. Do not assign the tail to the last finite cell. A real
thermal handoff needs a lateral map, material-specific conversion
and treatment of any uncovered volume.

### Thermal window (synthetic)

Install [OS Physics at c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
alongside this checkout. Run `python examples/film_depth.py`.
`os_photonics.substrate_depth.slab` replaces the example edges with a
uniform grid. Its origin is the lower x,y corner at the coating exit.
The square in-plane patch carries all specified normal power uniformly.
Only absorption inside the window times the specified heat fraction
enters generation_W_m3. Keep coating_W and tail_W separate.

The replay uses 100 µm sides, 500 nm depth, 1 W/(m K), full local
conversion, insulated sides and entrance, and an ideal 300 K plane
at the far end with no optical reflection or thermal feedback from
deeper material. With area S, conductivity k and depth L, the insulated
face rise is the integral of (L−z) times power per depth divided by kS,
or substrate_W × [L−(1−exp(−αL))/α]/(kS). The expected 11.55578 mK
rise and the discrete source first moment separately test the mapping
and the heat solve. The finite grid conserves in-window heat but moves
the centroid deeper, underestimating the rise by about 128, 32 and
8 µK at 4, 8 and 16 cells.

### Sourced substrate spectra

Direct oblique, reflected polarchain and pupilmix, crystal_analyzer and
substrate_depth can also take a sourced [material](materials.md) object
as substrate_n. Resolve it separately at each requested vacuum wavelength.
The direct response reports exit_index as [n,k] for the model. For k=0,
T denotes power in the lossless exit and substrate_depth refuses to
allocate absorption. Keep the source and validity interval with the input.

```python
from os_photonics import solve
material = dict(source="synthetic", model="lorentz", epsilon_inf=2,
                terms=[[.3,600,.2]], valid_nm=[500,700])
device = dict(task="oblique", layers=[], substrate_n=material)
rays = [dict(angle_deg=0, azimuth_deg=0, wavelength_nm=w, weight=1)
        for w in (550,600,650)]
print(solve(dict(task="pupilmix", device=device, source="synthetic",
                 side="R", rays=rays))["result"]["matrix"][0][0])
```

For this bare return the equal-power mean reflectance is 0.061286,
while substituting the 600 nm index throughout gives 0.076923.
The independent complex Fresnel check also covers analyzer readings
and the penetration coefficient at each line. No silicon or oxide
data are implied.
