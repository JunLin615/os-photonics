# Analytic axial flux / 解析轴向通量

Use `green_jones.axial_flux(radiation=out["radiation"])` on an
unmodified result of green_jones.illuminate. The two vacuum plane waves
travel along +z and −z, with both complex xy Jones vectors specified
in the lab frame at the sphere center, exp(−iωt). Irradiance in W/m²
refers to a unit Jones vector. Outputs are force along +z in N, torque
about +z in Nm, net inward power and outgoing power outside m=±1 in W.
The additional extinction_W pair follows the incident wave order.
recoil_W is scattered power weighted by the outgoing direction cosine.
An individual coherent extinction contribution can be negative.

For electric far amplitudes U,V in nm and sign σ of the incident
direction, only m=±1 contributes at the pole. The xy vector there is

    −m sqrt((2l+1)/(16π)) σ^(l+1) (1, i m) (U − i m σ V).

Sum the imaginary projection onto the conjugated incident field
times 4π/k for extinction. For angular momentum multiply by m before
summing. Weight every cross section by irradiance and 1e−18.
For recoil the same-family cosine integral links l to l+1 at fixed m
with coefficient

    sqrt((h²−1)(h²−m²)/(h²(4h²−1))), h=l+1.

The mixed contribution is 2m Im(U* V)/(l(l+1)) at fixed degree,
where U* denotes conjugation. Divide the signed removed power minus
recoil by c, and the corresponding angular order balance by ω.

Run `python -I tests/jones_axial_flux.py` and
`python benchmarks/jones_axial_flux.py`. The
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234606440)
meets all four absolute limits for 56 surface checks. Peaks are below
2.92e−33 N, 8.92e−41 Nm, 2.33e−24 W and 7.71e−34 W respectively.
Sideband power uses a separate sum of the same amplitudes. This tests
flux conventions at fixed truncation, leaving field accuracy open.

沿 ±z 的两个入射琼斯矢量均使用球心实验室 xy 基，单位矢量对应
输入辐照度。解析计算南北极消光和相邻阶反冲，输出轴力、轴向
转矩、净入射功率、非 ±1 角模功率及分束消光和反冲。相干情形
单束消光可为负。56 次对照全部满足绝对阈值。侧带对照复用同一组
远场系数，只检验截断场的通量约定，不证明内部场准确。

## Total incident irradiance / 入射总辐照度

```python
from os_photonics.green_jones import axial_forms, axial_extrema
forms = axial_forms(channels=channels, degree=2)
limits = axial_extrema(forms=forms, squared_norm=2)
minimum, maximum = limits["torque_Nm"]["bounds"]
low_input, high_input = limits["torque_Nm"]["inputs"]
```

Use the same four standing-wave channels as for illuminate(). The
vector v concatenates the forward and reverse Jones pairs, both in
lab xy axes. For each quantity the prediction is vᴴ M v. Four unit
inputs give the diagonal of M. For the upper triangle, add each pair
of inputs with relative factors 1 and i to obtain the real and
negative imaginary cross terms. The extremal eigenvalues times the
total squared norm give individual optima. Each associated input
already has the requested norm. These solutions allow any split
between directions, including a dark arm. Relative phase and both
polarizations may vary. The sum of the two input irradiances equals
squared_norm times the channel irradiance.

Run `python -I tests/jones_forms.py` and
`python benchmarks/jones_forms.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234666915).
Check sensitivity to the Green truncation before using the extrema.
Degenerate eigenvectors may change under small perturbations.

以正向 xy、反向 xy 排列复振幅，采用 16 个输入求四个厄米矩阵。
固定两束辐照度之和，允许分束比和偏振任意变化，甚至一束为零。
极值是最小或最大特征值乘以总平方范数。各量的最优输入不一定
相同，简并特征向量可随微扰改变。另需检验格阶和截断敏感度。

## Fixed arm powers / 固定分束

```python
from os_photonics.jones_split import extrema
result = extrema(matrix=forms["axial_N"], squared_norm=2, forward_fraction=.5)
print(result["maximum"])
```

For unit total norm let p be the prescribed fraction in the forward arm,
B=diag(1−p,1−p,−p,−p). A feasible state gives vᴴ B v=0, so the top
eigenvalue of M−tB bounds its response from above at any real t.
Bisect the slope to minimize the bound. Near a repeated eigenvalue,
diagonalize B within the leading eigenspace and combine opposite
expectations. Renormalize each arm independently for the candidate.
At p=0 or 1 solve the active two-dimensional subproblem. For the
minimum apply the same procedure to −M. Rescale both values to the
requested squared norm.

The result gives outer (dual), achieved, input_xy and signed_gap for
each end. These are floating diagnostics. Compare the absolute gap
and the directly recomputed arm powers and response with application
tolerances. A small negative gap can reflect rounding. Large gaps,
including near an extreme split, leave the optimum unresolved.

Run `python -I tests/jones_split.py` and
`python benchmarks/jones_split.py` for
[the registered checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234702497).

固定正向臂占比 p 后，二次约束的期望为零。减去该约束的任意
实数倍即得移位矩阵，最大特征值给出上界。简并时在领先子空间
内混合两种约束方向，再分别归一两臂，给出可复算输入。最小值用
相反量求得。浮点对偶间隙可能微负，需检查绝对间隙和输入功率；
未满足所需误差时仍未决。

The 160 fixed-split endpoints meet the registered gap, arm-power and
flux limits. All 80 changes between orders meet the drift limits.
At 142.08/532 nm the maximum axial force falls from 2.053e−19 N
to 1.878e−22 N when equal powers are imposed. At 161/488 nm it
changes from 4.792e−19 N to 2.310e−19 N. Both use total squared norm 2.

160 个极值满足间隙、分束和通量要求，80 个格阶变化均达标。
等功率条件在小球例把最大轴力从 2.053e−19 N 降至 1.878e−22 N，
大球例从 4.792e−19 N 降至 2.310e−19 N，差异随几何与波长而变。

## Allowed split interval / 分束区间

Use `os_photonics.jones_split.interval(matrix=forms["axial_N"],
squared_norm=2, forward_fraction=[.49, .51])` for a band of permitted
fractions. For a complex unit input, the joint numerical range of the
forward-arm projector and the response is convex. This is the ordinary
numerical range of their complex combination. If a free maximizer lies
outside the band, the segment to any feasible point crosses the nearer
boundary with at least the feasible response. It suffices to optimize
at that boundary. Apply the same argument to the negative response.
Inspect floating gaps as in the fixed split calculation.

Run `python benchmarks/jones_imbalance.py` for the
[registered drift test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234755703).
It widens the band about 1/2. Both extrema must remain within 5% of
their equal-split values and 3e−22 N. The half-width threshold lies
between 2.2411e−5 and 2.2889e−5 for 142.08/532 nm, and between
3.5715e−4 and 3.5763e−4 for 161/488 nm. The relative limit matters
first in the former case, the absolute limit in the latter. These
numerical brackets describe the extrema over arbitrary polarizations.

前向功率占比落在区间内时，可用联合数值域凸性将自由最优点投向
最近的分束边界并在边界重新优化。以等分为中心逐渐放宽区间，
小球先触及 5% 相对限，大球先触及 3e−22 N 绝对限。此处 stable
只表示允许任意偏振时的极值漂移满足两项要求，不代表动态稳定性。

### Testing a spin-transfer budget / 角动量预算检验

Use `green_jones.spin_budget` for two axial waves of common
laboratory circular spin s, independent of their propagation signs.
Assume a passive object invariant under rotations by 2π/p about z
with p ≥ 3 and a hard order cutoff L. The allowed azimuthal indices
are m = s + kp. Only m = s contributes at |m| = 1. Extinction carries
s times the removed power in angular-frequency-scaled torque units,
so Ω Tz − s Pnet equals the sum of (s−m) times scattered power in
each mode. Its magnitude cannot exceed p floor((L+1)/p) Pother.
Use SI torque and powers with hard errors in the same order, and
vacuum wavelength in nm. Failure excludes the assumed model.
Passing this necessary test leaves feasibility unresolved.

```sh
python benchmarks/jones_shared_gain.py <shutter.jsonl >shared.jsonl
python benchmarks/jones_spin_budget.py <shared.jsonl
```

For the [shared gain ambiguity](jones_table.md), p = 3 and L = 15,
the original 96 checks meet the bound with a peak discrepancy below
1.53e−25 W against the direct modal sum. Each alternative factor 2,
100 and 10000 violates all 96 checks. These algebraic counterexamples
do not establish a physical ambiguity for this shell. No conclusion
follows for unrestricted angular orders or broken symmetry.

两臂取相同实验室圆偏振 s。p 重旋转使 m = s + kp，p ≥ 3 时中心
只含 s。ΩTz − sPnet 等于按 s−m 加权的散射功率，截断至 L 时其
模不超过 p floor((L+1)/p) 倍侧带功率。三重旋转、15 阶下，原 96
项满足必要条件，另三档共用增益反号候选各 96 项均违反。代数
见证未证明该壳存在物理歧义。破坏旋转对称或无限角阶须另判。

### Continuous baseline changes / 连续背景变化

Run `python benchmarks/jones_spin_cone.py <shared.jsonl` for
[the two-parameter test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236259499).
Scale the first ideal probe signal f₀ by 1+x with x ≥ 0 and subtract
y f₀ from each channel's background. Keep main gains 1 through 15
fixed. Then their ideal signals become fᵢ + y f₀/gᵢ. The gain limits
for probe zero and every anchor are linear inequalities in x,y.
Add spin balance for the same twelve inputs, allowing the original
absolute numerical margins. Use rational enclosures of 1/Ω,
nonnegative power and elimination of one variable to project the
resulting half-planes onto each axial response.

Gain limits alone exclude zero on 8/16 held axial responses. The
additional necessary conditions exclude zero on 16/16. The resulting
upper bounds on x are below 1.548e−6 at 142.08/532 nm and 3.391e−6
at 161/488 nm. This excludes sign reversals only within this family
of perturbations. It does not identify the physical device.

令首探针信号乘 1+x，并从每量背景中减去 y 倍原首信号，保持其余
主探针增益固定。对共同增益界与十二态角矩必要条件作有理数
消元，轴力留出排零由 8/16 增到 16/16。两几何的 x 上界分别低于
1.548e−6、3.391e−6。排除反号只限该族，不表明真实器件可辨识。

### Varying all main gains / 放开全部主增益

Run `python benchmarks/jones_gain_cone.py <shared.jsonl`.
Keep the same change in baseline and first signal while allowing
the fifteen other main gains to vary independently by ±7% about
unity. Each gain still applies to all four quantities. Scale ideal
signals by t = 1/(1+x), write b = ty and let uᵢ be the new inverse
gain. The response at probe i is then a linear combination of tuᵢ
and buᵢ. Use the four McCormick inequalities on each product.
They enlarge the candidate set. Numerical linear programming only
suggests nonnegative weights. Recompute the signed margin by rational
arithmetic on the variable box after subtracting weighted inequalities.

On the sixteen held states including repeated schedules, gain limits
alone exclude the opposite sign and zero in eight. Spin conditions
raise this to sixteen. The smallest positive scaled margin exceeds
4.09e−22 N. This test keeps the original noise and assumes a change
of offset proportional to each channel's original first signal.

放开其余十五个主探针增益，四量共用，反演保持原噪声及按原首项
比例改变的常偏。正比例缩放后用双线性乘积外包，再用有理数核验
对偶权重。十六项含重复时间表，增益界单独排零八项，加入角矩
条件后十六项均排零，最小缩放余量超过 4.09e−22 N。

### Returning to the timed readings / 返回逐时刻读数

Run `python benchmarks/jones_gate_cone.py <shutter.jsonl`.
Allow the actual hard error budgets and independent additive drift
functions across observables. The positive first net power difference
and passivity imply D = g₀ − r h₀ > 0, where h is the locally
interpolated reference gain. Multiply the unknown response by D.
For probe i its scaled value is (D/gᵢ) times its corrected difference
plus (r hᵢ/gᵢ) times the first corrected difference. The two ratios
are shared across quantities. Use upper bounds on both ratios to
propagate reading errors. Drop the dependence between interpolated
gains as a relaxation.

With the original ±7% gain uncertainty and 0.875 reference power,
neither the gain relaxation nor adding the twelve spin conditions
excludes zero on any of sixteen held force queries. No incompatible
pair of signs occurs. This removes the preceding fixed-residual
assumption. It does not construct an opposite-sign solution.

用首净功率差正下界和被动性确定首分母 D 为正。每个探针减去
局部插值参考，保留两项比例在四量之间的共享关系，允许原读数
误差与各量独立背景变化。仅增益和另加十二态角矩条件的松弛
均 0/16 排零。此前的定号依赖固定残差等假设，未决也未构成
可行的反号解。

### Rotation together with spin / 旋转与角动量联合

Run `python benchmarks/jones_gate_cone.py --rotation <shutter.jsonl`.
For the threefold shell, both laboratory circular characters are
distinct. Consequently each axial form is unchanged by a common
quarter turn of the commanded fields. Compare the sixteen probes
against their rotated commands, allowing twice each absolute margin.
Keep the unknown residuals and shared ratios from the preceding
relaxation. The known synthetic truth satisfies every relaxed
constraint in all eight schedules.

Rotation alone certifies 3/16 signs. One proposed LP solution failed
numerically and remains unresolved. Adding the twelve spin checks
certifies 16/16 signs without conflict. Each strict margin is checked
with rational weights on the original inequalities. The result depends
on shared gains, the threefold symmetry, the angular cutoff and the
assumed measurement budgets. It does not establish full recovery
of any response matrix.

三重旋转的两个圆偏振表象不同，所以各轴向响应在所有入射场
共同旋转 90° 下不变。十六探针各给出旋转差约束，计双份容差。
八组真值均通过全部松弛约束。仅旋转核验 3/16 定号，含一次
数值求解失败留未决。再加十二态角矩条件，16/16 定号且无冲突。
依赖共用增益、对称性、角阶和假设的读数界，不代表全矩阵恢复。
