# Radially graded sphere / 径向渐变球

```python
from os_photonics import solve
q = solve({"task":"examples"})["radialsphere"]
for n in (16,32,64):
    r = solve(dict(q,steps=n))["result"]["standing"]
    print(n,r["longitudinal_N"],r["absorption_nm2"])
```

Use a nonmagnetic isotropic sphere in vacuum, exp(−iωt), a forward +z
plane wave with unit x electric amplitude at the origin and optional
counter.amplitude [real,imaginary] along −z with the same laboratory
polarization. The sphere centre is the common phase reference.
force_irradiance_W_m2 is forward irradiance. Give source, wavelength_nm
and 1–12 layers in increasing outer_nm. Each starts at the preceding
radius or zero. Specify n as a number or [n,κ]. Optional outer_n sets
a **linear index** ramp within a layer. Adjacent layers may jump.
Keep the first layer constant. Require n≥0.5, 0≤κ≤0.5 and modulus ≤4,
external size kR in [0.05,4], kR max|n+iκ|≤8 and core radius ≥0.001R.

For order l set p=ε for electric and 1 for magnetic multipoles.
Let y be the Riccati radial function. Evolve the continuous state
(u,v)=(y,r y′/p)/r^(l+1) in log radius by fourth-order Runge–Kutta.

    du/d log r = p v − (l+1) u
    dv/d log r = [l(l+1)−ε(kr)²] u/p − l v

Start at 10⁻⁴ of the core radius with (1,(l+1)/p), the leading regular
solution. Match to the outgoing exterior by the two boundary values.
Use steps (16–256, default 32) per unit log radius rounded up and at
least that many per layer. max_order (1–16, default 9) controls the
multipole cutoff separately. Check both. Only radial integration is
independent of [Mie](mie.md). Exterior functions and the standing-wave
momentum reduction are shared. terms gives dimensionless complex a,b.
standing reports signed extinction by beam and cross sections in nm²,
force in N. Loss uses Re(c)−|c|², susceptible to weak-loss cancellation.
Balance is algebraic. It cannot certify radial accuracy.

For the synthetic 70–142 nm shell ramp the force changes from 6.708761
to 6.708779 ×10⁻²⁰ N from 16 to 64 steps. Check `node tests/radialsphere.cjs`
for the homogeneous near-zero force, constant core/shell complex
amplitudes and subdivision of a linear profile. No spatial error
certificate or measured index model.

合成示例在真空中从球心沿半径分层，内核折射率恒定，壳层可在两端
复折射率之间线性变化，层界允许跳变。长度为 nm。两束光以球心为
相位零点，功率截面以正向光强为基准。径向步数和多极截断需分别
加密。外部函数和力的合成共用球多极算法，能量闭合不能证明径向场
精度。极小吸收可能被浮点相消掩盖。

## Local dissipation / 各层吸收

Use layer_absorption_nm2 and layer_absorbed_W in input order for
shell-integrated material loss. Their sum is independent of the
subtraction in standing.absorption_nm2. Compare the signed difference
volume_minus_optical_nm2 while refining. Both calculations share the
same radial field. Neither reports peak density or temperature.

In each mode differentiate the scaled inward flux
−(r/R)^(2l+1) Im(conj(u)v) with respect to log radius. For magnetic
modes the derivative is (r/R)^(2l+1) Im(ε) (kr)² |u|². Electric modes
replace (kr)² |u|² by |v|²+l(l+1)|u/ε|². Integrate these positive
densities with the four stage weights and add the leading regular
core integral below the starting radius. Multiply by kR divided by
the squared magnitude of the exterior matching determinant, then use
the respective two-beam parity weights and 2π(2l+1)/k².

At 64 steps the example returns 1177.565 and 11409.118 nm².
At 1000 W/m² forward these correspond to about 1.178 and 11.409 pW.
The total discrepancy is under 0.000008 nm² for this input.
For weak loss prefer the positive integral and check its refinement.

逐层体积分使用同一径向场的局域耗散密度，按输入次序返回吸收截面和
瓦数。另报与外部功率差法的有符号偏差。两种算法共享径向场，差值
不含全部误差。未假定材料将吸收全部转热，也没有求局域峰值或温升。

## Equal material means / 相同材料均值

Run `python examples/sphere_momentum.py` and read Equal mean radial pair.
In units of the 142.08 nm radius let f(r)=max(0,2r−1). Its volume mean
∫₀¹ 3r² f(r) dr equals 17/32. Use n=1.5+0.01i+d(f−17/32) with
d=±0.001. Opposite profiles have identical means of n and n² because
the linear perturbation averages to zero and its square is unchanged.
The script separately checks both moments by polynomial quadrature.

At 532 nm the counter beam has amplitude i at the centre. For
d=−0.001 and +0.001 the longitudinal forces are +2.375 and −1.644
in units of 10⁻²² N, respectively. The comparison changes steps from
32 to 64 at fixed order 9 and then increases order to 12. These are
observed changes. The homogeneous multipole tail bound does not apply
to a graded profile. The radius was chosen near a cancellation.

两个合成球的体积平均复折射率和介电常数各自相等，内部梯度方向相反。
在相同照明下得到异号合力。该对照说明平均值不能替代径向分布。
离散加密只反映所测数值变化，未给出渐变球的严格误差界。

## Independent shell and angular check / 独立壳层和角积分

After installing the package and optional NumPy and SciPy, run
`python benchmarks/radial_reference.py`. The reference function can
also run alone without Node. It initializes the constant core with
SciPy spherical Bessel functions at half radius. On t = r/R in
[1/2,1], DOP853 advances y and h = (dy/dt)/p directly using
dh/dt = [l(l+1)/t² − ε(kR)²] y/p. At the surface it matches to
j and outgoing j+i y spherical waves. For a single +z wave let u,v
be the dimensionless S1,S2 polynomials in μ = cos θ. Rotating the
other wave about x gives u(μ)+i u(−μ), v(μ)−i v(−μ) in the lab
basis for this case. The constant Legendre coefficients of intensity
and μ times intensity give integrated scattering and first moment.
Subtract scattering from both extinction contributions summed to
recover absorption. Weak absorption can suffer cancellation.

[Fixed protocol](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221374370).
For both equal-mean profiles above at 532 and 633 nm, the largest
complex amplitude difference over 0°, 90°, 180° is below 1e−11.
The two extinction areas, first moment and absorption differ by
less than 6e−7 nm² each and axial forces by less than 1e−30 N.
Both use order 12. These differences do not bound common truncation
or modeling errors. Error columns follow this order, with the maximum
over beams for extinction. The second table prints every candidate,
including failures. Force residuals are JS minus Python.

以 +.001 为合成真值，取三种半径偏移（−.02、0、+.02 nm）和三种
梯度（−.001、0、+.001）。532 nm 力容差 3e−22 N 下 6/9 相容，
其中半径增加 .02 nm 时连反向梯度也相容。留出的 633 nm 力在同一
容差下未排除其中任何一个。532 nm 再要求 90° 复 S1 模差不超过
1e−4 才只剩真值。这要求已知相位和振幅标定。只比较列举的无色散
球体，不证明连续参数唯一性。独立算法仍共享物理方程和多极截断。
[体素反号](https://github.com/JunLin615/os-photonics/issues/903)
仍存在，包括高阶积分六、七格和等价旋转，场与形状误差均需另查。

## Calibrated complex amplitudes / 共同复增益

Use `os_photonics.complex_gain.compare(**case)` or pipe this JSON
to `python -m os_photonics.complex_gain`.

```json
{"source":"synthetic common receiver","gain_center":[1,0],"gain_error":0.01,
 "readings":[{"split":"fit","predicted":[1,0],"observed":[1,0],"error":0.01},
 {"split":"holdout","predicted":[0,1],"observed":[0,1.009],"error":0.002},
 {"split":"holdout","predicted":[0,1],"observed":[0,0.991],"error":0.002}]}
```

Use 2–32 readings, both splits required. Give complex [real, imaginary]
amplitudes in a common convention and units, absolute disk errors in
those units, and one dimensionless gain disk. Each row requires
|gain × predicted − observed| ≤ error. A zero prediction tests the
observed magnitude alone. For nonzero predictions divide out the
prediction to get disks in the gain plane. A nonempty finite disk
intersection contains a center or a pairwise boundary intersection.
Indeed, without an arc endpoint the boundary must be a full circle.
Squared-distance signs at intersections use rational arithmetic on
decimal strings of parsed numbers, including tangencies. Returned gain
examples are approximate floats. This is a small deterministic
feasibility check, with cubic worst-case work per intersection.

fit_gain uses only training rows. independent_fit allows each training
row a different gain within the same prior. Each holdout gain tests
one extra row with training. joint_gain requires all rows at once.
A null witness means exclusion. The example fails jointly although both
held rows pass separately. A surviving gain need not be unique.

[Fixed illumination challenge](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221457374).
Run `python benchmarks/radial_receiver.py` with the same optional
dependencies as above. Each flag is separate from the training force
filter. Allowing |gain−1| ≤ .001 restores all six force-compatible
candidates for 90° S1 and even independently calibrated S1 and S2.
One common gain leaves two. Reversing the relative phase from i to
−i in the held illumination excludes neither. A homogeneous sphere
.02 nm larger survives alongside the synthetic graded truth.

复读数按实部、虚部输入，误差为同单位模长上限。各行共享一个无量纲
复增益，训练行先求交，每个留出行分别与训练集求交，最后全体求交。
示例两条留出各自相容却不能共用标定。球体算例假设同一接收链、
相位基准与偏振归一化，反向照明振幅从 i 改为 −i 仍不能排除大
.02 nm 的均匀球。未计偏振串扰、加性零偏与相位漂移，不能直接用
功率读数代替复振幅。运行 `python tests/complex_gain.py` 检查切点、
零预测和联合矛盾。

## Off-axis receiver / 离轴接收

Set angles_deg to an ordered list of polar angles from 0 to 180 degrees
relative to +z. The default remains [0,90,180]. Each standing.angular
entry gives the driven S1 and S2 in the [Mie convention](mie.md).
These are point amplitudes. The list does not set momentum quadrature.

Run `python benchmarks/radial_angles.py` with NumPy and SciPy.
At 90° the two incident beams give factors 1+z and 1−z for S1 and
S2 respectively, where z is the backward amplitude. Changing i to
−i preserves both magnitudes, explaining the redundant test above.
The [next protocol](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221601155)
keeps z=i and holds out both channels at 45° and 135°. The maximum
complex difference between independent and JS solvers over both
models and all three angles is below 7e−12.

Each of four held readings by itself agrees with the 90° training
constraints for **both** spheres. Jointly only the graded sphere passes.
For predicted a,b and observed u,v, eliminating the common gain g gives

    max(|ga−u|, |gb−v|) ≥ |av−bu| / (|a|+|b|).

For the larger homogeneous sphere the two held S1 readings alone
give 0.000109770, above the fixed 0.0001 limit. This is a lower
bound on required error, independent of the gain prior. The gap is
small. The study assumes no directional gain change or finite aperture.

用 angles_deg 指定相对 +z 的极角列表，返回顺序与输入一致，不影响
力积分。532 nm、反向振幅 i，保持 90° 训练条件不变。留出的 45°
和 135° 两个通道逐一检验都不能排除大 .02 nm 的均匀球，要求各方向
共用复增益后才能排除。两个 S1 读数给出的误差下界仅比预定值高约
9.77e−6，角度、孔径或增益漂移均可能影响结论。这是合成离散反例。

## Finite polar slit / 有限接收角与指向

Set angles_deg to [90,45,135] and slit_half_deg to 0.5 in a
radialsphere request. Each slit must fit within [0°,180°]. Read
standing.slit.angular for mean complex S1 and S2 over each symmetric
polar interval. The original point amplitudes remain in standing.angular.
By default use a coherent meridional receiver with constant electric weight per
degree and a common local polarization convention, with known phase at
the sphere center. This is neither a solid-angle power integral nor an
imaging model. For cutoff L both amplitudes are polynomials of degree
at most L in cos θ. Sample L+1 Chebyshev roots and transform to cosine
harmonics. Averaging multiplies harmonic m by sinc(mh) = sin(mh)/(mh)
for h in radians. standing.slit.cosine contains the filtered coefficients
starting at zero, with the constant term already fully weighted.

```python
from os_photonics.slit_gain import search
from os_photonics import solve
q = solve({"task":"examples"})["radialsphere"]
r = solve(dict(q, angles_deg=[90,45,135], slit_half_deg=.5))["result"]
slit = r["standing"]["slit"]
channels = [dict(angle_deg=row["angle_deg"], channel=key,
                 observed=row[key], error=.0001)
            for row in slit["angular"] for key in ("S1","S2")]
print(search(slit=slit, channels=channels, gain_center=[1,0],
             gain_error=.001, offset_deg=[-.01,.01]))
```

search accepts 1–32 channels. At each offset interval midpoint intersect
the shared gain disks above. Return one compatible offset and an averaged
gain witness if found. To exclude an interval of half-width b radians,
enlarge each residual disk by b (|center|+gain_error) Σ m |coefficient_m|.
The derivative bound covers every pointing in that interval. A failed
relaxation excludes it. Otherwise bisect. If budget (default 512
intervals) runs out, unresolved lists untested intervals. Exclusion
assumes exact coefficients and arithmetic. Floating-point trigonometry,
coefficient and truncation errors are outside this model.

[Protocol](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221659615).
Run `python benchmarks/radial_slit.py`. SciPy fields and a 16-point
Gauss rule agree with JS within 7e−12 at nominal angles. The homogeneous
alternative still fails at zero offset. Allowing ±.01° admits −.0025°
with independent maximum residual 9.609e−5. Allowing ±.1° also admits
−.0015625° at 9.077e−5. An initial disk boundary witness replayed at
.000100000004392, just outside the fixed .0001 criterion. Averaging
feasible gains at the same offsets avoids that boundary here.

指定 slit_half_deg 后按极角均匀平均复振幅。search 在全部通道共享
一个指向零偏与复增益的假设下求相容点，预算不足返回未决。合成半宽
.5° 时，零偏固定为零仍能排除均匀球，允许 ±.01° 后不能排除。
边界解跨算法复算曾略超限，未放宽阈值，改用可行增益的平均值后独立
复算通过。只返回一组见证，不代表零偏唯一或仪器已完成标定。

## Mirrored illumination / 对称照明与角度漂移

Run `python benchmarks/mirrored_slit.py` for the
[preselected test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221919331).
A search channel may override slit with a second solution at the
same slit width. All channels still share one gain and offset. Keep
the preceding synthetic half-degree receiver and allow ±.1° common
pointing error. Train on 90°, 45°, 135° with backward amplitude +i.
Hold out 45°, 135° with −i. Both spheres pass training. With the held
rows, only the graded one passes. This differs from the redundant
90° test because the response varies between the mirrored angles.

Use `os_photonics.slit_gain.mirrored_floor` for a separate necessary
error bound. Give the +i slit, channel S1 or S2 and two pairs. Each
contains angle_deg, direct (+i measurement there) and mirror (−i at
180° minus that angle). Each measurement is a complex pair. Give
gain_cap on the modulus, offset_limit_deg on either absolute offset
and drift_deg on their absolute difference (default zero).

Multiply the mirrored S1 by i or S2 by −i to reproduce the direct
model at the reflected angle. Averaging each aligned pair cancels
first-order motion for equal offsets. For harmonics c_m cos(mθ),
common motion of at most h radians changes the average by at most
h² Σ m² |c_m cos(mθ)| / 2. A difference d between offsets adds at
most d Σ m |c_m| / 2 by moving just the reflected sample. Multiply
by gain_cap and subtract these allowances inside the two-reading
elimination above. Floating-point arithmetic and field error are
outside the bound.

For the uniform alternative, S1 alone requires at least .000108317
at zero drift, above .0001. As a sensitivity check, permitting .001°
drift drops this lower bound below the threshold, leaving the bound
inconclusive. With independent offsets −.0015625° and +.0015625°,
the original training gain replays with maximum errors .00009077
and .00009069 in the independent integrator. Thus pointing stability
between exposures matters even with shared gain.

两次照明分别取反向振幅 +i 与 −i，对应接收角 θ 与 180°−θ。相位对齐
后平均可消去共同指向偏移的一阶项。假设两次读数共用标定与指向零偏，
均匀球被排除。若允许各次独立偏移，即使不改变训练增益也有相容反例。
下界低于阈值本身不能证明相容。此检验仍依赖相干场、对称狭缝和精确
相位切换，不代表实测结果。

## Continuous training parameters / 连续训练参数

Run `python benchmarks/radial_prediction.py` with NumPy and SciPy.
This replays the [saved parameters](https://github.com/JunLin615/os-photonics/commit/31b847683ffb639b24bf88a382d75b27c07f7dfa)
of a homogeneous sphere against the synthetic graded truth. To repeat
the local search without changing that file use
`python benchmarks/radial_prediction.py --fit`. It uses only 532 nm,
two tangent approximations with centered differences, and SLSQP to
minimize the maximum normalized residual. Solver versions may return
different local candidates. The nonlinear replay checks the actual errors.

[Protocol](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8221993653).
Use the same slit channels and one offset as in the mirrored test,
plus +i axial force. Six saved coordinates lie in [−1,1]. Multiply by
(.02 nm, .0001, .0001, .001, .001, .1°) and add to (142.08 nm, 1.5,
.01, 1, 0, 0°) for radius, real and imaginary index, real and imaginary
gain, and offset. The two gain coordinates together lie in a unit disk.
No wavelength dependence or new calibration on the held data.

At 532 nm an index near 1.50001993+.01004836i and R=142.10 nm match
all ten complex observations to 8.56e−5 and force to 1.13e−23 N.
At 488 nm **eight of ten** amplitudes exceed .0001, with a maximum
of .00028105. The force still passes at 7.24e−24 N versus a 3e−22 N
limit. Read pairs S1,S2 for +i at 90°,45°,135°, then −i at 45°,135°.
Both models agree with separate integration to 1.22e−11 in calibrated
amplitude and 1.06e−30 N in force.

半径与材料折射率允许连续偏差后，存在通过全部 532 nm 训练读数的
均匀球。参数先固定并推送，488 nm 不再拟合。复振幅仅两项通过，
力仍达标。此结论只排除该候选，尚不能排除其余相容候选或证明梯度
唯一。无色散和跨波长共用增益及指向均为合成假设。

## After the holdout / 留出后的连续族检验

Run `python benchmarks/radial_family.py` for a **post hoc** test of the
whole homogeneous family above. Keep the synthetic Python observations
fixed. The 488 nm amplitudes alone require a maximum residual of at
least .0001121 under the model, above .0001. Jointly with 532 nm the
lower bound is .0001293. The 532 nm floor .0000690 alone is inconclusive,
consistent with the previous matching example. No force constraint is
needed for these exclusions. The result does not prove uniqueness among
nonuniform spheres or verify the accuracy of the synthetic data.

Use [affine Mie coefficients](mie.md) on a disk of radius √2 × .0001
for index variation and retain the square box for the linear terms.
Convert each angular polynomial to a cosine series and average with
the slit sinc factor. Taylor-expand the pointing offset to first order.
Each harmonic m contributes at most m²h²/2 times its absolute coefficient
to the angular remainder for h=.1° in radians. Include all products of
variations, the gain disk and the omitted-order bound. For model
p+Gx+e with six real coordinates |x_j|≤1 and |e_i|≤E_i, any complex
row w with Σ |w_i|=1 yields this lower bound against readings y,

    Re[w(y−p)] − Σ_j |Re[(wG)_j]| − Σ_i |w_i| E_i.

Search 16 projection directions per reading using a linear program.
Recompute the inequality with actual weights and their norm. Optimality
of the returned weights is unnecessary. Independent integrations at
16 geometric/material/pointing corners times four gains per wavelength
use less than 40% of the respective complex remainder bounds. This
spot check does not bound floating-point error, which is excluded.

事后对全部有界均匀球做联合排除。允许原范围内半径、复折射率、增益
与共同角度偏移同时变化，488 nm 单独已给出超限下界。真值是固定的
合成复数读数，不是新实验。用线性规划找投影，重算投影不等式即可，
无需假设搜索最优。界不计浮点舍入，也不能排除其他渐变模型。

## Local visibility from loss / 由吸收约束局部可见度

Use `os_photonics.contrast_bound.bound(**request)` or pipe to
`python -m os_photonics.contrast_bound`.

```json
{"source":"synthetic upper limits","wavelength_nm":488,"direct_nm2":12,
 "reciprocal_nm2":6,"relative_contrast":0.1,"gain_cap":1,"required_change":0.0001}
```

Take a finite isotropic reciprocal nonmagnetic scatterer in vacuum,
exp(−iωt). Keep shape and incident waves fixed. In the changed region
D require positive reference loss η=Im ε₀ in relative permittivity.
Both structures are passive. Supply an upper bound a on
ess sup_D |ε₁−ε₀|/η. This is relative_contrast. Use reference
absorption cross section upper bounds A,B **in D**, in nm². For A
use the actual illumination normalized to unit forward field. For B
use a unit plane wave incident from the receiver in its reciprocal
polarization. The formula assumes one complex far-field component
with the dimensionless S normalization. For a uniform coherent
angular average use an upper bound valid for every receiver direction.

Write E₀,E₁ for the direct solutions and F₀ for the reciprocal one.
The outgoing difference field in the reference medium is driven by
(ε₁−ε₀)E₁. Material dissipation is no greater than work from this
source since outgoing radiation is nonnegative. Cauchy–Schwarz in
the η-weighted L² norm on D gives

    ||E₁−E₀|| ≤ a ||E₁||,    ||E₁|| ≤ ||E₀||/(1−a)  for a<1.

Lorentz reciprocity gives |ΔS| = k³/(4π) times the absolute integral
of F₀·(ε₁−ε₀)E₁. As A and B bound k times the squared reference norms,
the calibrated change is at most

    scale × a/(1−a),   scale = gain_cap × k² sqrt(AB)/(4π).

Return unresolved for a≥1. Conversely a required change d>0 implies
a≥d/(scale+d) even if a≥1. This is a necessary contrast, not an
estimate of the profile. Use the same gain for both predictions.

Run `python benchmarks/local_contrast.py` with optional NumPy and SciPy.
At 488 nm with the previous +i illumination, a +.001 index change
within 10% of the radius changes sampled amplitudes by up to 9.36e−6,
with estimated bound 1.06e−5. At 25% the corresponding values are
1.38e−4 and 1.70e−4. The synthetic reference loss integrals use the
radial solver. The changed field uses separate coated-sphere matching.
No error certificate on these input integrals.

For a conservative whole-sphere cap, sphere_absorption uses each
[coefficient disk](mie.md), Re c−|c|²=1/4−|c−1/2|², the same
coefficient tail majorant and (1+|z|)² for either illumination parity.
Run `python benchmarks/radial_family.py`. At 488 nm A≤21223 and
B≤5306 nm². Closing the excess over .0001 requires at least 8.68e−5
loss-relative contrast somewhere inside **each candidate**. This weak
lower bound assumes the fixed synthetic readings and exact arithmetic.

只允许在有正损耗的区域内改变介电常数。输入参考体在该区域内的
正向及互易照明吸收截面上界。相对反差是介电常数变化模长除以参考
介电常数虚部的上确界。正向计算在反差达到一时未决，反推所得只是
必要下界。小核算例沿用球心相位和正向场归一化，参考损耗积分仍含
离散误差。不能由此确定扰动的径向形状、符号或位置。

[Finite-surface flux](vacuum_stress.md) reconstructs the exterior
fields for an independent pressure check. 另可用近场应力复核受力。

## Replay a fixed slit receiver / 固定狭缝接收复算

```sh
python -m os_photonics --python-example slit_replay | python -m os_photonics.slit_replay
```

Use `os_photonics.slit_replay.replay(**request)` with the same input and Node.
Retain the request. All exposures share one nondispersive profile, gain
(in a disk about gain_center of radius gain_error), forward irradiance
and angular half width. Each exposure supplies a unique id, fit or holdout
label, wavelength, complex backward amplitude and signed drift. Add
offset_deg and drift_deg to each nominal polar angle. Absolute shifts
including the base are limited by offset_limit_deg. The full span including
the base is limited by drift_limit_deg. No parameter is selected here.
Each S1 and S2 is a dimensionless complex slit average in the convention
above, multiplied by gain before comparison. Optional force_N is signed
along +z and unaffected by receiver settings. Each component and force
counts once. passed counts raw inclusive comparisons. status uses a separate
nonnegative margin on the final difference. A disk wholly inside its error
budget is within, a disjoint disk outside, overlap at the boundary unresolved.
Margins are supplied assumptions, with no automated convergence claim.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_replay.py` with SciPy
and NumPy for the [registered study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222624464).
Use --example to regenerate the two original wavelengths. The frozen uniform
candidate fits 10/10 synthetic amplitudes at 532 nm. Only 2/10 at 488,
0/10 at 405, 7/10 at 594 and 8/10 at 780 nm pass. All five forces pass.
The margins change no decisions. Independent propagation and slit quadrature
differ from the engine by at most 6.45e−11 in amplitude and 3.34e−30 N
for these inputs. This checks a single candidate.

安装入口共用无色散球层、复增益和狭缝半宽。名义极角加固定偏移和各次漂移，
同时约束绝对偏移和含基准在内的最大差。fit 与 holdout 仅标明来源，均不重拟合。
每个复分量以模差比较，力沿 +z，单位 N，独立于接收增益。通过数按原始
闭阈值统计，另用调用者指定的数值余量判断稳定性。上述合成例五项力均通过，
四个留出波长的振幅均有超限，不能据此排除其他均匀球或断定梯度唯一。

### Fit a shared receiver / 共用接收标定

```python
from os_photonics.utilities import guide
from os_photonics.slit_fit import fit
from os_photonics.slit_replay import replay
result = fit(**guide("slit_fit")["example"])
if "witness" in result:
    print(replay(**result["witness"]))
```

Or pipe `python -m os_photonics --python-example slit_fit` to
`python -m os_photonics.slit_fit`. Supply 1–16 S1/S2 pairs total.
Only fit rows with zero drift and no force are accepted. All wavelengths
share one receiver and radial profile. The full pointing interval must
keep every slit inside [0°,180°]. The search described above uses the
raw amplitude budget. Exclusion concerns this finite series at that
budget. A witness must also pass direct replay including amplitude_margin.
If that first point is marginal, or budget (default 512 boxes) is exhausted,
status is unresolved. Save the returned witness before adding new exposures.
Set force budgets explicitly if later testing forces.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222693189)
with `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_transfer.py` uses
only 532 nm +i calibration on a fixed 142.10 nm uniform sphere.
At −0.0015625° common offset, 7/10, 2/10 and 1/10 amplitudes pass at
532, 488 and 405 nm. Reversing the offset for −i gives 10/10, 2/10
and 2/10. Independent field discrepancies stay below 2.19e−10.
The six calibration amplitudes count toward the first ten.

仅以 1–16 对复振幅拟合，拒绝混入留出、力或漂移。各波长共用增益和指向。
搜索用原始误差，首个见证再按余量复核，边界不稳或耗尽预算时报告未决。
先保存见证，再加入新观测。合成例的反向偏移能解释原波长，却不能通过
另外两波长的全部留出。尚未排除其他指向、增益或材料。

### Weighted exclusion of a uniform family / 加权排除均匀球族

```sh
python -m os_photonics --python-example slit_family | python -m os_photonics.slit_family
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_family.py
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_family.py --check
```

Use `os_photonics.slit_family.bound(**request)` with Node. The optional
weight search and independent check need NumPy and SciPy. Supply a single
vacuum wavelength, common radius interval (radius_nm ± radius_error_nm),
passive complex index disk (n, index_radius), and the [Mie](mie.md)
coefficient range settings. Each group shares one complex gain within
gain_error of 1 and one signed pointing error within ±offset_limit_deg.
Use separate labels for independent settings. Each row gives the backward
amplitude counter, nominal polar angle, S1 or S2, complex observed value
and a complex weight. All pairs use [real,imaginary]. Angles use degrees.

Normalize weights by the sum of their moduli. Project the observed minus
nominal fields as Re Σ w(y−c), without conjugation. This cannot exceed
the maximum residual plus model variation. To bound variation, interpolate
the angular recurrence at cosine roots, apply the slit sinc and expand
each cosine in pointing. Bound the second-order term by half the squared
harmonic phase shift. Retain each first derivative and bound products of
changes by absolute values, including gain times field variation. Add
the Mie coefficient and angular tail remainders. After summing projected
derivatives sharing one parameter, subtract the absolute real part for
a real interval and modulus for a complex disk. Subtract the weighted
remainders and caller margin. A lower bound above error excludes this
family under these assumptions. Otherwise the result is unresolved.
Floating point arithmetic is not outward rounded.

[Post hoc study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222761998).
Only 405 nm excludes at 0.0001 after a 1e−7 margin. With one group per
illumination the lower bound is 0.00034504. With independent groups per
angle it is 0.00010697, using only +i at 90° and −i at 45°. The installed
example keeps those four components. Separating S1 and S2 too leaves this
projection unresolved. The 24-node, order-15 independent check at sampled
radius, index, offset and gain extremes uses at most 25.13% of the
remainder. It samples the enclosure and cannot certify roundoff.

每波长独立检查一个均匀球族。各组共用增益与指向，半径和复折射率对所有
组共用。复权重按模之和归一，乘积不取共轭。投影差扣除各参数可解释的
最大变化、余项与指定余量，得到最大振幅残差下界。仅 405 nm 在逐角分组
下仍能排除此族，532、488、594、780 nm 未决。权重由事后分析选出，不能
当作新留出验证。未作向外舍入，未证明梯度唯一，也不含实测噪声。

### Transfer weights without seeing the target / 不读取目标的权重迁移

Supply optional nonnegative observation_error (additive disk on each
observed amplitude), differential_gain (disk about one multiplying each
group prediction independently) and differential_offset_deg (extra symmetric
angle interval per component). Defaults are zero. Expand the angular
remainder over the sum of the two pointing limits. Sum shared signed
slopes before taking absolute values and charge independent slopes separately.
The multiplicative perturbation uses the full field cap including remainders.

Use `transport(**settings, design=rows)` in os_photonics.slit_family or
pipe that input including design to the same module. Keep only wavelength_nm,
radius_nm, n, max_order, radius_error_nm, index_radius, slit_half_deg and
offset_limit_deg in settings. Use reading rows with observed removed.
Replace each weight in order with the returned pair before measuring.
Two passes of real Gram–Schmidt project the initial complex vector away
from the group pointing and complex index derivatives. Near-dependent
normals below relative 1e−12 are skipped. A vanishing result is unresolved.
Always call bound on the actual weights. It charges remaining first-order
terms, gain, radius and nonlinear changes even if the projection is inaccurate.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_band.py` and repeat
with --transport. Both compare 12 orders and 16 slit nodes with 15 orders
and 24 nodes, changing synthetic targets by less than 3e−15. The second
budget adds 2e−6 observation, 1e−6 gain and 0.00002° differential pointing
errors. Both budgets give the same counts.

| Prespecified synthetic check | Excludes | Unresolved wavelengths (nm) |
| --- | ---: | --- |
| [Fixed 405 nm weights](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222831678) | 0/4 | 395, 400, 410, 415 |
| Transport on these same lines, retrospective | 2/4 | 410, 415 |
| [Transport to new lines](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222850239) | 2/4 | 420, 425 |

新增三项独立误差默认零，分别作用于复观测、分组增益后的振幅和实际指向。
迁移只用初始权重、几何与均匀族模型，去掉分组指向和折射率的一阶变化方向。
须用实际权重再算下界。固定权重留出为 0/4，迁移后旧数据回放和新留出
各 2/4，均未达整组要求。新留出在扩展预算下 385、390 nm 下界分别为
0.00022322、0.00020630，420、425 nm 为零。零下界不能证明存在相容解。

### Paired polarization design / 成对偏振设计

```sh
python -m os_photonics --python-example slit_pairs | python -m os_photonics.slit_pairs
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_pairs.py
```

Use `os_photonics.slit_pairs.directions(**request)`. The geometry and
uniform family follow slit_family. Supply pairs of counter and nominal
angle_deg. Each produces weights in S1,S2 order. For nominal complex
fields (x,y), start from (y,−x) normalized by |x|+|y|. Their dot product
without conjugation vanishes for any common gain. Rotate the weights
so their dot product with the pointing derivative is imaginary. Take
the real projection. If the derivative projection vanishes use the
initial direction. If both fields vanish the pair is unresolved.
Real mixtures of these directions preserve first-order cancellation.
The index entry is a complex coefficient to multiply by a unit disk
variable before taking the real part. Radius is a real coefficient
for a normalized interval. Always pass the final weighted observations
through slit_family.bound to account for nonlinear and differential terms.

The [synthetic design](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222894274)
uses simulated gradient 0.001, ±i and 15° increments. A linear program
selects up to four pairs using a box around the complex index disk.
A separate radial solver supplies observations after selection.
The smaller 0.0008 gradient tests sensitivity to a design mismatch.
Neither comparison is a measurement.

按每个角度的均匀球标称复振幅构造权重，使共用增益项为零，并把指向
一阶变化转到虚轴后取实部。全零场未决。混合权重应为实数，最终仍须
用实际读数复算下界。程序以引擎模拟设计，独立径向传播作数值对照。

Both gradients exclude **0/4** at 430, 435, 440 and 445 nm. The largest
lower bound among these lines is 0.00002259, below 0.0001. The 420 and
425 nm diagnostics are also unresolved. All solver differences stay
below 4.78e−11 in this check. 两种梯度均未通过整组要求，数值对照
吻合并不能证明可区分，亦未构造出相容解。

### Search both sides of the comparison / 同时寻找相容解和排除证据

```python
from os_photonics.utilities import guide
from os_photonics.slit_solve import compare, check
q = guide("slit_family")["example"]
for row in q["readings"]:
    del row["weight"]
r = compare(study=q)
if "candidate" in r:
    print(check(study=q,candidate=r["candidate"]))
print(r["status"])
```

Pass the same keyword object as JSON on stdin to
`python -m os_photonics.slit_solve`. Search needs NumPy, SciPy with
HiGHS and Node. Candidate replay uses just Python and Node. Use 1–64
unweighted complex readings and [real,imaginary] for n. A candidate
specifies radius_nm, n and a groups object with gain and offset_deg per
label. Every setting must be within its original prior.

The LP fits the linear model with polygonal residuals, index and gain
disks (phases 8–128, default 32). The fitted point and dual multipliers
only propose a witness and weights. The direct 256-step radial solve
checks all components at the candidate with differential and observational
perturbations set to zero. Its maximum residual plus margin at or below
error gives not_excluded. The independent projection calculation uses
the entire uncertainty set including perturbations and subtracts margin.
A lower bound strictly above error gives excluded. Otherwise the result
can remain unresolved. Numerical margins require separate justification.

[Retrospective comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8222960843)
with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_solve.py`.
Both gradients and both sets of angles at 430, 435, 440 and 445 nm
give concrete uniform witnesses in all 16 trials. With gradient 0.001,
even 22 pairs have upper residuals 7.916, 6.321, 5.122 and 3.983 ×10⁻⁵
or less. Independent radial replay differs by less than 1.29e−10.
Each wavelength and angle set is a separate experiment. These are
amplitude-only checks with independent calibration per pair.

输入同上但去掉权重。线性规划仅提议候选与投影，最终用实际非线性
响应检查候选、用全误差包络检查排除。各角的两个偏振分量共用校准。
事后两种梯度、四个波长、两种角度集合共 16 次均找到相容解。
各波长分别求解，未要求共用半径或光谱模型，未用力作为约束。

### Separate gain and pointing groups / 增益与指向分组

Supply optional gain_links and offset_links to slit_family.bound or in
the slit_solve study. Each map must assign every observed group to a
nonempty string. An omitted or null map uses the original labels.
Example for a shared gain with distinct pointing for groups A and B
is `gain_links={"A":"one","B":"one"}`. Map namespaces are independent.
The direct checker requires identical values on linked groups. The
projection combines terms by parameter before charging their absolute
support. Independent component perturbations still apply separately.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_links.py`
for the [registered synthetic check](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223042186).
Each line has 22 pairs and a separate uniform family. A common setting
spans both illuminations. Per-pair settings keep S1 and S2 together.

| Gain | Pointing | 430 nm diagnostic | 450 nm | 455 nm | 460 nm |
| --- | --- | --- | --- | --- | --- |
| Per pair | Per pair | Witness | Witness | Witness | Witness |
| Per pair | Common | Excluded | Unresolved | Witness | Witness |
| Common | Per pair | Excluded | Unresolved | Unresolved | Unresolved |
| Common | Common | Excluded | Excluded | Excluded | Excluded |

Only the last configuration excludes on all three new lines, with
lower bounds 0.00022726, 0.00020760 and 0.00019024. Candidate discrepancies
against the independent solver stay below 1.29e−10. The expectation
that shared gain alone would suffice did not pass.

增益和指向各用一张完整映射表。省略时沿用原组名。两者都共用时三条
新线均能排除指定均匀球族，仅共用增益三条未决。两者均按角度和照明
单独设置时三条都有相容见证。上述结论限于合成输入和指定误差。

### Shared multipole errors / 共用多极误差

Set correlated=true on slit_family.bound or slit_solve.compare (outside
study). Use the smaller of the original and directional remainder bounds.
For each electric or magnetic multipole a single coefficient defect affects
all angles and both polarizations. Sum its complex multipliers before
charging the disk radius. For pointing, separate the quadratic coefficient
of each shared shift. Its square is nonnegative, so only the positive
part of the signed sum contributes to the upper support. Keep the mixed
radius and index terms grouped by shift and gain products grouped by
their common parameters. Bound independent drift products, the cubic
Taylor remainder, the angular tail and gain times all higher terms by
absolute values. This only bounds the signed projection in use.

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_remainder.py`
and repeat with --sample. [Retrospective check](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223100641)
with unchanged projection weights and budgets. Shared gain alone now
gives 0.00011220, 0.00010087 and 0.00009061 at 450, 455 and 460 nm.
The last is unresolved. Shared pointing alone still leaves 450 nm
unresolved. The original registered outcome stands.

对同一球体的各读数，先合并每个多极系数的复误差乘子，再扣误差。
共用指向偏移的平方非负，按投影后正部扣除。仅对此带符号投影有效。
沿用原权重和预算，事后仅共用增益时前两条可排除，第三条仍未决。

At 455 nm, 128 combinations of sampled disk boundaries and pointing
extremes give a maximum signed nonlinear residual 3.695e−6 versus
the 9.5571e−6 analytical allowance. These independent order-15 and
24-node samples cannot certify the entire set. 455 nm 仅做离散抽查，
不能替代全域证明或舍入误差分析。

### Same observations, opposite force / 相同观测下的反向力

```sh
python -m os_photonics --python-example slit_force | python -m os_photonics.slit_force
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_force.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_force.py --seek
```

The installed JSON replay needs Node and Python. It freezes the
counterexample so LP and SciPy versions cannot change it. Run the
benchmark with --export to regenerate a proposal with NumPy and SciPy.
The [original amplitude-only search](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223160168)
returned compatible forces of the same sign in all eight trials.
The [additional sign search](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223195787)
found one reversal among these eight, for gradient +0.001, independent
angles and illuminations, shared gain and pointing within each S1/S2 pair.
The other searches are inconclusive.

Use `os_photonics.slit_force.assess(**request)` with a slit_solve study,
a uniform candidate, profile layers, backward amplitude counter for the
force trial and forward irradiance_W_m2. The supplied profile uses unit
gain and nominal angles. Both models must fit every complex observation
plus study.margin within study.error, and their axial forces must each
be within force_error_N of force_N including force_margin_N. Opposite
signs must survive that margin. The [omitted orders](radial_tail.md)
must fit inside the margins too. Only then is status opposite_witness.
Radial steps, inputs and floating point still need separate justification.
With no candidate, supply minimum_magnitude_N for the approximate search
or call seek. The search uses a central difference force constraint on
the uniform family. This guides proposal generation only. The final
nonlinear replay uses the original budgets, including the sign margin.

At 532 nm, 1000 W/m² forward and +i backward, the nominal 142.08 nm
graded sphere gives −1.6444084e−22 N. The uniform sphere of radius
142.07811316 nm and index 1.50009028+0.00989124i gives +9.99028e−24 N.
The force tolerance is 3e−22 N. The largest of 44 uniform amplitude
errors plus margin is 5.989e−5 against 1e−4. This is an ambiguity
even between two radial models, separate from voxel sign errors.

安装示例固定两组参数和全部合成读数，无需优化器即可复算。只按振幅
寻找的首批八组候选均与目标同号，事后另加线性化力约束寻找反例，得到
一组通过原非线性判据的反号见证。两球均满足同一振幅与力观测预算。
按照明和角度分别标定，同角两偏振共用设置。多极尾项小于给定余量，
不含步长、初值和浮点误差。此例揭示反演歧义，未解决体素离散反号。

### Infer force direction from slit readings / 由振幅约束力方向

```sh
python -m os_photonics --python-example slit_direction | python -m os_photonics.slit_direction
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_direction.py
```

Use `os_photonics.slit_direction.interval(**request)`. Supply a weighted
slit_family study and the desired force illumination (complex counter,
forward irradiance_W_m2). No force measurement enters. An excluded study
has no candidate in this family. A bounded conditional_N encloses signed
axial forces of any surviving uniform candidates in newtons. It does
not establish existence. A zero-crossing interval leaves sign unresolved.

Let x be the normalized real radius displacement and u the normalized
complex index displacement, both of magnitude at most one. Keep the
signed radius and index slopes of the projected fields. After deducting
the reading tolerance, margin and all other variations, a compatible
sphere must satisfy p x + Re(q u) ≥ b. Expand extinction minus axial
recoil as c + r x + Re(d u) with absolute remainder e. In the recoil,
differentiate each adjacent-order and electric-magnetic product, collect
the linear coefficient defects, then bound quadratic changes by products
of full widths. In units of 4π/k² the retained scattered power is bounded
by S from the coefficient disks. For omitted amplitude cap T on both
channels, the omitted first moment costs at most 2T√S+T² by Cauchy–Schwarz.
Add the signed extinction error bound (1+|counter|)T.

For every λ≥0, an upper bound is
c + |r+λp| + |d+λq| − λb + e. Apply the same operation to the negated
force for the lower limit. The search includes λ=0, so its accuracy
affects tightness. It uses floating point without directed rounding.

[Retrospective 532 nm study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223297065).
In units of 1e−22 N the prior spans −2.55835 to +3.29019. With separate
gain and pointing for every pair the upper limit is +0.70034, consistent
with the positive witness. With shared pointing only, shared gain only,
or both shared, the respective upper limits are −0.10868, −0.26088
and −1.27312 (rounded). The shared-pointing projection uses just S1 and
S2 at 90° under ±i. Those four terms are frozen in the installed example.
Independent sampled force deviations from the affine model reach
1.555e−25 N against an allowance of 3.738e−24 N.

将复振幅读数约束投影到半径和复折射率变化上，再与轴力的一阶展开合并，
保留多极余项。未使用力读数。只共用指向时，±i 照明下 90° 的四个复分量
即可使此均匀球族的条件轴力上界为负。各角独立标定时仍跨零。权重来自
事后分析。条件界不能保证存在相容候选，也不能推广到任意径向分布。

### Common counter-beam phase / 反向光共用零偏

In slit_direction supply common_phase_deg from 0 to 90. A positive
limit requires the force counter to be +i or −i. Each slit counter and
the force counter acquire the same phase error. At equal intensities
only Im(counter) contributes to the signed extinction and axial first
moment. Multiply the nominal force by the cosine of the error. For
amplitudes, sum the projected phase derivatives of the reversed beam
before charging the phase interval. Bound the exponential remainder
by half the squared phase in radians. Include its first-order change
times the entire reverse-field variation including differential errors.
phase_cost reports the amount charged to the projection.

[Registered numerical test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223365347)
with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python benchmarks/slit_phase.py`.
With fixed 90° weights, nominal upper forces for ±0.001°, ±0.01° and
±0.1° are −1.048e−23, −6.978e−24 and +2.853e−23 N. The last interval
crosses zero. With ±0.01° allowed, independent synthetic observations
at +0.005° and −0.007° yield upper forces −5.204e−24 and −9.461e−24 N.
Both have uniform witnesses when replayed at the generating offset,
with amplitude solver differences below 1.23e−11. This checks existence.
The bound itself receives no generating offset.

允许所有反向光共用有界相位零偏。力读出要求标称反向振幅为 ±i。
保持四个投影权重，±0.01° 预算下两组新合成振幅均能限制指定均匀球族
的力方向，且另有相容见证。±0.1° 预算下标称读数仍未决。未包含相对
光强漂移或实测标定。

### Count a preselected projection / 固定投影的光子计数

```sh
python -m os_photonics --python-example slit_counts | python -m os_photonics.slit_counts
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_counts.py
```

Use `os_photonics.slit_counts.infer(**request)` with the same input.
Replace observed on every weighted row with frame. For dimensionless
signal y and known positive real reference R, give four [plus,minus]
counts in order 0, π/2, π, 3π/2. Means must be
N |y ± R exp(iθ)|²/2 + dark± with N=events_per_unit, a known conversion
for each equal-duration frame. Require independent Poisson counts,
unsaturated linear detection (0–10¹⁵ events per port), stationary signal,
equal known conversion on both ports, exact phase steps and constant dark
means. Opposite-step differences of port differences divided by 4RN
estimate real and imaginary parts. Constant unequal dark means cancel.

For counts alone call project with source, channels (each frame plus
its weight), alpha, stationary and independent_poisson. Normalize complex
weights by the sum of their moduli. The projected statistic is the real
part of the sum of products without conjugation. Choose all weights,
frames and exposures before observation. For m channels, invert the
one-sided Poisson Chernoff bound on each total count with risk α/(2m).
If U is that upper mean, each quadrature uses expected count at most
U/2 because two-port sums have equal means across steps. Sum
|w/(4RN)|² U/2 to obtain V. Let b be the maximum absolute single-event
coefficient. For t = log(4/α) use radius √(2Vt)+bt/3. The centered
Poisson sum has log MGF at most λ²Vtrue/[2(1−|λ|b/3)] by the exponential
series. Combine its two tails at the true variance with the variance
upper bounds by a union bound. No independence between estimates and
variance bounds is needed. Only the single projection receives this
confidence statement. The amplitudes are point estimates. No coverage
conditional on reaching a sign decision is claimed.

[Fixed synthetic trials](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223419149).
The three exposures share family risk 0.05 within each of two experiments.
At N=10⁹ both signs remain unresolved. At 10¹¹ and 10¹² both experiments
give negative upper forces, with all six projected intervals covering
their generated targets. The second experiment uses seed 9031066 and
+0.005° common illumination offset with ±0.01° allowed. Use --export to
regenerate the installed first experiment at 10¹². These idealized totals
are synthetic and imply no equipment capability.

四步参考相移双端计数，臂间偏置稳定时两端不同暗均值可消去。误差只覆盖
预先选定的一个实投影，不能把返回的各复数当作同时置信区间。两组各三档
合成抽样分别分配 0.05 风险，每单位功率 10⁹ 事件时均未决，10¹¹ 和
10¹² 两档均判负。反向光的共用相位零偏与干涉参考相移误差不同，此处
假设后者为零。

### Unequal port efficiencies / 双端响应不等

Optional calibration in slit_counts.infer contains labels (one nonempty
string per reading), mean_gain_error in [0,1) and reference_zero_deg
in [0,180]. The four step spacings must still be exact. Multiply each
port's optical mean by a positive response constant across steps. Their
average G must lie within mean_gain_error of one. A reference phase
offset δ in the allowed symmetric interval applies to all four steps.
Equal labels share G and δ. These labels are separate from the receiver
groups in the sphere model.

Opposite steps swap the optical powers. Subtraction leaves the mean
response, so the estimated complex field has expectation G exp(−iδ)y.
Although the total mean now varies with phase, **each opposite pair**
still contributes half the expected total count. For each calibration
block apply project to its weights and to −i times its weights with
equal shares of the family risk. Rotate every corner of the resulting
rectangle, evaluating endpoints and stationary directions, divide by
the positive gain range and sum using the block weight norms. The counts
radius covers both corrected endpoints around the uncorrected estimate.
The standalone calibrated function accepts project inputs plus calibration.
Each block needs nonzero weight and α/(twice the block count) ≥ 1e−12.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223482608)
with `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_calibration.py`.
Responses 1.04 and 0.96, reference +0.01°, allowed mean error 1% and
zero error ±0.02°. With shared calibration both 10¹¹ and 10¹² cover the
true projection and give negative force upper limits (−7.71e−24 and
−8.34e−24 N). Independent calibration leaves both signs unresolved.
Risk 0.05 is split across both budgets and both calibration assumptions.
The uncorrected control is descriptive only.

每路光电响应可不同，但四步期间须恒定。对置相位交换两端功率，差分后仅
剩平均响应。相同标签共用平均响应和参考零偏，按组分配风险，复投影区间
旋转后再除以正增益。不能用于相移间距误差、响应漂移或饱和。合成两档
共用校准时均通过方向判据，允许四路独立校准时均未决。

### Counter-beam amplitude imbalance / 反向振幅失配

Both slit_direction and slit_counts accept common_amplitude_error A in
[0,1), default zero. Multiply every counter amplitude including the force
trial by (1+a) exp(iφ), |a| ≤ A and |φ| ≤ common_phase_deg converted to
radians. For a nonzero allowance use nominal force counter ±i. This is
an electric amplitude tolerance. The power ratio is (1+a)².

Write F₀ for the forward-only force and Fq for nominal quadrature force.
The exact signed force becomes

    [1−(1+a)²] F₀ + (1+a) cos(φ) Fq.

The same normalized a enters the slit projection and the force. Retain
its signed first-order terms in the conditional bound. Charge the
products with material variation, the quadratic imbalance and phase
remainder to illumination_N. The reported phase_cost includes the
amplitude-phase cross term and amplitude times field uncertainty.

[Fixed projection test](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223528118).
Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_imbalance.py`.
Nominal observations give negative conditional upper limits for A=1e−5
with either zero or 0.01° phase allowance. At 1e−4 and 1e−3 all four
limits cross zero. The additional synthetic observations from a=−3e−5
and φ=+0.005° admit a uniform candidate but leave direction unresolved
at A=1e−4 and 0.01°. Independent force decomposition differs by less
than 1.41e−34 N in this check.

[Additional witness search](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223556944).
Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_bias.py`.
For the original four readings and a=−0.001, even a shared angle
offset of +0.0157276° allows a uniform candidate with **positive**
+4.78754e−23 N and largest amplitude error 6.339e−5 or less.
At −0.0001 the proposed positive witness misses the amplitude threshold.
No minimum imbalance is established.

共用振幅误差也改变力，不能只作接收标定。反向振幅相对容差 1e−5 时
标称两组均能判负，1e−4 和 1e−3 时未决。新合成留出有相容候选但未能
判负。事后反号搜索在 −0.001 找到正力候选，−0.0001 的候选振幅超限。
仅涉及四项振幅读数，不把力当成拟合数据。

### Swap monitor for the two beams / 交换监视两束光

```sh
python -m os_photonics --python-example slit_monitor | python -m os_photonics.slit_monitor
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_monitor.py
```

Use slit_monitor.ratio for monitor data alone and slit_monitor.solve
to combine them with slit_counts. Supply equal-duration direct and
swapped frames, each with simultaneous totals [detector 0,detector 1].
The blocked dark frame uses the same order and dark_duration_ratio
times the duration. Counts are unsaturated Poisson integers through
10¹⁵. Detector gains and dark rates stay fixed. The incident beam
amplitude ratio r must be constant throughout monitor and receiver
exposures. Specify power_response as bounds on the positive ratio K
of reverse to forward sample throughput before the swap. All other
swap losses must be equal or included in this model.

With detector gains g,h the net means are (gP,hPKr²) and (gQKr²,hQ).
Brightness P and Q can differ. Multiply swapped/direct on detector 0
by direct/swapped on detector 1. The result is K²r⁴. Invert two-sided
Chernoff intervals on all six totals with equal tail risks. For each
detector use the same dark mean in both frames, taking endpoint extrema
of their monotone ratio. If the net signal can vanish the ratio may
remain unresolved. The receiver uses the maximum distance from unity
as a symmetric amplitude tolerance. Allocate the total alpha before
acquisition, including all trials that may affect the decision.

[Registered numerical study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223605096).
All three synthetic monitor intervals contain one, and the four-step
projection contains its noiseless target. With K within 2e−6 of one,
10⁸ and 10¹⁰ are unresolved. At 10¹² the amplitude interval is
[0.99999532,1.00000527] rounded and the upper force is −7.398e−24 N.
Widening the K allowance to 0.001 leaves all three unresolved.

双路同步计数，交换两束光后再测，允许两次亮度不同。另给同顺序暗场和
曝光时长比。要求响应与暗均值率稳定、监视和接收期间两束光的振幅比
恒定。交换可消除探测器增益比，不能消除取样通道的相对功率响应误差。
三档合成计数仅最高档在窄响应范围下能判负。无实机或独立标定声明。

### Joint log ratio / 对数比联合误差

Use independent_log=true only for six independent Poisson totals.
Reserve half the monitor risk for simultaneous mean intervals. Expand
the log amplitude ratio (before the K correction) at the true means
as a signed sum of four net log signals divided by four. The derivative
of each net log with respect to its on mean is the reciprocal net
mean. Combine both signed contributions of each blocked count before
bounding its derivative. Over the mean box, bound the variance by the
sum of each upper mean times its largest squared derivative. Apply the
same two-sided Poisson projection inequality as for the four-step
receiver with the remaining risk. For a net mean at least L and
observed-to-mean distance at most D, charge D²/(8L²) per log term
including its factor 1/4. Intersect with the mean box result from the
same coverage event. Without strictly positive signal bounds the log
calculation cannot resolve the ratio.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_monitor.py --log`.
The old cases give 2/3 retrospectively. The prior 1/3 result used
only separate count intervals. In the [new experiment](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223661330)
all three monitor intervals cover unity and the receiver covers its
target. Upper forces at 2, 4 and 8 billion nominal events are
+1.8515, −1.2155 and −3.4932 ×10⁻²⁴ N. Only the last two resolve.
One draw per setting cannot establish an exposure threshold.

仅在六个总计数独立且服从泊松分布时开启。对数比在真实均值处展开，
同一暗帧对两个亮帧的导数先合并再估计，另计二阶余量。原三档事后
回放为 2/3，新增三档也为 2/3。一次抽样不代表最低曝光要求。

### Linear angular response / 狭缝内线性角响应

With slit_half_deg present, set slit_slope β in [−1,1] (default 0).
For nominal angle θ and half width h integrate the complex field at
θ+hx against (1+βx) dx/2 from −1 to 1. These are normalized **electric**
weights. The total weight is one and the mean angle shifts by βh/3.
A shifted center alone does not reproduce all harmonics. In addition
to the cosine response, harmonic m contributes

    −β sin(mθ) [sin(u)/u − cos(u)]/u,   u = mh in radians.

Use the continuous limit zero at u=0. Read standing.slit.sine along
with cosine when slope is nonzero. slit_gain.search evaluates both.
mirrored_floor requires a symmetric response and rejects such sine series.
The reversed beam sees the opposite slope at the complementary angle.

```python
from os_photonics import solve
q = solve({"task":"examples"})["radialsphere"]
r = solve(dict(q,angles_deg=[90],slit_half_deg=.5,slit_slope=.1))
print(r["result"]["standing"]["slit"]["angular"])
```

slit_fit and slit_replay accept the known slope. slit_family.bound
also accepts slope_error, an absolute half range, with shared_slope=true
by default. Require |β|+slope_error ≤ 1. Sum projected first angular
moments before taking their absolute value for a common slope. For
independent slopes sum absolute contributions instead. Include the
products with field, pointing, differential and gain variations.
slit_solve checks concrete candidates at nominal slope. Direction and
count bounds use the full specified slope uncertainty.

Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_kernel.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223703416).
At β=0.10 and the held −0.08, analytical and independent 24-node
averages agree within 1.23e−11. Uniform candidates fit the observations
at the known slope. With shared ±0.01 uncertainty the conditional upper
forces are −1.0285e−23 and −1.0371e−23 N. With independent uncertainty
they rise above zero. Assuming flat slits also admits fitted candidates
in both cases, so a good fit cannot establish a flat response.

按归一化位置 x 用 (1+βx)/2 加权复场，正斜率偏向较大极角。非零
斜率须同时使用正弦和余弦系数，镜像界只接受对称狭缝。两组独立数值
对照中，共用斜率误差可判负，独立误差未决。误当均匀响应也存在相容
候选，不能仅凭拟合确认狭缝的角响应。

### Calibrate real slit weights / 实权重标定

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_pilot.py
python benchmarks/slit_pilot.py --export | python -m os_photonics.slit_pilot
```

Use slit_pilot.calibrate with a uniform pilot and equal angular halves
split at the nominal receiver center. The pilot uses the slit_monitor
input. In the direct exposure, detector 0 samples x<0 and detector 1
samples x>0. Swap those paths for the second frame. Declare flat_phase
and linear_amplitude only with independent grounds for these assumptions.
For a real field weight 1+βx the two integrated powers are proportional
to 1∓β+β²/3. Their normalized right-minus-left contrast β/(1+β²/3)
is strictly increasing on [−1,1]. Intersect the observed amplitude ratio
with [1/√7,√7] and invert. A disjoint interval is incompatible.

Use slit_pilot.solve for the joint experiment. Require matched=true for
the same response in pilot and coherent exposures. Transfer the slope
interval as a common uncertainty, retaining separate photon budgets.
No transfer occurs if a required assumption is missing.

[Fixed synthetic cases](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223816376)
use two slope values and two pilot brightnesses each. All four intervals
cover slope and field projection with negative conditional force upper
limits. Six count families share risk 0.05. Opposite phase ramps
exp(±0.02ix) leave the pilot powers identical yet change a complex reading
by up to 0.001464 or 0.001182 for the two slopes.

均匀标定光在狭缝两侧按功率积分，直接曝光先左后右分配到两路，下一帧
交换。仅在相位平坦、振幅实线性且标定与实际接收对应时反演共用斜率。
四组合成数据均通过，不能从两侧功率推断相位。相反相位斜坡使复振幅
变化超过原预算，半狭缝功率却完全一致。

### Phase across the slit / 狭缝内相位斜坡

Add slit_phase_rad τ in [−π,π] to a positive-width radial slit.
The complex weight is (1+βx)exp(iτx) dx/2. Phase is relative to the
center. The phase difference across the complete width is 2τ. Do not
divide by the coherent integral of the weights. Destructive interference
really reduces the output. For u=mh define

    H(v) = sinc(v) + iβ [sinc(v) − cos(v)]/v.

The cosine and sine multipliers are [H(τ+u)+H(τ−u)]/2 and
i[H(τ+u)−H(τ−u)]/2. Evaluate the limits at zero by series.
Their exponential representation bounds derivatives by the average
of the two moduli times the harmonic frequency to the derivative order.
On reversal both β and τ change sign. Slit fitting, direct witnesses,
the family enclosure and direction tests accept this known phase.
slit_pilot still requires flat phase. The receiver phase profile is
distinct from the illumination and interferometer reference phases.

[Registered study](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223878806).
Run `OPENBLAS_NUM_THREADS=1 python benchmarks/slit_ramp.py`. At
(β,τ)=(0.10,0.02) and (−0.08,−0.015) the independent 24-node
integral and analytical response agree within 1.23e−11. Known ramps
give conditional upper forces −1.0391 and −1.0359 ×10⁻²³ N. Forcing
τ=0 still admits fitted candidates, with upper limits −0.6097 and
−1.3675 in the same units. Agreement of signs alone misses this change.

角响应乘以相对于狭缝中心的线性相位，整个狭缝相差 2τ。保留相干抵消，
不再按复积分归一。两组已知斜坡都有相容候选并能判负。假设相位平坦
也能拟合，但会改变力的条件上界，不能由相同符号确认相位标定。

### Coherent half-slit pilot / 半狭缝共用相位参考

```sh
python -m os_photonics --python-example slit_reference | python -m os_photonics.slit_reference
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_reference.py
```

Use slit_reference.calibrate with left and right four-step counts
as in slit_counts. Split the family risk over two quadratures on each
half. Both halves require the same nonzero complex scale, including
the mean detector response and reference phase. The calibration assumes
a uniform coherent pilot, exact commanded phase increments and the
linear amplitude and phase model above. Supply slope strictly inside
[−1,1] and phase_rad within [−3.14,3.14] as two ordered endpoints each.

The predicted mean field on each half is affine in slope at fixed
phase. Eliminate the common complex factor by cross multiplication
of the two field estimates with the opposite predicted means. Bound
the residual with the two quadrature disks. On each phase interval
add half-width times derivative caps from integrating |x|(1+βx).
Intersect the resulting complex disk with the real slope line.
Bisect phase until phase_resolution (default 1e−6 rad) or budget
(default 4096 intervals). Return outer ranges. Pending intervals
retain the full slope prior and force unresolved status. Feasibility
does not follow from nonempty ranges. With separate unknown phase
references a ramp and its conjugate can produce identical counts.

[Registered trials](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8223957837)
include one diagnostic and two held settings at each count scale.
At 10⁸ the width limit 0.001 fails in all three cases, with widths
between 0.001003 and 0.001010. At 10¹¹ both widths stay below
0.000034 in all cases. All six enclosures cover their synthetic inputs
and distinguish phase sign. Risk 0.05 is divided among the six trials.

左右半狭缝分别做四步相干测量。要求共用未知复比例因子，先交叉相乘
消去它，再按相位区间求振幅斜率外界。两个独立参考相位可以掩盖共轭
相位斜坡。六组模拟均覆盖真值，低计数档三组宽度超限，高计数档均通过。

### Transfer the pilot uncertainty / 标定区间传递

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_joint.py
python benchmarks/slit_joint.py --export | python -m os_photonics.slit_reference
```

Use slit_reference.solve with a pilot, a slit_counts receiver and a
total alpha covering both. Set matched only if the same angular
response applies across all measurements. The pilot estimates the
normalized shape. It cannot establish the absolute gain and phase at
the center. Declare center_calibrated only when this mapping is
independently available within the receiver budgets.

slit_family.bound accepts phase_error_rad, a common absolute error on
slit_phase_rad. The whole ramp range must stay within ±π. Differentiate
the integral using i times the first and iβ times the second angular
moment. Add their signed contributions across the fixed projection
before charging phase uncertainty. Retain the slope-phase cross term
and bound the second-order exponential remainder by a peak field cap
times the squared phase error divided by six. This uses the second
moment 1/3 of the normalized real envelope at any allowed slope.
The same phase uncertainty enters the reversed-beam variation.

[Registered transfer](https://github.com/JunLin615/os-photonics/issues/903#issuecomment-8224011861)
at (β,τ)=(0.08,−0.018) and (−0.10,0.026), each with pilots at 10⁸
and 10¹¹ and one 10¹² receiver. Across all six count families α=0.05.
All four cases cover both shape parameters and the receiver projection.
Upper forces range from −1.030e−23 to −9.463e−24 N. This sign result
does not change the earlier pilot-only width failures.

传递斜率和相位的完整范围，投影内保留共用相位误差，另计交叉项与
二阶余项。中心绝对增益和相位需要独立标定，缺失时方向未决。两种角
响应、两档标定计数均覆盖真值并判负，先前单独标定宽度超限结论保留。

### Coherent masks with nonlinear phase / 非线性相位的相干掩模标定

```sh
OPENBLAS_NUM_THREADS=1 python benchmarks/slit_moments.py
python benchmarks/slit_moments.py --export | python -I -m os_photonics.slit_moments
python -I tests/slit_moments.py
```

Use `slit_moments.solve` with three `pilot` frames in order of real **field**
masks 1, x and x² on the normalized slit −1 ≤ x ≤ 1. A negative field
weight requires a π phase flip. The coherent uniform pilot gives
Mₖ = ∫ xᵏ W(x) dx/2 where W includes the unknown common complex gain,
with ∫ |W| dx/2 ≤ `modulus_cap` supplied by independent calibration.
Set `matched` only with the same angular response, field units, stable
four-step reference, and center transfer to every receiver channel up to
one common complex multiplier 1+d, |d| ≤ `drift` < 1. Additional group
gain and pointing errors remain in `receiver.study`. The receiver uses
the slit_counts input without its alpha, calibration or shape parameters.
Its margin and residual limits apply **after** normalization by M₀ and
removal of 1+d. Illumination errors apply to the counter beam separately.

Split alpha equally over eight quadratures, using independent stationary
Poisson counts with exact scales and phase steps. Divide all three complex
estimates (two higher moments and the preselected receiver projection)
by the same throughput estimate. For numerator and throughput disks
(y,e), (z,r), bound the ratio error by
[e + |y/z| (r + D (|z|+r))] / [(|z|−r)(1−D)] with D zero for the pilots
and `drift` for the receiver. A denominator disk touching zero leaves the
result unresolved. Only the projected receiver quantity has this coverage.

The conditional uniform-sphere comparison subtracts the predicted change
from the uniform slit at nominal model parameters. For cos(t+h x), that
change to second order is −h sin(t) M₁/M₀ − h² cos(t) (M₂/M₀−1/3)/2.
Bound the difference of the two cubic remainders by
|h|³ (V+1/4)/6 with V = modulus_cap/(|z|−r), using the integral of |x|³
for the uniform measure. Charge moment uncertainty, shifted center,
multipole and beam variation, complex gain, and omitted modes in
`shape_error`. This floating-point outer test does not prove feasibility.

[Registered synthetic trials](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224274695)
used quadratic and cubic phase, a nonzero ramp and a shared perturbed
counter beam. Refining 32 to 48 nodes together with orders 12 to 14
changed amplitudes by < 2.2e−15 and forces by < 4.1e−34 N. All six
projection and moment sets were covered. At center drift radii 2e−6
and 2e−4 the two graded cases each had negative conditional upper limits
(−5.73 to −4.85 ×10⁻²⁴ N across four trials). Both homogeneous controls
contained +3.495e−23 N and remained sign unresolved.

三次均匀相干照明分别用 1、x、x² 电场掩模，负值需翻相 π。
共用复增益并提供独立模积分上限 modulus_cap。所有接收通道相对标定
只允许一个共用复漂移，半径为 drift，组内增益与指向误差另计。反向光
变化属照明端。按零阶复通量归一后使用原误差预算，仅固定投影有联合
计数覆盖。参考不匹配或通量盘含零时未决。用一、二阶复矩修正均匀
狭缝比较，另计三阶余项及参数变化。六组合成试验覆盖，四组渐变球
条件上界为负，两组均匀球包含真值但未判号。未证明候选存在，无实测。

### Monitor unequal drift / 监测分组漂移

```sh
python benchmarks/slit_centers.py
python benchmarks/slit_centers.py --export | python -I -m os_photonics.slit_moments
```

For unequal receiver drift, pass an additional `center` object. Its
`pilot` is a four-step center-reference frame at pilot acquisition,
`blocks` maps every reading group to its own reference frame and
`stable` requires a common nonzero reference field. This field need
not be known. Its measured complex ratios must track the center gain
changes from the pilot to each receiver group, up to a separate
residual drift disk per group. Require this transfer in addition to
the matched shape. Without this input the single shared drift model
above applies. In monitored mode missing groups or zero-crossing
reference disks leave the result unresolved.

Divide each weighted projection by its corresponding center reference
before summing. Multiply the sum by the pilot center and divide by M₀.
Include all disk cross terms. For B groups allocate risk across 8+4B
quadratures (three masks, a pilot center, B receiver projections and B
center references). Each group needs a nonzero weight norm.

[Six synthetic trials](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224339668)
covered both normalized moments and the projection. Four graded cases
had upper forces −4.94 to −3.82 ×10⁻²⁴ N. Both homogeneous controls
remained unresolved and included the true positive force. Deliberately
assuming a single shared drift missed the projection in all six trials
by center distances of 3.60–6.33 disk radii despite bounded outputs.

当两组接收增益和相位变化不同，传入 center，含标定时的 pilot 中心
参考帧及每组 blocks 参考帧。要求同一稳定非零参考场，组内额外漂移
各自受限。逐组除以参考，再合并并乘以标定参考。缺组或参考盘含零
则未决。六组合成测试均覆盖，四组渐变球条件判负，两组均匀球包含
真值但方向未决。误用单一共漂移模型时六组投影全部失去覆盖。

### Calibrated phase steps / 非理想相移标定

```sh
python benchmarks/slit_centers.py --axes
python benchmarks/slit_centers.py --axes --export | python -I -m os_photonics.slit_moments
```

When four commanded phase settings are imperfect, supply `axes.real`
and `axes.imag` frames from known inputs 1 and i. Set `axes.stable` only
when every frame uses the same actual phase steps. Require exact scales,
constant reference magnitude within each frame, equal port gains and
stationary dark backgrounds. Otherwise a common linear map or the
quadrature variance bound can fail. Without axes, exact steps are assumed.

Each balanced difference pair measures a real linear combination of the
two field quadratures. The two calibration disks give columns of a real
matrix A with operator error E bounded by the root sum of squared radii.
If its least singular value s ≤ E, return unresolved. For measured center
y and radius r solve A x = y and charge (r+E |x|)/(s−E) per channel.
Apply this before complex weighting, since conjugate leakage does not
commute with the weights. Use two risk allocations per frame including
both calibration frames. Count noise and calibration uncertainty are
bounded separately in each channel, losing common-mode cancellation.

[Registered synthetic tests](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224391872)
used 0.4°, 89.1°, 181.3°, 270.7°. All six corrected trials covered the
moments and projection. At 10¹⁰ calibration events per unit both graded
cases failed to resolve sign (upper +1.383 and +1.329 ×10⁻²³ N).
At 10¹³ both passed (−3.489 and −4.078 ×10⁻²⁴ N). Both homogeneous
controls contained the positive force. Assuming ideal axes missed the
projection by 286–289 disk radii in all six cases.

以已知电场 1 和 i 逐列标定实矩阵，须全程共用同一组实际相移，端口
增益相等，各帧内参考振幅和暗场稳定。最小奇异值不超过算子误差时
未决。先对每通道求逆再作复投影。六组均覆盖，渐变球低档计数判号
0/2，高档 2/2。均匀球两组包含真值。误用理想相移时投影覆盖 0/6。

### Shared quadrature uncertainty / 共用双轴误差

```sh
python benchmarks/slit_centers.py --shared
python benchmarks/slit_centers.py --held
python benchmarks/slit_centers.py --held --export | python -I -m os_photonics.slit_moments
```

Set `shared_axes=true` with the axes frames to track two common
calibration errors in the complex projection. For each recovered field
x retain the two column perturbations of −A⁻¹ ΔA x as shared complex
disks, scaled by Re x and Im x. Bound the remaining error by (r+E e)/s,
where e is the channelwise radius above. Sum disk coefficients before
taking magnitudes. Charge products of full radii and independent errors
separately. For X/Y with nominal ratio q, propagate (X−qY)/Y using a
positive lower modulus for Y. Fall back to the ordinary radius if the
shared denominator bound reaches zero. Both calculations use the same
simultaneous count event. Moment disks still use channelwise radii.

[New synthetic holdouts](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224443450)
with `--held` at 10¹⁰ and 10¹¹ retained 15.7–30.4% of the previous
projection radius. All six passed the 25% reduction and coverage tests.
Four graded upper bounds were negative (−3.905 to −2.582 ×10⁻²⁴ N).
Two homogeneous intervals included the true force. Replaying the older
data with `--shared` recovered both low-count signs post hoc, while
all three 10¹³ radii fell by only about 21%, short of 25%.

传入 shared_axes 保留两列共用误差，一阶项带符号合并，乘积、商和
独立误差另计余项。分母可能过零时沿用原逐通道界。新留出六例均覆盖，
投影半径缩小约 70–84%，四例渐变球均判负，均匀球包含真值。旧数据
事后复算低档两例判负，原 0/2 保留，高档三例半径降幅均未达 25%。

### Finite mask cells / 分段常值掩模

```sh
python -I tests/slit_masks.py
python benchmarks/slit_masks.py
python benchmarks/slit_masks.py --export | python -I -m os_photonics.slit_moments
```

Supply `masks.edges` covering [−1,1] in strictly increasing order,
`masks.error` with two absolute complex field tolerances and optionally
`masks.lipschitz` bounding the variation of W per unit x. Use
`slit_masks.cells(**masks, modulus_cap=...)` to generate the two field
settings per cell. These are the exact means of x and x². The unmasked
frame still uses unit transmission. Bound actual pointwise mask deviations
from each prescribed constant, including phase and interface errors.

On a cell of width h the maximum mask averaging error is ≤ L h/2
for mask Lipschitz constant L. Multiply the worst such bound and each
fabrication tolerance separately by the integrated modulus cap.
If W has known Lipschitz constant K, the averaging defect also equals
a cell covariance times the cell mass. Half the mean product of pairwise
differences gives a bound L K h³/24 per cell, including mass h/2.
Use the tighter discretization bound before adding fabrication errors
and propagating both through throughput normalization.

[Registered simulation](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224505703)
used 16 and 64 equal cells and 1e−5 tolerances. The polynomial phase
φ and linear amplitude give K ≤ 0.94 (|β| + (1+|β|) max |φ′|) < 0.6.
Doubling cell quadrature from 8 to 16 changed integrals by < 1.2e−16.
Both bounds covered all six continuous moment pairs and projections.
With K=0.6 graded sign passed 0/2 at 16 and 2/2 at 64, without K 0/4.
Both homogeneous controls included true force under both assumptions.
Ignoring the cells missed the first moment in all six trials.

输入分区边界和两组复振幅容差。零阶掩模保持全透，另两组取各区间
内 x、x² 的平均值。制造误差与离散误差分别传递。若已知复响应变化率
上限，可用协方差收紧离散项。六例均覆盖。给定变化率上限 0.6 时，
16 格渐变球判负 0/2，64 格 2/2，缺少该上限时 0/4。忽略离散误差
会使六例一阶矩均失去覆盖。

### Paired mask design / 成对掩模设计

```sh
python benchmarks/slit_masks.py --pairs
python benchmarks/slit_masks.py --pairs --export | python -I -m os_photonics.slit_moments
```

For `layout="paired"`, specify `curvature` instead of `lipschitz`.
Require W to have continuous slope with a known Lipschitz bound C
on that slope. Each pair of equal-width cells has midpoint c and
individual width h. On the left and right use c ± 2h/3 and
c² + h²/3 ± 4ch/3 respectively for the two masks, with minus on
the left. Different pairs may have different widths. Input endpoints
are compared as exact decimal numbers. Check field realizability
including tolerance when using passive masks.

These masks integrate affine W exactly. In local coordinates t=x−c,
the errors for t and t² have second-order integral kernels
v(h−|v|)²/6 and (h²−v²)²/12. These follow by integrating the mask
residual against max(t−v,0). Thus each pair contributes at most
C h⁴/72 and 2C h⁵/45 respectively after applying dx/2. Add 2|c|
times the first cost for the global second moment.

[Registered 16-cell comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224574730)
used C=0.8, checked using 0.94 [2|β| max |φ′| + (1+|β|)
(max |φ″| + max |φ′|²)]. Independent local moment solves and cell
quadrature covered all six trials. Compared with ordinary means and
K=0.6, the first discretization bound fell by a factor of 36 with
the additional curvature assumption. The graded trials passed 0/2
with means and 2/2 with paired masks (upper −3.606 and −3.216
×10⁻²⁴ N). Both homogeneous controls included true force.

相邻同宽两格联合设计，要求复响应一阶导数连续并有独立的变化率
上限。对仿射响应积分精确。16 格新留出在二阶导数上限 0.8 下，
一阶矩离散误差界较原均值法及一阶导数上限 0.6 缩小 36 倍。两种
方法均覆盖真值，均值法判负 0/2，成对法 2/2。旧失败保留。

### Independent pupil intensity / 独立狭缝强度标定

```sh
python -I tests/slit_energy.py
python benchmarks/slit_energy.py
python benchmarks/slit_energy.py --export | python -I -m os_photonics.slit_moments
```

For mean masks, replace `modulus_cap` with `power` when independent
measurements bound E = ∫ |W|² dx/2. The intensity measurement must
sum **local intensities** with calibrated scale in the same units as
the coherent pilot including its gain. A coherent zero-order port
alone reports |M₀|². Use raw stationary Poisson `count` and `dark`,
dark-to-on `duration_ratio`, positive `scale` interval in events per
unit E, and confirm `matched`, `unsaturated`, `stable_dark` and `poisson`.
Allocate two additional risk shares for intensity and dark. Subtract
the scaled dark interval and divide by scale. The square root of the
upper energy bound U supplies the integrated modulus cap.

Let P be the span of the three ideal piecewise constant probe masks
pⱼ. Their measured field integrals have centers yⱼ and disk radii rⱼ,
including fabrication errors. For any complex c, the energy of the
projection onto P is at least
2 Σ (Re(conj(cⱼ) yⱼ) − |cⱼ| rⱼ) − ∫ |Σ cⱼ pⱼ|² dx/2.
Use orthogonalization to propose c, then evaluate this bound L directly
even if the probe basis is deficient. Each polynomial minus its cell
mean is orthogonal to P. Its integral against W therefore costs at most
its L² norm times √(U−L). This requires neither phase continuity nor
a slope bound. Inconsistent lower and upper energies reject the input.

[Six synthetic trials](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224633450)
used phase jumps at x=0.25 with 64 and 256 cells. Refinements changed
the fields by < 2.4e−16. Energy, both continuous moments and projection
were covered throughout. Four graded conditional upper forces lay
between −3.64 and −1.23 ×10⁻²⁴ N. The same modulus cap alone left
all four unresolved. Both methods covered both homogeneous controls.

均值掩模可改用独立的各点强度之和与暗场计数，要求同步匹配同一
电场增益和量纲。零阶相干输出功率不能代替局部强度积分。扣除三种
名义掩模已观测的能量下界后，按剩余能量约束连续角矩误差，无需光滑
先验。六例相位跳变试验均覆盖。仅用总强度导出的模积分上限时判负
0/4，计入正交余量后 4/4。均匀球两例均包含真值。

### Coherent incident-beam monitor / 相干入射光监测

```sh
python -I tests/slit_counter.py
python benchmarks/slit_counter.py
python benchmarks/slit_counter.py --export | python -I -m os_photonics.slit_counter
```

Use `slit_counter.solve` with an independent `monitor`, a `slit`
request for slit_moments and a combined alpha. Use nominal ±i commands
throughout and omit beam error parameters. Both commands and the
requested force must share one multiplier q. Monitor the incident
fields at the sphere center phase plane with matched polarization
and a common unknown nonzero gain. Use balanced ideal four-step
frames `forward`, `reverse` at the +i command with the same stable
reference. Require a stationary independent Poisson design and the
measured reverse/forward ratio i q (1+d), |d| ≤ `transfer` < 1.
These steps are independent of any receiver-axis calibration. The
forward irradiance for force normalization is still required.

Use four equal risk shares for the two complex monitor disks. If either
ratio endpoint field may vanish, leave the result unresolved. Multiply
each nominal command by the estimated complex q and propagate the
remaining relative disk D via `slit_direction.interval` argument
`common_complex_error`. For the projection, sum the signed reverse
field terms before charging D times their modulus, plus mixed errors.
The sphere identity F(z) = (1−|z|²) F(0) + Im(z) F(i) gives a force
cost D |z| [(2+D) |z| max |F(0)| + max |F(i)|]. Set `symmetric=true`
to use the enclosing amplitude and phase box about nominal instead.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224707404)
used 10¹⁰ and 10¹³ monitor events per unit. All six trials covered
q, both moments, energy and projection. At +0.00015 amplitude and
+0.013° phase bias both disk bounds were negative. At −0.00012 and
−0.009° neither resolved sign, with upper +3.151 and +2.045 ×10⁻²³ N.
The symmetric box gave 0/4 negative bounds. Both methods covered both
homogeneous controls. These are conditional bounds on uniform spheres.

独立监测入射场的正向光和 +i 反向光，共用球心相位参考。两种反向命令
与目标力须共用同一复比例偏差，照明监测与接收端相移标定分开。按复比值
估计调整命令中心，再传递相对误差盘。六例合成数据全部覆盖。两档计数
下正偏差均判负，负偏差均未决。另用标称中心对称包络仅 0/4，均匀球
对照均含真值。

### Replay arbitrary slit quadrature / 任意狭缝求积的候选复算

```sh
python -I tests/slit_samples.py
python benchmarks/slit_counter_witness.py
python benchmarks/slit_counter_witness.py --scan
python benchmarks/slit_counter_witness.py --scan --export | python -I -m os_photonics.slit_samples
```

Use `slit_samples.check` with a slit_solve study and candidate. Omit
parametric aperture shape keys. Supply `samples` with real normalized
coordinates x in [−1,1] and complex `weight` pairs including integration
weights and the detector field. Divide by their complex sum to compare
normalized amplitudes. The optional search uses SciPy. Installed replay
requires only Python and Node. The supplied `force_counter` and
`irradiance_W_m2` define the force case independently of the readings.
The margin must account for numerical error. This is a discrete replay
and users must check quadrature refinement for a continuum claim.

[Initial search](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224779772)
on the two graded truths above missed the tolerance in both cases.
Maximum errors including margin were 1.7101e−4 and 1.0040e−4.
[Post hoc search](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224806141)
at −0.00012 and −0.009° changed only the proposed force window.
All three positive proposals and one negative proposal met the same
1e−4 limit including 1e−7 margin. For example, the radii 142.0763003
and 142.0907670 nm give +1.0070e−25 and −1.0004e−22 N, with residuals
including margin 9.9254e−5 or less and 2.941e−7 or less. The benchmark
prints the full index, complex group gains, shared pointing and residuals.
Order-12 Mie and order-14 independent radial fields using 32 and 48
nodes per segment agreed within 1.2e−15 in amplitude and 3e−34 N.
The ambiguity pertains to noiseless synthetic amplitudes with the exact
beam ratio and pupil. No likelihood fit to counts is implied.

输入求积节点及含积分因子的复电场权重，按权重复数和归一。数值误差需
另行验证。首次两例未过，事后只调整搜索目标。在已知入射复比例与有
跳变的孔径下，三组正力和一组负力均匀球均与同一组合成真值相容。
仍要求最大残差含 1e−7 余量不超过 1e−4。无噪声真值对照不代表计数拟合。

### Distinguish two candidate responses / 区分两个候选响应

```sh
python -I tests/slit_contrast.py
python benchmarks/slit_contrast.py
python benchmarks/slit_contrast.py --export | python -I -m os_photonics.slit_contrast
```

For each reading give `group` and two hypotheses `first` and `second`.
Each predicts (1+g)(field + shift t + e) with complex pairs for
`field` and `shift`, one real t in [−1,1] across all readings, complex
g per group bounded by `gain`, and |e| ≤ `remainder` per reading.
Allow additive `error` independently per hypothesis and reading.
The two models may choose different nuisance parameters. Use
`slit_contrast.design` (SciPy) to propose complex weights via a relaxed
linear fit. Use `assess` with fixed weights to bound each real projection
after normalizing by the sum of weight magnitudes. Sum signed pointing
and grouped gain terms before charging their supports. Bound the
gain-motion product and remainders independently. Only a positive gap
shows separation. Overlap does not establish identical responses.

[Registered design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224860935)
used angular field derivatives from the exact cosine expansion of the
truncated model and a global second derivative cap. Across orders 12
and 14 and 24 vs 40 nodes per segment, center changes stayed below
2.6e−15. For the two held pairs, ±i at 90° and ±i at 15° increments
both gave 0/2 separated. With ±1 added and a shared complex gain,
the held gaps were 3.998e−5 and 4.068e−5 after both 1e−4 tolerances
and other costs. The fitted projection used only four S1 readings:
(−i,165°), (+1,90°), (−1,15°), (−1,165°), with each command multiplied
by the same known beam multiplier. Independent gains per setting
left every design unresolved. This compares specific pairs, with
synthetic inputs and no force claim for the entire family.

按每个候选独立选择共用指向和分组复增益，先用线性规划提出投影，
再按固定权重计入混合项和余项。正间隙表示可区分。两组留出在只用
±i 时均未决，增加 ±1 且所有设置共用增益后均可区分，实际用四个
S1 读数。各设置独立增益时均未决。结果只适用于所列候选对。

### Phase-cycle count transfer / 相位循环计数传递

```sh
python benchmarks/slit_cycle.py
python benchmarks/slit_cycle.py --export | python -I -m os_photonics.slit_counter
```

Use `phase_cycle=true` for additional ±1 readings only when the four
reverse phase commands have exact ratios before the same unknown
incident multiplier q. The independent monitor still measures +i q.
The requested force command stays ±i. Center corrections are per group.
Use `gain_links` for the remaining detector gain after those corrections.

[Registered synthetic count transfer](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224925491)
froze the four S1 weights above with reversed sign. Six trials with
34 risk allocations each covered both moments, projected amplitude,
energy and incident multiplier. For both discontinuous pupils and
both receiver event scales 10¹⁰ and 10¹², conditional upper forces were
negative (−6.706 to −5.290 ×10⁻²³ N) with shared residual gain. With
independent residual gains all four were unresolved. Both homogeneous
controls covered +6.120 ×10⁻²³ N. The negative bounds concern any
compatible uniform sphere and do not establish that such a sphere
exists or that the direction transfers to arbitrary graded materials.

当四个反向命令相对相位准确且共用同一复倍率时，启用 phase_cycle。
目标力仍用 ±i 命令。逐组中心校正后剩余增益共用时，两种跳变孔径和
两档接收计数均得负条件上界。各组剩余增益独立时判负 0/4。两组均匀
球均含真值。结果未证明存在相容球，也不对任意渐变材料判号。

### Search the sampled aperture family / 离散孔径的可行性搜索

```sh
python benchmarks/slit_cycle_witness.py
python benchmarks/slit_cycle_witness.py --export | python -I -m os_photonics.slit_samples
```

Omit `candidate` to call `slit_samples.propose`. It linearizes the
amplitude at every quadrature point, then integrates the signed
derivatives before solving the SciPy linear program. An optional
`force_window_N` gives a lower and upper axial force for the search.
Check the actual force against that window and all sampled fields
against their limits on replay. A failed proposal is unresolved.
Pass the returned candidate back to `check` without proposal settings
to replay without SciPy.

[Post hoc deterministic check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8224979720)
used the actual beam ratio and both synthetic graded profiles from
the phase cycle. Each exact normalized field set admitted a uniform
sphere at about −1.652 ×10⁻²² N with shared gain. Maximum residuals
including margin stayed below 2.399e−5. Independent gains additionally
admitted +2.706 and +2.682 ×10⁻²² N within 1.017e−6. Order-12 Mie
against independent order-14 radial propagation agreed within 3.9e−15
in field and 7.6e−34 N. This verifies noiseless witnesses, without
fitting the random count realizations.

省略候选后按离散孔径求积线性化，允许指定搜索力区间，仍以完整场和
力复算判定。相位循环两组无噪声真值分别有共增益负力相容球。独立
增益时还各有一个正力解，最大残差含余量小于 1.017e−6。未拟合随机
计数样本，搜索失败仅表示未决。

### Fixed raw-count replay / 固定原始计数复算

```sh
python -I tests/slit_raw.py
python benchmarks/slit_raw.py
python benchmarks/slit_raw.py --export | python -I -m os_photonics.slit_raw
```

Use `slit_raw.check` for preselected Poisson predictions with known
nuisance parameters. Label each frame and supply the raw `frame`,
complex `field`, four reference `steps_deg`, plus/minus port `gains`
and per-step `dark` means. A port mean is
N g |field ± reference exp(iθ)|²/2 + dark. Add labeled `auxiliary`
bins with count and mean. Allocate equal risk to each raw count
and invert its two-sided Poisson Chernoff bound. Report rejected
bins, total Poisson deviance and the maximum absolute standardized
residual. A positive count at zero mean rejects the fixed prediction
and leaves diagnostics null. No parameter search or estimated
degrees of freedom enters this check.

[Registered replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225035190)
used 130 bins in each of four synthetic graded acquisitions, with
the actual simulated calibration parameters. Strict shared-gain
witnesses survived 1/4. At 10¹² events both lost 28 receiver bins
each, with deviance above 16000. The independent-gain witnesses
survived 4/4. Adding the normalized discrepancy determined from
the noiseless inputs before inspecting counts reproduced the truth
means by construction. All eight such replays survived. This last
test checks the effect of the deterministic 1e−4 tolerance and
provides no independent predictive evidence for the fitted models.

按预先固定的电场、增益、相移和暗场直接预测各端口计数。每次采集
130 个泊松区间，共增益候选严格预测通过 1/4，独立增益候选 4/4。
加入从无噪声真值固定的模型差异后，八例均通过。后者按构造复现了真值
均值，仅检验容差的影响，不能作为独立预测验证。

### Family residual from individual ports / 用原始端口约束全族残差

```sh
python -I tests/slit_ports.py
python benchmarks/slit_ports.py
python benchmarks/slit_ports.py --export | python -I -m os_photonics.slit_ports
```

Use `slit_ports.bound` only with known illumination, aperture samples,
pointing and gain **budgets**, and calibrated receiver transfer.
Supply raw `ports` in each reading instead of `observed`. Use slit_raw
frame parameters and a complex `transfer` multiplying normalized field
before interference. Declare calibrated and Poisson data explicitly.
This calculation does not propagate uncertainty in those calibrations.

Allocate risk equally over all receiver bins. Subtract dark means, divide
by port gains and difference the two intervals at each phase step.
Pairing two nonparallel strips gives a parallelogram in complex field
space. Use the tightest enclosing disk among such pairs. The count
event is simultaneous, so projection selection using the resulting
centers is allowed. The linear program proposes weights only. Charge
each field disk, the signed supports of radius, index, linked gains
and pointing, the differential errors and the absolute remainders
integrated over the supplied complex aperture quadrature.

[Registered replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225093731)
covered all four graded acquisition truths. At 10¹² events and shared
residual gain, the lower bounds were 1.941e−6 and 2.556e−6 on each of
two quadrature resolutions. Thus the strict model with zero additional
discrepancy was excluded at both high-count settings. Neither lower
count setting and no independent-gain setting gave a positive bound.
The original 1e−4 tolerance excluded none. Zero lower bounds leave
the question unresolved.

要求已知复标定、入射比例与孔径。逐端口对泊松均值作同时区间，
以相位条带求归一复场误差盘，选投影后再按带符号的共用参数和余项
独立计算误差下界。高计数共增益两例均排除零附加差异的严格模型，
低计数与独立增益均未决。原 1e−4 容差没有排除任何组。

### Monitor each illumination command / 逐命令监测反向光

```sh
python benchmarks/slit_commands.py
python benchmarks/slit_commands.py --export | python -I -m os_photonics.slit_counter
```

Use `slit_counter.cycle` with a `monitors` map instead of one shared
`monitor` when phase cycling has uncertain relative gain or phase.
Give one monitor per command used by the readings or force, named
`+i`, `-i`, `+1` or `-1`. Each reverse frame measures its actual
command at the sphere center. Use matched, stable, calibrated ideal
phase steps within each monitor. The unknown gain can differ between
monitors. Cover all monitor and slit risks with the combined alpha.
Missing commands leave the result unresolved.

For direct `slit_direction.interval` calls with `beam_groups`, supply
one entry in `labels` per reading and a map `radii` of relative complex
disk radii by label. Keep the signed sum within a label, then add
supports across labels. The force command then uses its own relative
disk `common_complex_error`. The detector slit and gain links remain
independent of these illumination groups.

[Registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225162664)
used four different command perturbations. Six synthetic trials
covered all beam ratios, both moments, energy and projected fields.
Conditional upper forces were negative for both graded profiles and
both monitor scales (−6.595 to −3.188 ×10⁻²³ N). Both homogeneous
controls included the positive force. Reusing only the +i monitor
gave negative limits too, but overstated the negative margin by
about 1.8–3.7 ×10⁻²³ N. Sign agreement does not validate that shortcut.

按每个实际使用的命令提供一对相干监测帧，缺失命令时未决。照明分组
与接收增益分组独立。同一命令先带符号合并，再累加各命令误差。六例
合成测量均覆盖，四例渐变球均判负。误用 +i 监测替代所有命令也得到
负号，但夸大了可用余量。

### Offline cycle replay / 离线复算相位循环

With the package and Node installed, no benchmark checkout, NumPy
or SciPy is required for replay of this fixed synthetic trial.

```sh
python -I -m os_photonics --python-guide slit_counter
python -I -m os_photonics --python-example slit_counter | python -I -m os_photonics.slit_counter
```

The bundled JSON is the first case from `benchmarks/slit_commands.py
--export` at 10¹⁰ incident-monitor events per unit. It includes raw
four-step counts, the segmented masks, center and axes calibration,
integrated intensity with dark, fixed projection and force family.
Inspect `monitors` first, then `slit.power`, `slit.orthogonal` and
`slit.projection`. When bounded, `slit.receiver.conditional_N` gives
the axial interval in newtons. Its upper endpoint is approximately
−3.49246e−23 N here. Changing the fixed design after observing the
counts can invalidate the simultaneous error budget.

安装本包和 Node 后即可离线复算首组模拟计数，无需基准脚本及数值库。
先检查四个监测结果，再查看强度、正交余量和固定投影。条件力区间
上限约 −3.49246e−23 N。看到计数后修改设计可能破坏原风险预算。

### Port calibration uncertainty / 端口标定误差

```sh
python -I tests/slit_ports.py
python benchmarks/slit_port_errors.py
```

For bounded port calibration in `slit_ports`, add `uncertainty` to
each ports object. Supply fractional radii `transfer` (complex),
`gain` (each real port gain), `reference` (reference amplitude),
plus `step_rad` (absolute phase per step) and `dark` (absolute mean
counts per port). The aperture and illumination remain known.
Absent uncertainties mean exact parameters.

Port sums cap field modulus before transfer correction. For a cap Y
and phase radius δ, add 2Y sin(δ/2) to the quadrature strip widths.
With `all_steps=true`, intersect the four strips with the field cap
square. Enclose that polygon in a disk using its bounding rectangle
center and farthest vertex. Retain the smaller radius of this disk
and the best two-strip disk. Finally divide by nominal transfer and
charge the full relative complex drift including products.

[Fresh synthetic acquisitions](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225278276)
covered the true normalized fields in every case. At 1e−7 fractional
radii and 1e−7 rad step error both methods excluded the zero-extra-
discrepancy model in both trials. All-strip lower bounds were 1.633e−6
and 1.864e−6 at both resolutions. At 2e−6 both methods left both
trials unresolved. Neither excluded the original 1e−4 tolerance.

允许传递复倍率、两端口增益、参考振幅、步进相位和暗场同时偏移。
按双端口和约束场模，再求四条相位约束的交集。四组新模拟均覆盖。
误差档 1e−7 时两例均排除无附加差异模型，2e−6 时两例均未决。
原容差未排除任何一组。

### Shared port and angular errors / 共用误差的投影

```sh
python benchmarks/slit_port_errors.py --held
python benchmarks/slit_port_errors.py --shared
```

Two independent options on `slit_ports.bound` can retain correlated
errors. Set `correlated=true` to accumulate common multipole, pointing
and gain products with their signs over all aperture samples, using
the slit_family remainder construction at zero sample width.
Set `shared_reference=true` only if port gains and dark means are
constant within each four-step frame, with a common fractional
reference error and a common phase error for each corresponding
step across frames. Field transfer errors remain independent.

Solve for opposing real coefficients (a,b,−a,−b) per frame that
recover the signed projection. Their zero sum cancels the constant
gain-imbalance and dark terms. Bound the raw linear combination using
the existing simultaneous port intervals. Accumulate phase derivatives
by step before charging their magnitudes. Charge reference error on
the signed total, and retain all gain, phase and transfer products.
The smaller valid cost wins on the same count event.

[Fresh synthetic profiles](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225335905)
with both options gave positive strict-model discrepancy bounds
5.829e−6 and 5.680e−6 at calibration radii 2e−6. At 5e−6 both
remained unresolved. Without the options none gave positive bounds.
All normalized fields were covered. The original 2e−6 failures
remain recorded. Their replay with the new assumptions gave positive
bounds in both cases. No bound exceeded 1e−4.

逐帧保持端口增益、暗场不变，跨帧共用参考振幅相对误差及各步相位误差。
用成对反号系数消去常量偏差，保留相位与标定交叉项。另可在孔径求积中
带符号合并共用多极系数和指向余项。新留出 2e−6 两例排除严格模型，
5e−6 两例未决。原 2e−6 失败保留。所有误差下界均未超过 1e−4。

### Select a discrepancy projection on channel disks / 逐通道误差盘与投影选择

```sh
python -I tests/slit_residual.py
python benchmarks/slit_commands.py --residual
python benchmarks/slit_commands.py --residual --export | python -I -m os_photonics.slit_counter
```

Set `residual_phases` (8–128, requires SciPy) on a slit_moments
request with `axes`. A linear program on the adjusted channel centers
proposes weights for separating the entire uniform family. The two-axis
path provides simultaneous disks on all receiver fields. On this same
event every projection is covered, so the proposal can use the observed
centers. A single preselected projection without channel disks cannot
justify this operation. The direction is replayed using full count,
monitor, aperture, illumination and family costs. Zero-weight groups
still consume risk. The original projection is retained. If either
excludes the family, honor the overall status before reading any
conditional force. Inspect `residual.receiver.projection.lower` for
the additional absolute field discrepancy lower bound.

[Fresh independent-monitor simulation](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225394107)
covered all six selected projections and calibration quantities.
At both 10¹⁰ and 10¹³ incident-monitor counts all six extra lower
bounds were zero. No strict or original family was excluded. Both
homogeneous controls included true force, and all four original graded
projections retained negative conditional upper bounds. The earlier
positive discrepancy tests used stronger calibration knowledge.

只有逐通道同时误差盘成立时才允许根据同一组计数选择投影。重新计入
全部标定、照明、孔径与模型误差。若任一方向排除全族，应先遵循总状态。
新试验六例均覆盖但误差下界均为零，严格与原模型都未排除。原固定方向
仍在四例渐变球上得到负条件上界。此前正下界使用了更强的标定信息。

### Allocate phase-cycle exposure / 相位循环曝光分配

```sh
python -I tests/slit_exposure.py
python benchmarks/slit_exposure.py
```

Use `os_photonics.slit_exposure.design(pilot, budget, minimum, maximum)`
on a **separate** cycle with center blocks, axes and residual phases.
The family projection now returns `signed_lower` before clipping to zero.
Quadruple each frame's counts and events per unit together. Twice the
positive score change times √N estimates its inverse-root coefficient.
This finite difference includes projection reselection and is only a
design heuristic. For equal scale costs, `allocate` minimizes Σ cᵢ/√Nᵢ
by clipping a common multiple of cᵢ^(2/3). Keep masks, pilot center and
power calibration fixed. Take new counts for inference.

[Registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225460421)
trained on the installed example. The 18 frames share 88.2e12 units
with limits 1e11 and 3e13. Family risk .05 spans six synthetic acquisitions
with 46 allocations each. Columns show signed field bounds and sampled
count totals across all frames passed to the solver, including dark counts.

| Profile, gradient | Original | Designed | Original counts | Designed counts |
|---|---:|---:|---:|---:|
| .102, .001 | −1.0241e−5 | 4.5086e−6 | 1775041078722588 | 1854878851586979 |
| −.097, .001 | −7.6950e−6 | 4.8537e−6 | 1775044896801481 | 1854872900304192 |
| −.097, 0 | −2.0247e−5 | −1.9585e−5 | 1775042473102345 | 1854873448408857 |

All six covered both projections, moments, energy and incident ratios.
Both uniform controls covered force. All four graded fixed upper bounds
were below −1e−28 N. The new design excluded zero extra discrepancy
on both graded cases, neither exceeded 1e−4. Equal scale cost allowed
about 4.5% more sampled counts overall. The +i pair hit its minimum
because only the force target uses it. A discrepancy design need not
improve force precision.

仅用独立安装样例逐帧四倍缩放计数与曝光，估算带符号下界对曝光平方根
倒数的敏感度。按系数的三分之二次幂分配并截断，固定掩模、中心先导及
强度标定。上表为六次新合成采集，共同风险 .05，含暗场的实际总计数约
增加 4.5%。六例均覆盖，四例渐变球固定方向均条件判负，两例均匀球力
均含真值。设计分配使两例渐变球排除零附加误差族，未排除原 1e−4 模型。
仅力目标使用的 +i 监测降至最小曝光，判号精度可能下降。

### Budget both observables / 兼顾力判号和误差辨识

```sh
python -I tests/slit_exposure.py
python benchmarks/slit_joint_exposure.py
```

`slit_exposure.joint_design` takes a pilot and reference exposure map.
Price each frame by its eight pilot counts summed per event scale.
Estimate sensitivities separately for increasing the signed discrepancy
bound and decreasing the original conditional force upper. Normalize each
inverse-root noise proxy to its own reference value. To minimize their
maximum, bisect the convex mixture weight using the difference between
the two costs at each constrained minimum. Each mixture minimum bounds
the optimum from below. Compare `dual` to the maximum returned ratio
for a numerical gap on the proxy problem alone.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225695498)
had ratios .47461 and .59763 with dual .59763. The 18-frame pilot
budget was 1.70359e15 counts. Full sampled totals include fixed frames.

| Profile, gradient | Original → joint signed bound | Fixed upper (10⁻²³ N) | Full counts |
|---|---:|---:|---:|
| .084, .001 | −8.328e−6 → 2.581e−6 | −6.585 → −6.804 | 1775070620613053 → 1775175317062900 |
| −.115, .001 | −1.257e−5 → 1.348e−6 | −6.582 → −6.814 | 1775056805217355 → 1775125461950703 |
| −.115, 0 | −2.141e−5 → −1.647e−5 | 14.709 → 14.542 | 1775054523642969 → 1775139908283581 |

All six acquisitions passed the previous coverage checks. Both graded
pairs improved on both metrics and the joint design excluded zero extra
discrepancy in both. The original 1e−4 model remains unresolved.
The two uniform controls retained their true force. These six results
do not estimate the probability of improvement.

按各帧先导计数定价，将误差下界与力上界的噪声近似分别按基线归一化。
二分混合权重以最小化较大者，对偶值仅检验该近似问题。预估预算相同，
实际总计数相差小于万分之一。六组均覆盖，两组渐变球两项均改进，联合
设计均排除零附加误差族，原 1e−4 未排除。两组均匀球均含真力。

### Bracket drifting quadratures / 正交响应随时间漂移

```sh
python -I tests/slit_bracket.py
python benchmarks/slit_joint_exposure.py --bracket
```

For `slit_moments` or the nested `slit_counter` receiver, supply
`axes={real, imag, end: {real, imag}, curvature}`. At times 0 and 1
take the two known fields 1 and i at the same instrument state per
endpoint. Add normalized `time` in [0,1] to every coherent mask, center
and receiver frame. Keep independent incident monitors separate.
Require stability **within** each four-step frame. Supply a deterministic
upper bound on the spectral norm of the second derivative of the real
2×2 response with respect to normalized time. Endpoint data alone
cannot establish this bound.

Linear interpolation adds operator error at most curvature × t(1−t)/2.
The midpoint minimum singular value minus half the endpoint separation
guards the entire interval. Uncertain inversion returns unresolved.
For shared propagation, each of four column defects enters through a
time-dependent inverse. Accumulate its direct and conjugate coefficients
separately across frames before taking their absolute values. Charge
curvature and inverse remainders independently. Two extra calibrations
consume four risk allocations.

[Six synthetic acquisitions](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225761650)
covered moments, both projections, power, incident ratios and both
uniform forces. All four graded fixed upper bounds were negative.
Shared versus independent fixed radii were 0.543–0.544 for the linear
phase and 0.815–0.816 for the curved phase. Ignoring drift happened
to cover this fixed projection in all six, which does not validate the
assumption. Strict exclusion only succeeded for the first linear-phase
graded case (1.108e−7), with −7.411e−7 for the second and −2.725e−5,
−2.639e−5 for both curved cases. Independent propagation gave 0/4.
No case excluded 1e−4.

两端各以同一状态测量 1 和 i，掩模、中心及接收帧标明归一化时间。四步
帧内要求稳定，另给响应矩阵二阶导数谱范数上界。按时间插值，分别保留
四个共用列误差的直接及共轭系数。六组合成样本均覆盖，四组渐变球固定
方向均条件判负。忽略漂移碰巧覆盖固定投影，不能外推。严格模型只排除
首例线性相位渐变球，曲相位两例均失败，原 1e−4 均未排除。

### Midpoint quadrature calibration / 加入中点标定

```sh
python -I tests/slit_bracket.py
python benchmarks/slit_curve.py
```

For a third derivative norm bound on the response matrix, replace
`curvature` with `third` and add `middle={real,imag}` at normalized
time 1/2. Quadratic interpolation uses signed Lagrange weights on six
common column errors. Their absolute weight sum per axis is at most
5/4. For each pair of unit test vectors apply the scalar interpolation
remainder to the response between them, then take the supremum. The
operator remainder is bounded by third × |t(t−1/2)(t−1)|/6. Neither
derivative bound follows from observing a small midpoint residual.

[Registered simulation](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225823206)
split each axis exposure 25/50/25 over start, midpoint and end. The
linear control used only those same endpoint observations. It discarded
half the axis budget. The two analyses of each acquisition shared
the same 54 risk allocations. Both covered all six cases, retained true
uniform forces and gave four negative graded conditional upper bounds.
For the two graded quadratic phases the discrepancy lower bounds rose
from zero to 1.968e−7 and 7.727e−7. With a cubic phase term both
remained zero (signed −3.273e−6 and −2.174e−6). No 1e−4 exclusion.

中点测量另需响应矩阵三阶导数范数上界，不能从小的中点偏差推定。两端
各分配四分之一，中点分配一半，线性对照仅用同批两端数据。两种分析
均覆盖六组、条件判负四组。渐变球二次相位两例严格排除，含三次项
两例未决，原 1e−4 模型均未排除。此前双端结果保持原判。

### Direct force from polar slits / 多角度狭缝直接测力

```sh
python -I tests/slit_polar.py
python benchmarks/slit_polar.py
python benchmarks/slit_polar.py --export | python -I -m os_photonics.slit_polar
```

`slit_polar.infer` uses absolutely calibrated coherent S1 and S2
disks at the increasing centers returned by `nodes(L)`, 1 ≤ L ≤ 64.
Use the radial sphere convention in vacuum with identical lab linear
polarization for the incident waves. Reference both phases at the sphere
center. Input forward +z irradiance, reverse/forward field ratio z
(`counter`), wavelength in nm and equal polar-angle half widths in degrees.
Assume uniform field averaging in angle. Require a supplied upper bound
`amplitude_tail` on each **driven** omitted field everywhere, and a
numerical force allowance `margin_N`. A finite set of samples alone
cannot certify this tail. The result is conditional on these inputs
and spherical symmetry. It gives no check that a sphere fits the data.

Invert the cosine transform at L+1 midpoint nodes and divide mode m
by sinc(m × half width in radians). With μ = cos θ, multiply

```text
4 Re[S1(0) − conj(z) S1(π)] − ∫ μ (|S1|² + |S2|²) dμ
```

by π I/(k² c) using SI scales. The integral spans μ from −1 to 1.
Integrate each cosine pair analytically. Combine extinction and recoil
derivatives before charging each complex disk radius. Bound quadratic
errors separately. Charge the tail on input and again on output.
Reported costs use floating arithmetic.

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225893201)
used the actual radial profiles for the angular tail only, and independent
radial propagation for force and readouts. All nine references resolved.
At absolute errors 1e−4 and 1e−6, both covered 9/9 and settled 4/9 and
9/9 signs respectively. The unresolved 1e−4 pairs (nm, gradient) were
(142.06,.001), (142.08,0), (142.08,.001), (142.10,−.001) and (142.10,0).
Treating ±0.5° slits as point samples covered 9/9 and 0/9 respectively.
This uses 26 absolute complex readings, a different observation set
from the earlier four-reading tests.

真空中两束光同一实验室线偏振，以球心为相位原点，输入 +z 辐照度及
反向与正向电场复比。按极角均匀平均，使用 13 个角度双偏振的绝对复
振幅。反演余弦系数并解析积分，合并消光与反冲的一阶误差，另计二阶项
和输入输出两处尾界。给定尾界及球对称条件，不能据此证明球模型可行。
独立径向参考九例均分辨。1e−4 和 1e−6 均覆盖九例，分别判号四例与九例。
高精度时忽略缝宽覆盖 0/9。此前四读数试验不变。

### Common field calibration and reverse wave / 共用复标定和反向光

```sh
python -I tests/slit_polar.py
python benchmarks/slit_polar_gain.py
```

Set `gain_radius` for true absolute means g(y + e), where |g−1|
is bounded by this radius and |e| by each input disk. Set
`counter_radius` for absolute uncertainty around the supplied complex
reverse ratio. The measured fields and the tail must describe the
actual illumination. This does not predict a new illumination.

If C is the complex extinction term and R the real recoil, the common
shift for d = g−1 is Re[d(C−2R)] − R|d|². Extremize over phase and
then radius. The signed `gain_shift_N` endpoints are added to the center
and symmetric `cost_N` interval. Include recoil products with the
individual errors and bound reverse-ratio uncertainty using the full
backward amplitude.

[New synthetic grid](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225954754)
used a reverse disk of 2e−5. Both valid analyses covered 18/18.
For gain radii 1e−5 and 1e−4, shared propagation decided 8/9 and
6/9 signs versus 6/9 and 2/9 after independent disk inflation.
Maximum shared/independent width ratios were .3591 and .0833.
(142.105 nm, −.001) remained unresolved at both levels. At 1e−4
(142.065 nm, .001) and (142.085 nm, 0) were also unresolved.
Omitting gain happened to cover this grid with 8/9 and 7/9 signs.

按真实缝平均场 g(y+e) 约定共用增益，反向电场复比给出独立绝对误差盘。
实际照明对应的尾界仍需给定。共增益引起的偏移上下界另列，和对称误差项
一起计入力区间。两种有效分析均覆盖十八例。共用误差传播判号 8/9、6/9，
逐通道独立放宽判号 6/9、2/9。忽略增益仅碰巧覆盖，不能据此增加判号。

### Direct polar counts / 极角通道原始计数

```sh
python -I tests/slit_polar_counts.py
python benchmarks/slit_polar_counts.py
python benchmarks/slit_polar_counts.py --export | python -I -m os_photonics.slit_polar_counts
```

`slit_polar_counts.solve` accepts balanced four-step frames for every
S1/S2 entry, known 1 and i calibration fields and an independent incident
monitor with nominal +i command. The returned monitor disk describes the
multiplier of +i. Use the stable or timed axes above. Require stationary
independent unsaturated Poisson counts within each frame, known scales,
equal reference magnitudes and step-independent dark rates per port.
Reserve two risk allocations per complex frame. `field_margin` adds
absolute detector-field uncertainty before the common gain.

`independent` propagates full disks separately. `shared` also accumulates
the signed force derivative against the common calibration columns across
angles and both polarizations, keeping the better valid linear bound.
All nonlinear costs retain the individual disks. Both share one event.

[Registered synthetic ports](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225999043)
gave 18/18 joint field, monitor and force coverage (.05 total risk).
At scales 1e10 and 1e13 the shared calculation decided 6/9 and 9/9
signs versus 3/9 and 9/9 individually. Maximum width ratios were
.5972 and .6790. Low-scale shared failures were (142.07,.001),
(142.08,0) and (142.09,0). Assuming ideal phase steps covered all
fields in 0/18 acquisitions.

每个复场使用四步平衡端口，另测正交轴和 +i 指令的入射复比。每帧
分配两份风险。跨偏振及角度共用标定列误差，保留力的一阶带符号和。
合成计数十八次均覆盖。低计数判号从 3/9 升至 6/9，高计数均 9/9。
忽略相位步进误差时，全场覆盖 0/18。

### Predict other coherent commands / 外推反向光

```sh
python -I tests/slit_polar.py
python benchmarks/slit_polar_counts.py --retune
python benchmarks/slit_polar_counts.py --retune --export | python -I -m os_photonics.slit_polar_counts
```

Use `slit_polar.retune(target=[real,imag], **scan)` or pass a list
of `targets` to the count reader. Keep the sphere, forward irradiance
and all reference conventions fixed. Assume linear spherical scattering
and an exact new reverse ratio q. For measured illumination z, multiply
cosine mode m by (1+s q)/(1+s z) with s = (−1)^m for S1 and the opposite
for S2. The same factors act on the even and odd parts of the omitted
series. Retain one signed derivative for source ratio uncertainty and
bound the rational remainder. A disk reaching either +1 or −1 can hide
a parity sector and leaves transfer unresolved. Predictions share the
original confidence event and require no new counts. They do not confirm
that the new source ratio can be realized.

[New synthetic acquisitions](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226049071)
covered all 90 predictions by both methods. At 1e10 the shared and
independent sign counts for 0, −i, .9999i and 1.0001i were respectively
(9,6,6,5) and (9,3,3,3) out of nine each. At 1e13 both gave 9/9 per
command. The +1 controls included zero in every case.

同球同正向辐照度，仅改变反向电场复比。两偏振余弦模态的奇偶符号
相反。源误差盘覆盖 ±1 任一值时，不作反演。目标指令假定精确。两种
误差传播均覆盖九十个预测，低计数非零力判号 26/36 和 18/36，高计数
均 36/36。+1 对称对照始终含零。外推共用原始数据及置信事件。

### Finite detector response and angular order / 有限探测响应与角阶

```sh
python -I tests/slit_polar.py
python -I tests/slit_polar_counts.py
python benchmarks/slit_polar_response.py
```

Both polar interfaces accept `response={edges,weights,radius}`.
Specify edges on [−1,1] in slit coordinates. Each angular row gives
one **integrated complex field weight** per bin, in [real,imag] form,
identical for the two polarizations. Assume constant density inside
each bin. No normalization is applied. The radius bounds the integral
of absolute response error per slit, including sub-bin variation.
Intensity responsivity alone cannot determine these complex weights.

Integrate each cosine against the bins to form B. For the approximate
inverse D, report the infinity norms of D and I−DB. Each entry of
the true matrix can differ by at most the response radius. With n
samples, require ||I−DB|| + n radius ||D|| < 1. Otherwise inference
is unresolved. Bound the maximum retained coefficient from this
contraction, propagate response error on every input, and retain the
inverse residual in both orders of force error. Include the absolute
response mass in the angular-tail charge. Floating arithmetic and
bin calibration still need independent budgets.

[Registered synthetic detector](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226106471)
used four complex bins, 1e−6 integrated uncertainty, an independent
radial solution and quadrature. The three orders also change the
number of readings. This comparison does not isolate order alone.

| Order | Coverage | Decided | Maximum width (N) |
|---:|---:|---:|---:|
| 5 | 6/6 | 0/6 | 8.811e−22 |
| 8 | 6/6 | 6/6 | 4.027e−23 |
| 12 | 6/6 | 6/6 | 6.086e−23 |

Ignoring detector structure lost coverage in all 18 cases and reversed
nine signs. Dropping the tail happened to cover all cases, but falsely
removed the unresolved status of all six order-five tests. At order
12 the conservative response charge outweighed the extra tail reduction.

按狭缝归一化位置分段，输入各段复电场积分权重及每条缝响应误差的绝对
积分上界，两偏振共用。强度响应无法给出复权重。反演不满足收缩条件则
未决。合成十八例均覆盖。五阶含尾界时六例均未决，八、十二阶均判号，
阶数和读数个数同时改变。错误假设平坦响应覆盖 0/18，九例反号。去掉
尾界碰巧覆盖全部，却让五阶对照看似均可判号。

### Power ratio and unknown phase / 功率比与未知相位

```sh
python -I tests/slit_polar.py
python -I tests/slit_polar_counts.py
python benchmarks/slit_polar_power.py
```

Set `gain_power=[lo,hi]` to intersect the common disk with
lo ≤ |g|² ≤ hi. The count reader can derive it from
`power={reference,detector,same_field:true}` with two calibrated
light/dark records as in `slit_energy.monitor`, omitting risk.
Both ports measure the same stable calibration field in the respective
absolute and detector units. Four allocations cover light and dark
at both ports. A denominator reaching zero leaves the result unresolved.
Disjoint gain constraints are incompatible.

For the central force shift, check stationary points in the interior
and on each of the three boundary circles, including intersections.
Mixed costs retain the original disk radius. Power alone leaves phase
uncertain.

[Registered synthetic tests](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226168470)
covered gain power, all fields, beam ratio and force in 12/12 cases.
At scales 1e10 and 1e13 the maximum width ratios to omitting power
were .8738 and .8502 or less. Both methods decided 4/6 signs at both
scales. (142.075 nm, .001) and (142.095 nm, 0) remained unresolved.
Forcing a positive real gain appeared to decide every sign but covered
the force in 0/12 cases.

同一稳定标定场的两端独立亮暗计数约束共增益模长平方，和原误差盘求交。
分母可能为零则未决，约束不相交则不相容。合成十二例均覆盖。两档计数
均缩小区间，判号仍各 4/6。误把功率比开方当作正实增益，力覆盖 0/12。

### Phase-only calibration / 仅相位标定

```sh
python -I tests/slit_polar.py
python -I tests/slit_polar_counts.py
python benchmarks/slit_polar_power.py --phase
```

For a separate phase reference, give `gain_phase=[center,half_width]`
in radians on the circle. Alternatively pass `phase_monitor` to the
count reader with forward and reverse frames as in the incident monitor.
This pair has nominal command +1. Its field ratio after transfer must
equal the common gain times an unknown positive real throughput. Reserve
four allocations and use the angular span of the resulting disk. Do not
use this option for an unknown complex throughput. Include both bounding
rays of the phase interval when extremizing over the gain region.

[Registered synthetic calibration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226223106)
covered all twelve acquisitions. At both pilot scales, power alone
decided 4/6, phase alone 5/6 and both 6/6. Maximum joint widths relative
to power alone were .2874 and .2141 or less. The independent phase path
had throughput .92. Assuming unit throughput would have produced twelve
disjoint gain disks. The earlier failures remain recorded.

另设相位监控，正向与反向帧的校准后场比为共增益乘未知正数。只取误差盘
的角范围，增加四份风险，求交时检查相位边界射线。合成十二例均覆盖。
两档计数下仅功率判号 4/6、仅相位 5/6、联合 6/6。把相位通路的 .92
透过振幅当作一，会误判十二例标定不相容。未知复透过率不适用。

### Unresolved detector structure / 像元内部未解析响应

```sh
python -I tests/slit_polar_bins.py
python benchmarks/slit_polar_bins.py
```

For a common kernel H(x), `slit_response_matrix.calibrate` accepts
one independent ideal four-step pilot per bin measuring ∫bin H dx/2
and a matched light/dark monitor of ∫ |H|² dx/2. Supply a separate
calibration risk and pass the bounded result's `response` to either
polar reader. When combining with receiver counts, include both risks.
This assumes absolute field calibration, consistent energy units and a
stable kernel over all angles and polarizations.

Subtract a lower bound on the energy of the bin means from the upper
total to get residual energy U. With bin lengths d, mode m and half
width h in radians, add m h √(U Σ d³/24) to the sum of the complex bin
radii. This follows by subtracting each bin's mean cosine, using its
Lipschitz constant and applying Cauchy–Schwarz. The inverse uses a
separate bound for each coefficient. `flat_bins=True` with `bin_errors`
alone requires exactly uniform response inside each bin.

[Registered synthetic calibration](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226271205)
covered bins, energy and force and decided all 12 signs. Max widths
at 8 and 32 bins were 7.082e−23 and 6.925e−23 N. Each pilot kept the
same exposure, so total cost increased. The invalid flat control used
the earlier integrated-radius bound and covered all but decided 6/6
and 2/6. A subsequent flat replay with the same coefficient weighting
decided all signs and happened to cover all. An analytic single-bin
response 1 ± .5i x has the same average as a flat response. For both
signs the flat assumption misses the dipole force while the measured
energy bound covers it.

对同一响应逐段测量复场积分，并独立测量局部强度积分。扣除分段均值
能量下界后，用剩余能量约束未解析结构。联合接收计数时另计标定风险。
合成十二例均覆盖并判号，增加分段数也增加总曝光。平坦对照碰巧覆盖，
但单段响应 1 ± .5i x 与常数均值相同，两例平坦假设均漏掉解析力。

### Joint detector counts / 探测器与接收端联合计数

```sh
python -I tests/slit_polar_bins.py
python benchmarks/slit_polar_power.py --common
python benchmarks/slit_polar_power.py --common --export | python -I -m os_photonics.slit_polar_counts
```

For a common kernel, provide `detector` in place of `response` to
`slit_polar_counts.solve`. Use the calibration arguments above without
angles and alpha. The reader budgets all frames together. Compare
`shared` against `separate_detector` with the same receiver-axis
propagation. The latter allows the common detector bound to act
independently on each field. The former accumulates the signed force
derivatives into one function of slit coordinate. Integrate this
function over each bin before charging the bin disk. Bound the residual
with its Lipschitz constant and the residual energy. Retain the product
of response error with coefficient error and all quadratic force costs.
This requires the same kernel for every angle and both polarizations.

[Registered synthetic joint replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226338580)
kept total segment exposure scale at 8e14, using 70 or 118 allocations
per acquisition. At 8 and 32 bins the sampled full totals were
8.7549–8.7564e15 and 8.7075–8.7090e15. Both methods covered all
twelve cases. Shared widths were at most .3772 and .1045 of the
separate widths. Shared propagation decided all twelve signs. Separate
propagation missed the 32-bin uniform case at 142.077 nm.

所有角度、双偏振共用同一响应时，可直接提供探测器标定计数。先合并带
符号的力导数，再计入分段场误差及未解析能量，并保留响应与系数误差的
乘积。固定分段总曝光标度，八、三十二段的置信区间宽度比最大为 .3772
及 .1045。合成十二组均覆盖，共用响应判号 12/12，独立放宽为 11/12。

### Polar pointing and registration / 极角指向与配准

```sh
python -I tests/slit_polar_bins.py
python benchmarks/slit_polar_power.py --pointing
```

Use `pointing_deg` for an absolute bound on a single real center
shift and `differential_deg` for an additional per-reading shift.
Keep displaced slits inside [0°,180°]. The calibrated common detector
path accumulates the signed derivative of the nominal convolution
before applying the shared bound. Charge differential shifts separately.
Include the sine response uncertainty in the derivative, the full
second-order angular remainder and the product with coefficient
uncertainty. Other paths conservatively use the sum of shift bounds.

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226399133)
added .0001° misregistration to .001° or .01° common uncertainty.
Both valid analyses covered 12/12. Shared/independent widths were at
most .8305 and .8499. At the smaller shift both decided 6/6. At .01°
shared propagation decided 3/6 versus 2/6. Shared failures were
(142.078 nm, 0), (142.092 nm, −.001) and (142.092 nm, 0).
Ignoring pointing at .01° covered 0/6 despite deciding all signs.

极角共用偏差和逐读数配准偏差分别给出。共用探测响应时先合并实值指向
导数，另计正弦响应误差、二阶余项及与系数误差的乘积。两种有效方法均
覆盖十二例。共用 .001° 时均判号 6/6，.01° 时分别 3/6、2/6。后者忽略
指向误差虽全部判号，覆盖却为 0/6。

### Finite split pointing monitor / 有限分区指向监控

```sh
python -I tests/slit_spot.py
python benchmarks/slit_polar_power.py --spot
python benchmarks/slit_polar_power.py --spot --export | python -I -m os_photonics.slit_polar_counts
```

The count reader accepts `spot={left,right,sigma_deg,extent_deg,
transfer_deg,matched:true}` with two independent calibrated light/dark
records. Each half spans `extent_deg` from zero. Use null only for
unbounded halves. Assume Gaussian intensity with known standard
deviation and unknown positive flux. The absolute spot-to-slit angular
difference must be bounded by `transfer_deg`. Restrict the search to
±4 sigma and each half width to at least sigma/4. This path reserves
four allocations. The right fraction of collected light is monotone
because the derivative of log(right/left) is the difference of the two
conditional means divided by the variance. Invert its interval and
intersect the offset with the pointing prior. Shift the actual detector
matrix to the interval midpoint and propagate its remaining half width.

[Registered synthetic spot](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226448271)
used 122 allocations per acquisition. At both 1e4 and 1e8 spot scales
all six joint checks passed and the sign count increased from 2/6 to
6/6. Maximum width ratios were .1610 and .0529 or less. An infinite
detector model still covered all forces, but lost spot and registration
coverage on all six high-scale cases.

左右两区分别做亮暗标定。假定强度高斯宽度已知，总通量未知。由接收
功率右侧占比反演光斑中心，计入光斑至缝中心的转换误差。用所得区间
中点重算响应矩阵。两档合成试验均覆盖六例，判号从 2/6 升至 6/6。
忽略有限口径虽仍覆盖力，高计数六例指向联合覆盖却为零。

### Unknown Gaussian spot width / 光斑宽度未知

```sh
python -I tests/slit_spot.py
python benchmarks/slit_polar_power.py --profile
python benchmarks/slit_polar_power.py --profile --export | python -I -m os_photonics.slit_polar_counts
```

For an interval of Gaussian standard deviations supply
`spot={edges_deg,ports,width_deg,matched,transfer_deg,resolution_deg}`.
The ordered edges delimit 2–64 contiguous bins. Use one independent
light/dark port for each. Their calibrated signals are fractions of
one unknown positive flux. For every candidate center/width box,
bound the Gaussian mass in each bin. At fixed width the nearest center
maximizes the mass. At fixed center outside the bin, check the interior
maximum over width as well as both endpoints. Intersect the implied
flux ranges before subdivision. The returned hull includes all pending
boxes after `budget` tests (default 8192). It does not certify a fit.
`split_only` sums the same intervals on either side of zero.

[Four-bin synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226503405)
used 126 allocations each. Four-bin and split analyses both covered
and decided 12/12 with no pending boxes. At true widths .0165°
and .0235°, four-bin force widths were at most .4845 and .3319 of
split widths. Four-bin pointing widths were below .0004° throughout.
Fixing an incorrect .02° width rejected all twelve acquisitions.

宽度允许区间变化时，各分区独立校正亮暗计数，再求共同总通量的交集。
保留所有待查区域，所得外包不能证明可行。四区与左右合并两种分析均
覆盖并判号 12/12，四区指向区间宽度始终小于 .0004°。错误固定 .02°
宽度会判全部十二组不相容。

### Installed polar examples / 安装后离线复算

```sh
python -I -m os_photonics --python-guide slit_polar_counts
python -I -m os_photonics --python-example slit_polar | python -I -m os_photonics.slit_polar
python -I -m os_photonics --python-example slit_polar_counts | python -I -m os_photonics.slit_polar_counts
```

Both installed examples use only the Python standard library. The first
is the first row of `benchmarks/slit_polar.py --export`. The second
uses `benchmarks/slit_polar_power.py --profile --export` with targets
0, −i, .9999i, 1.0001i and +1 appended. The independent synthetic
generators need NumPy, SciPy and Node. The packaged counts include
32 detector bins, local energy, gain power and phase, incident ratio,
quadratures, four spatial bins and both polarizations. They represent
one acquisition. The stored alpha is its share of the twelve-case
study. Check the overall status before reading `shared.conditional_N`
or the individual target predictions. A bounded result can have an
unresolved sign. Every prediction assumes an unchanged linear sphere.

两份安装样例只用 Python 标准库。第一份从绝对复场误差盘求力，第二份
从全套合成原始计数求力及五个反向光目标预测。复算输入生成器另需
NumPy、SciPy 和 Node。先检查总体状态，再读共用标定条件力区间与逐项
预测。区间有界仍可能无法判号。样例的风险是十二组中单次采集的份额。

### Missing polar caps / 极区遮挡

```sh
python -I tests/slit_polar.py
python -I tests/slit_polar_bins.py
python benchmarks/slit_polar_gaps.py
```

Set `order=L` explicitly on either polar interface to use arbitrary
strictly increasing centers (2–65 samples). Each slit and its pointing
range must remain inside the polar domain. Supply the angular tail at
that L. Without `order`, the original cosine grid is required. With
fewer than L+1 centers return unresolved. For redundant samples use
reorthogonalized complex QR and evaluate the actual left-inverse defect.
The bounds assume compatible observations. Neither a small defect nor
a force interval certifies that a compatible sphere exists.

[Registered synthetic obstruction](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226599492)
began with 17 fixed readings per polarization. Dropping an equal number
from each end without moving the rest gave these results. Cells show
sign decisions out of six and inverse infinity norm. All 48 bounded
cases covered the independent force. Six more lacked sufficient samples.

| Order | Drop 0 | Drop 2 each | Drop 4 each |
|---|---:|---:|---:|
| 5 | 0/6, 1.28 | 0/6, 2.26 | 0/6, 32.0 |
| 8 | 6/6, 1.28 | 2/6, 8.96 | 0/6, 1030 |
| 12 | 6/6, 1.28 | 0/6, 161 | unresolved |

显式指定角阶可输入任意严格递增的极角中心。冗余采样用复数 QR 求左逆，
仍检查左逆残差。每端删去四个角度时八阶逆范数增至约 1030，六例均
未判号，十二阶因样本不足未决。四十八个有界结果均覆盖独立参考力。
区间以观测相容为条件。

For a flat slit or an integrated L1 response error `radius`, the
observation error for mode m includes m times the angular uncertainty
in radians times the response mass bound. Rerun scans made before this
fix with nonzero `pointing_deg` or `differential_deg` on those paths.
[Analytic dipole regression](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226835667)
at ±0.1° improved from 0/8 to 8/8 coverage. The calibrated energy path
already included this term.

平坦狭缝和积分误差半径路径此前在传播观测误差时漏计指向项。两种路径
若使用非零共用或独立指向误差，请重新计算。各阶增加阶数乘以弧度偏移界
和响应质量界。解析偶极子覆盖从 0/8 改为 8/8，能量标定路径原已计入。

### Reacquiring within a cap / 遮挡后重新布点

Use `slit_polar.lobatto(count, first_deg, last_deg)` to place 2–65
centers at Chebyshev extrema in the visible cosine interval. Reserve
slit and pointing clearance in both endpoints. Reacquire at these
centers and pass an explicit order. Run `python benchmarks/slit_polar_gaps.py --lobatto`.
The [registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226835667)
kept the endpoints, number of readings, error disks and detector indices.
All 48 bounded results covered the independent reference and all sign
counts were unchanged. Each cell gives the inverse norm and largest
interval width in N across six synthetic spheres.

| Order | Drop 0 | Drop 2 each | Drop 4 each |
|---|---:|---:|---:|
| 5 | 1.29, 8.29e-22 | 2.68, 1.67e-21 | 38.4, 1.22e-20 |
| 8 | 1.28, 3.63e-23 | 9.65, 4.00e-22 | 390, 1.23e-20 |
| 12 | 1.35, 5.78e-23 | 42.7, 3.00e-21 | unresolved |

在可见极角余弦区间取切比雪夫极值点，端点预留缝宽和指向余量后重新采集。
表内为逆范数和六个合成球的最大力区间宽度（N）。八阶重遮挡时逆范数
从 1030 降至 390，轻遮挡时从 8.96 增至 9.65。各阶判号数均未改变，
48 个有界结果覆盖独立参考，另六个仍因点数不足未决。

### Separate polar receiver pixels / 各角和偏振独立标定

Call `slit_response_matrix.calibrate_pixels` with ordered `pilots` rows
containing `angle_deg` and `S1`, `S2` lists of balanced four-step frames,
one per bin. A unit field illuminates just that bin. The reconstructed
value is its integrated complex weight. Require a stationary matched
reference with ideal steps, independent Poisson events and externally
known flat response **within** each bin. Split alpha across both axes,
polarizations, angles and bins. Bound each polarization's L1 error by
the worst row sum. Add the calibration risk to any scan risk.

Pass the returned `response` to either polar solver with the same
ordered centers. Each component now has its own inverse diagnostics.
Do not request a common detector. Run `python -I tests/slit_polar_bins.py`
and `python benchmarks/slit_pixels.py` after installation.

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226887781)
used order 8 and four flat bins per pixel. Each cell gives sign decisions
out of six and maximum interval width (N). All 36 calibrations and forces
covered the independent inputs. Reusing the middle S1 calibration across
the entire array missed all 36 forces and reversed 16 signs.

| Total pilot scale | Drop 0 | Drop 2 each | Drop 4 each |
|---|---:|---:|---:|
| 8e14 | 6, 1.45e-22 | 0, 1.44e-21 | 0, 3.70e-20 |
| 8e16 | 6, 1.87e-23 | 5, 1.74e-22 | 0, 4.54e-21 |

按极角、偏振和分段分别提供单位照明的四相平衡计数，需独立泊松事件、
理想相位步进、稳定匹配参考及外部保证的段内平坦响应。把标定风险加到
扫描风险中。将输出响应交给同顺序的极角读出，不启用共用探测器。
表内为六例判号数和最大区间宽度（N）。合成标定和力均覆盖 36/36，
误用中心角 S1 标定时力覆盖 0/36，16 例反号。

### Independent forward and backward fields / 独立前后向复场

`os_photonics.slit_anchors.infer` takes the calibrated visible
`slit_polar` scan with explicit order and response, fixed centers
and exact counter ratio. Also give absolute, pointwise complex S1
disks `forward` at 0° and `backward` at 180°, referred to the same
incident field, origin and phase. The visible gain disk does not
apply to the poles. For this spherical model S2 equals S1 at 0° and
its negative at 180°. The two poles give extinction directly.

Subtract the line in cos θ joining the poles. Fit modes
Tₘ − T₍ₘ mod 2₎ for m ≥ 2 on the visible slits. Charge the omitted
series at both poles and the slits, evaluate the full inverse defect,
and retain a common complex gain in the linear recoil term. With B
the augmented forward matrix and D its approximate left inverse,
test (I−BD)y against noise, calibration, tail and inverse defect.
Set `residual_margin` in field units for numerical error and `margin_N`
in N. Rejection is a necessary-condition failure subject to those
margins. A bounded result remains conditional on compatible data.

```sh
python -I tests/slit_anchors.py
python benchmarks/slit_pixels.py --anchors
python benchmarks/slit_pixels.py --replace
```

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8226971007)
and [seven-angle reference](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227007773).
Each cell shows sign decisions out of six and largest width (N).
All 72 unbiased synthetic rows covered the independent force. Replacing
two visible angles with two poles keeps the number of angular stations.
It requires separate absolute channels with stated precision and does
not control photon cost. Adding 0.02 to the real forward reading
triggered 30/36 rejections. The six low-scale, largest-gap survivors
all missed truth.

| Design | Pilot scale | Drop 0 | Drop 2 each | Drop 4 each |
|---|---:|---:|---:|---:|
| Add | 8e14 | 6, 4.32e-23 | 6, 3.54e-23 | 4, 1.94e-22 |
| Add | 8e16 | 6, 7.79e-24 | 6, 6.84e-24 | 6, 2.66e-23 |
| Replace | 8e14 | 6, 4.06e-23 | 6, 3.26e-23 | 6, 1.46e-22 |
| Replace | 8e16 | 6, 7.53e-24 | 6, 6.56e-24 | 6, 2.10e-23 |

另给绝对前后向 S1 点复场盘，要求与已标定可见场同入射、原点和相位。
两极不受可见场增益误差影响。固定极角与反向光比，利用球对称关系，
以两端消光直接读出，拟合扣除端点连线后的余项求反冲。残差余量以场为
单位，力余量以 N 为单位。表内为六例判号数及最大宽度（N）。合成无偏
覆盖 72/72。替换两角保持总角位数，仍需独立绝对通道，未匹配总光子数。
前端点实部加 0.02 时拒绝 30/36，重遮挡低标度六例全漏真值，区间仍以
数据相容为前提。

Use `python benchmarks/slit_pixels.py --refine` to replay the
[registered contraction study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227051089).
The original pole comparisons above explicitly use `refinement="uniform"`.
The new default `"local"` iterates up to 16 times. Each pass takes the
smaller of the existing and updated outer bounds. For each L1 detector
error, multiply its radius by a bound on the field over that slit.
Use the nominal polynomial at the center, a half-width times a derivative
bound and the sum of coefficient errors. Without an L1 radius use
`"modal"` propagation, summing individual mode errors times coefficient
bounds. Neither option requires convergence for validity.

| Method | Force coverage | Sign | Max width (N) | Reject +0.02 | Reject ±0.005 real or imaginary |
|---|---:|---:|---:|---:|---:|
| uniform | 36/36 | 34/36 | 1.94e-22 | 30/36 | 0/24 |
| modal | 36/36 | 36/36 | 5.03e-23 | 36/36 | 0/24 |
| local | 36/36 | 36/36 | 2.59e-23 | 36/36 | 24/24 |

The smaller offsets apply to the lowest pilot scale with four missing
angles per side. All surviving biased intervals missed the independent
truth. This tests specific offsets only. A passing residual test still
does not establish feasibility.

上表为附加两极时的同批合成复算。默认局部界用缝中心名义场、导数界和
各系数误差之和限制整缝场幅，再乘响应 L1 误差。最多 16 轮，每次只保留
更紧的有效外界。无 L1 半径时按逐模界传播。小偏移仅检验低标度重遮挡
档，所有未拒绝的有偏区间均漏真值。特定偏移下拒绝成功不能证明相容性。

### Calibrating coherent pole backgrounds / 两极相干背景标定

```sh
python -I tests/slit_pole_ports.py
python benchmarks/slit_pole_ports.py
python benchmarks/slit_pole_ports.py --export | python -I -m os_photonics.slit_pole_ports
```

The installed solver takes the visible flat-bin pilot and signal frames
plus `forward` and `backward` records. Each pole has three balanced
four-step frames `signal`, `blank`, `pilot` and known injected complex
`input` p. Require a matched stationary complex gain h and background b
within a pole, calibrated ideal steps and independent Poisson events.
For a=hS+b, c=hp+b estimate S=p(a−b)/(c−b). Return unresolved when
pilot contrast might vanish. For q=(a−b)/(c−b), the common blank error
has weight |q−1|. Set `shared_blank=False` to relax it to |q|+1.
The blank is a coherent observation. Stable additive dark counts per
port cancel in expectation between opposite phase steps. Split the
family risk across all frame quadratures. The visible gain disk,
point-pole assumption, exact drive and angular tail remain external.

[Registered synthetic counts](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227098187)
at the largest obstruction covered the two poles and force in all 24
cases for both treatments. At scale 1e11, pilots +1 and −1 gave 6/6
and 5/6 sign decisions with the shared blank, 5/6 each with relaxation.
Maximum widths were 1.56e−22 and 1.69e−22 N for the shared blank.
At 1e14 all signs resolved, maximum shared width 2.41e−23 N.
Forcing the blank centers to zero missed the poles and failed the
angular residual in 24/24 cases.

每极给出信号、相干空白和已知复注入的平衡四相计数。假设该极三帧的
复增益与相干背景不变，理想步进、独立泊松事件、各端口暗计数均值稳定。
空白与暗场不同。用同一空白作两次差分，传播其共同误差。重遮挡下两种
处理都覆盖 24/24 组合成两极和力，共用空白判号 23/24，分开放宽为
22/24。将空白中心误设为零时 24/24 不相容。仍需外部给出可见通道
增益界、角谱尾界、精确驱动及绝对点场假设。

### Finite pole collectors / 有限极区收集孔径

```sh
python -I -m os_photonics --python-example slit_pole_ports | python -I -m os_photonics.slit_pole_ports
python -I tests/slit_polar_installed.py
python -I tests/slit_pole_ports.py
python benchmarks/slit_pole_ports.py --annuli
```

The standard-library installed example comes from the first
`--annuli --export` case. Set `annuli_deg=[[0,1],[0,1]]` for uniform
solid-angle means over 1° caps, or specify inner and outer offsets from
each pole in degrees, independently. The model collects coherent S1
in a matched basis, weighted by sin θ, without polarization mixing.
Use `slit_annuli.solve` on calibrated disks or the raw port interface.
The top-level pole disks describe the measured means. Inspect
`force.point_disks` for the reconstructed point values. The solver fits
S1 including the analytic ring moments, then adds the fitted point
minus mean correction to each observation. It keeps the common visible
gain, inverse defect, detector uncertainty and angular tail. The final
force bound relaxes correlations between recovered points and slits.

[Registered synthetic independent quadrature](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227155375)
covered both point fields and force in 36/36 cases. Cells report sign
decisions and maximum width in N out of six. Treating the means as
points missed the pair in all 36, rejected 12 scans and covered the
force only in the six low-scale 0–1° cases.

| Scale | 0–1° | 1–4° | 4–10° |
|---|---:|---:|---:|
| 1e11 | 6, 1.60e-22 | 5, 1.80e-22 | 2, 3.07e-22 |
| 1e14 | 6, 2.45e-23 | 6, 3.25e-23 | 6, 8.24e-23 |

安装样例只需标准库。分别输入距前后极点的内外角（度），假设基底匹配、
无偏振串扰且按立体角均匀相干收集 S1。顶层两极读数为环带均值，力结果
中的点场盘由解析环带矩和可见场恢复。最终力界放宽点场与可见狭缝的
相关性。表中为六例判号数和最大宽度（N）。合成两极点场及力均覆盖
36/36。误作点场时两极联合覆盖 0/36，拒绝 12 例，力仅覆盖 6 例。

### Nonuniform annular receivers / 非均匀环带响应

For each pole write μ = x + d u, where μ is the cosine of angular
offset, x is the midpoint of its range, d its positive half span,
and u runs from −1 to 1. The complex response H is normalized so
its mean under du/2 is one. Set `annular_l1` to two external bounds
on the mean of |H−1|. To measure the mean of uH, supply `ramps` with
`forward` and `backward` four-step frames for an injected field u using
the same blank, gain and pilot. Calibrated disks can instead be passed
as `annular_moments` to the annular solver.

For mode m, multiply the L1 bound by d m². With a first moment, also
bound the Taylor remainder using d² m²(m²−1)/6 times the L1 bound,
plus the linear measurement error. Choose the tighter representation
per mode and account for response mass in the tail.

Run `python benchmarks/slit_pole_ports.py --ramp` and
`python -I tests/slit_pole_ports.py`.
[Registered synthetic scans](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227223074)
with L1 bound 0.31 covered both point fields and force 24/24, with
or without the ramp. Signs went from 0/24 to 19/24 with the extra
frame per pole. All 24 moment pairs covered. Maximum widths decreased
from 6.11e−21 to 3.13e−22 N. Assuming uniform response missed the
pair in all 24, covered force only 6/24 and triggered no rejections.

令 u 为距极点角的余弦在环带内线性归一到 [−1,1] 的坐标。外部给定两极
归一化复响应相对均匀的 L1 差界，可再注入 u 测首矩，使用相同空白和
复增益。逐模选择直接界和首矩加泰勒余项界。合成数据中 L1 界 0.31
时两种方法均覆盖 24/24，两极各加一次标定后判号由 0/24 增至 19/24。
误设均匀时力只覆盖 6/24，未触发残差拒绝。

### Independent annular energy / 独立环带能量

Pass `annular_power` with `forward` and `backward` light and dark
records accepted by `slit_energy.monitor`, omitting risk. These must
measure the integrated response intensity |h|² E|H|² in the same units
as the calibrated pilot, with the coherent background excluded. The
detector must integrate local power before coherent mixing. Normalizing
the upper intensity by a lower bound on |h|² gives U. Then E|H−1|
is at most √(U−1) by Cauchy–Schwarz. If the ramp moment M is measured,
U must also reach 1+3|M|² for some M in its disk. Set the total alpha
once, including both light and dark observations. Omit `annular_l1`.

Run `python benchmarks/slit_annular_energy.py` and
`python -I tests/slit_pole_ports.py`.
[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227271998)
covered energy, both points and force 48/48 with and without ramps.
Ramps increased sign decisions from 2 to 37 and reduced the largest
width from 4.37e−21 to 3.18e−22 N. Underestimating energy by 1.6%
missed true energy 48/48. The moment test rejected all 24 mixed
profiles but none of 24 even profiles. Their force intervals still
covered by coincidence. Do not infer calibration from force alone.

两极独立亮暗帧须在相干合束前积分局部强度，排除相干背景，量纲与注入
标定一致。由强度上界与复增益下界推响应能量上界，再用柯西不等式得
L1 差界，首矩提供能量下界。总风险含亮暗帧。合成能量、两极和力均
覆盖 48/48，附加首矩后判号数由 2 增至 37。能量低估 1.6% 时，混合
响应 24 例全部拒绝，偶响应 24 例无一拒绝。偶响应力仍覆盖，不能用来
证明标定可靠。

### Higher annular moments / 高阶环带矩

With both ramp and power data, pass `legendre` as a list of paired
`forward` and `backward` frames for P₂(u), P₃(u), … in order, through
at most P₆₄. Supply the exact unscaled Legendre injections in the same
complex basis. The solver expands each angular mode in that basis.
The disk for Mⱼ = E[HPⱼ] supplies a lower bound on (2j+1)|Mⱼ|².
Subtract these lower bounds from the energy upper bound and apply
Cauchy–Schwarz to the unmeasured modes. Inspect `annular_basis` for
the measured disks and upper bounds. Extra injections consume frames
and a share of the total risk.

```sh
python -I tests/slit_pole_ports.py
python benchmarks/slit_annular_energy.py --basis
python benchmarks/slit_annular_energy.py --cubic
```

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227317324).
Adding P₂ retained 48/48 coverage of energy, poles and force, 37/48
signs and reduced maximum width from 3.18e−22 to 3.12e−22 N. The
1.6% energy bias was rejected in 48/48 cases, up from 24/48.
For a pure cubic perturbation, stopping at P₂ rejected 0/24 biases.
Adding P₃ rejected 24/24. Both covered 24/24 unbiased inputs and
decided 19 signs. Maximum width increased slightly from 3.032e−22
to 3.034e−22 N. Higher unmeasured modes can still hide a bias.

在首矩和强度帧之外依次注入未缩放的勒让德多项式，从二阶起至多
六十四阶。按各阶矩盘给出投影能量下界，剩余能量约束未测阶次。
加二阶后合成偏差拒绝数由 24/48 增至 48/48，判号仍为 37/48。
纯三阶扰动时二阶拒绝 0/24，加三阶后拒绝 24/24，判号均为 19/24，
最大宽度略增。仍无法排除更高未测阶次的影响。

### Incident ratio at the same acquisition / 同次采集的反向光比

Instead of an exact `counter`, give a complex disk with `counter_radius`.
For raw data, omit both and set `drive` to the arguments of
`slit_counter.calibrate` except alpha and command. Use matched forward
and reverse four-step monitor frames measuring the actual ratio in
the scan phase convention. The visible and annular fields already
contain this ratio. Its radius r contributes 4r times the upper
backward S1 magnitude inside the extinction scale. The tail must
apply to the actual illumination. This bounds the acquired force
and cannot predict a different drive.

Run `python benchmarks/slit_annular_drive.py` and
`python -I tests/slit_pole_ports.py`.
[Registered synthetic drive](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227368523)
used i(1+0.0003 exp(0.61i)), with a tail from the actual synthetic
drive. Assuming i covered only 36/48 forces. The 0.0004 prior and
the monitor covered 48/48 ratios and forces. Signs increased from
8 to 35 of 48 and maximum width fell from 7.87e−22 to 3.43e−22 N.

同一批可见光场和环带场已含实际反向光，只在消光项额外传播入射比盘。
可给定外部盘或独立正反向四相监控帧。合成标称值只覆盖 36/48 个力，
外部盘和监控均覆盖 48/48，判号数由 8 增至 35。算例尾界取实际合成
驱动，应用时需另行保证尾界有效，不能据此重定向驱动。

### A radial prior for the driven tail / 径向先验与驱动尾界

```sh
python -I tests/slit_tail.py
python benchmarks/slit_annular_drive.py --envelope
```

In the installed `slit_pole_ports` example remove `amplitude_tail`
and pass `radial_envelope=dict(source="synthetic",radius_max_nm=145,
real_min=1.1,imag_max=.2,abs_max=2)`. Or call `slit_tail.bound`
with these fields plus wavelength_nm, order, counter and optionally
counter_radius. Require a passive nonmagnetic isotropic sphere in vacuum,
with piecewise smooth radial n throughout, Re n ≥ real_min > 0,
0 ≤ Im n ≤ imag_max, |n| ≤ abs_max. The bounds are external assumptions.
An unresolved result gives the failed sufficient condition. No inference
of a radial profile from raw counts is made.

Use the [interior and exterior inequalities](radial_tail.md) with
b = maximum radius throughout, M = abs_max², e = real_min²−imag_max².
The same integration by parts holds across the smooth pieces and
interfaces. Use upper bounds for x and the monitored drive magnitude
since the exterior majorants increase with both. The implementation
uses rational arithmetic for supplied binary inputs, π < 355/113,
1/√2 > 0.7071067811865475 and exp(t) ≤ 1+t+t²/[2(1−t/3)] for
0≤t<3. Round the amplitude up. This covers omitted fields in both
channels, without controlling arithmetic elsewhere in the scan.

[Registered synthetic envelope](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227413666)
at order 8 kept the same raw frames and withheld the true profile from
the estimator. At radius ceilings 145, 170 and 205 nm, all 48 forces
per group were covered. Signs numbered 35, 35 and 32. Maximum
amplitude bounds were 2.45e−10, 7.14e−9 and 1.37e−6. Independent
order 8 versus 16 changes at 257 angles fit each bound plus 1e−12.
At 245 nm all 48 failed the interior sufficient test.

可用径向先验替代外部振幅尾界。真空中无源非磁各向同性球的分段光滑
径向折射率须在全域满足给定范围。用半径上限和实部、虚部、模长范围
检验内场条件，以驱动盘最大模和有理外界求两通道尾项，未涵盖读出过程
其他浮点误差。八阶合成盲算中半径上限 145、170、205 nm 各覆盖 48/48，
判号 35、35、32 例。245 nm 全部未决，不能由此判定物理失效。

### Stronger sufficient tail test / 更紧的尾界充分条件

Pass `prefix=True` in the radial envelope. With a=real_min, b=imag_max
and N=abs_max use Re(1/ε) ≥ (a²−b²)/(N² min(N²,a²+b²)) when a>b.
This follows by bounding cos(2 arg n) and |n| independently and
keeping the stronger of that and the original estimate.

For omitted j≥l, the irregular residual term of index p is proportional
to v+(j−2p)u. Through p=⌊l/2⌋ the series coefficients are positive
and both multipliers are nonnegative. Their sum cannot decrease the
leading lower bound because Re(conj(u)v)≥0. For later p through l
propagate absolute term ratios x²/[2p(2l−2p+1)] and charge each term
with weight 1+2p/l. For p=l+k, k≥1, bound the remaining sum relative
to term l by h(3D+2D²/l), summing hᵏ(3+2k/l). Still require h<1.

Run `python benchmarks/slit_annular_drive.py --prefix` and
`python benchmarks/slit_annular_drive.py --independent`.
[Registered replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227463724)
at order 8 covered all 48 forces per group at 205, 245 and 300 nm,
deciding 32, 30 and 0 signs. At 365 nm the series test failed in
all 48. At 245 nm order 10 covered 48 but decided only 14 signs
despite a smaller tail. Independent radial integrations at actual
205/245 nm passed 16/16 angular comparisons over 257 angles against
order 16, allowing 1e−12 rounding. The earlier default 245 nm test
still fails the interior criterion.

启用新选项后，将折射率相角和模长分开估计，并保留不规则级数前段
对边界量的非负贡献。八阶时 205、245、300 nm 三档各覆盖 48/48，
判号 32、30、0 例，365 nm 全部未决。245 nm 十阶虽减小尾界，却仅
判号 14 例。独立高阶对照 16/16 通过，原默认 245 nm 条件仍未通过。

### Visible pixel power / 可见像元功率

In `slit_pole_ports.solve` or `slit_response_matrix.calibrate_pixels`
set `flat_bins=False` and add `S1_power` and `S2_power` to each pilot
row. Use matched local light/dark readings with the same normalization
as the integrated bin amplitudes. Measure the integrated intensity
over the whole pixel before coherent averaging. The solver subtracts
the lower energy in the bin means from the intensity upper bound for
each pixel. Propagate the largest residual within each polarization.
Use `pool_energy=True` to substitute the maximum total energy for all
angles after checking local consistency. The family risk includes both
light and dark observations.

Run `python -I tests/slit_pole_ports.py` and
`python benchmarks/slit_pixel_energy.py`.
[Registered synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227519884)
retained all 48 energies, point pairs and forces with both power
treatments. Neither decided **any** signs. Maximum widths for 4 and
16 bins fell from 6.22e−21 and 1.74e−21 N with pooling to 5.72e−21
and 1.41e−21 N with individual caps. Incorrectly assuming flat bins
also happened to cover all forces and decided 15/24 and 2/24 signs.
Those decisions lack support. The fixed total pilot scale does not
imply a fixed count total.

若无法保证段内平坦，每个角度和偏振独立提供合束前局部功率及暗场帧。
逐像元扣除已测复均值的能量下界，按偏振取最大剩余能量。逐像元和
全局放宽方案在合成实验中均覆盖 48/48，均未判号。误设平坦虽碰巧
覆盖，四段和十六段分别给出 15 和 2 个判号，不能据此采信平坦假设。

### Full-slit injections / 全缝注入

Set `edges=None`, `flat_bins=False`, and `pixel_masks=[0.,0.,0.]`
for full-slit visible pilots 1, x, (3x²−1)/2 with x the normalized
angular displacement from −1 to 1. For two pilots omit the final entry.
Each entry is an external L2 field error bound in dx/2. Supply the
matching four-step frames and total energy records per pixel. Power
bounds each mask perturbation by Cauchy–Schwarz and checks the minimum
energy implied by the measured moments. Approximate the angular cosine
through degree p−1 for p pilots. With h the angular half width in
radians the residual at mode m is bounded by
√E (mh)ᵖ/(p!√(2p+1)). Propagate both this and the moment errors.

Run `python benchmarks/slit_pixel_masks.py` and
`python -I tests/slit_pole_ports.py`.
[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227577132)
kept the previous four-bin visible signal frames. At the same total
pilot scale, two and three exact masks decided 5/24 and 20/24 signs,
versus 0/24 with the four-bin energy model. Maximum force widths
were 7.44e−22 and 2.97e−22 N. Summed pilot counts increased by
41.15% and 25.46%. With 0.001 L2 allowance on every mask, both
decided 0/24. All four analyses covered the energies, pole pairs and
forces. Actual injections were ideal in these simulations.

全缝注入常量、斜坡或再加二阶勒让德项，每个输入单列 L2 误差，需逐像元
总功率。按掩模数截断角函数泰勒式，传播余项及测量误差。在同先导总标度
下，二、三掩模判号 5/24、20/24，但先导实际计数增加约 41.15%、25.46%。
对每个理想输入放宽 0.001 后均为 0/24。四种处理均覆盖合成能量、端点和力。

### Pricing three full-slit masks / 三掩模计数定价

Use `slit_exposure.mask_design` with an independent segmented pilot,
its edges, angular order, slit half width, budget fraction and scale
limits. It estimates each full-slit field from the bin means, prices
the four balanced steps at unit reference and sets one exposure per
mask for all visible pixels. With v = order × half width in radians,
weight the worst square-root count rates by 1, v, v²/3. Compare
`equal` and `designed` at the same estimated count cost. The inverse
square-root objective is a proxy. The actual budget can differ.
Acquire fresh full-slit frames for inference.

Run `python -I tests/slit_exposure.py` and
`python benchmarks/slit_mask_budget.py`.
[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227640002)
used mask error limits 2e−7, 1e−4, 1e−3, with constant complex
perturbations at 80% of each limit. Equal and designed exposures
covered all 24 point pairs and forces, decided 18 and 20 signs and
reached widths up to 3.18e−22 and 3.11e−22 N. Mask pilot counts
were 98.008–98.073% and 98.002–98.027% of the segmented pilot
counts. This excludes the planning acquisition. Using 0.001 for
all three limits gave no signs. Ignoring the perturbations still
happened to cover both sets, with 20 signs in each.

以独立分段先导预估三掩模各自的计数率，按近似灵敏度分配曝光，须用
新计数推断。三掩模误差界分别为 2e−7、1e−4、1e−3 时，等曝光和优化
分配均覆盖 24 例两极和力，分别判号 18、20 例。新先导实际计数约为原
分段先导的 98%，不含前期定价采集。放宽到统一 0.001 后均未决。

### Independent mask null / 掩模独立零差标定

Replace `pixel_masks` with `mask_monitor`, providing a source, two or
three light/dark `frames`, matching L2 `transfer` limits and
`common_masks=True`. Each frame measures integrated intensity in a
difference port between the actual injected field A and a matched
reference P+d. Require the same masks at all visible pixels and an
external bound on the norm of d including any monitor-to-pixel change.
Take the square root of the power upper bound and add the transfer
limit. Use `slit_pole_ports.mask_bounds` with alpha for standalone
calibration. No scalar power reading alone supplies the required
phase-matched reference.

Run `python benchmarks/slit_mask_null.py` and
`python -I tests/slit_pole_ports.py`.
[Registered synthetic null](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227685562)
at scales 1e13 and 1e16 covered all 48 mask triples, pole pairs and
forces. With transfer 5e−8, signs numbered 12 and 20 out of 24 and
maximum widths were 3.80e−22 and 3.09e−22 N. Transfer 1e−5 gave 6
and 10 signs. Ignoring transfer missed every high-scale mask triple,
though every force happened to be covered. The assumed scales and
reference accuracy have no experimental verification here.

独立测量实际掩模与匹配参考的差场积分功率，亮暗帧给出功率上界，
开方后加参考及传递误差界。各可见像元须共用掩模。合成两档三掩模、
极点与力均覆盖，判号 12、20 例，传递放宽后为 6、10 例。忽略传递
时高档三掩模联合覆盖 0/24，力却仍全覆盖。所设标度和参考精度未经
实验验证。

### Pairing the four-channel cycle and polar force / 四通道与极角力交叉核对

```sh
python -I tests/slit_pair_force.py
python benchmarks/slit_pair_force.py
python benchmarks/slit_pair_force.py --export | python -I -m os_photonics.slit_pair_force
```

Pass raw `family` inputs for `slit_counter.cycle` and raw `direct`
inputs for `slit_pole_ports.solve` including its drive monitor. Require
the same sample, illumination, origin, phase and basis with `matched=True`.
Supply a combined alpha and a separate model force error allowance
`force_error_N`. First test the two incident ratio disks in a common
phase convention. Disjoint disks are a measurement mismatch. Otherwise
compare the family interval expanded by the allowance against the
direct interval. Exclusion concerns only the joint hypothesis that
the uniform model also predicts this force to the stated tolerance.
Overlap remains unresolved. Requires the Node backend for the cycle.

[Registered synthetic pairing](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227736439)
exactly reproduced the installed cycle input and added a homogeneous
control. At 532 nm and 142.08 nm radius, all four matched pairs covered
the independent force in both intervals, with zero model force
allowance. At high scale the direct intervals in 10⁻²² N were
[−1.653,−1.154] for the graded sphere and [0.359,0.857] for the
control. Both low-scale direct intervals contained zero. Reversing
the monitored drive gave four mismatches before any force comparison.
The original 1e−4 discrepancy family remains unexcluded.

要求同一球、光照、原点、基底与相位，另给模型力误差限和总风险。先
比较两路监测反向比盘，再比较力。排除仅涉及额外要求均匀模型准确预测
同球力的联合假设。四组匹配合成都在两个区间内覆盖独立力，高档直接读出
能判别渐变负力和均匀正力，低档均跨零。故意反向的四组在比较力前均被
识别。区间相交未证明存在解，原 1e−4 族仍未排除。

### Installed paired replay / 安装后双路复算

```sh
python -I -m os_photonics --python-guide slit_pair_force
python -I -m os_photonics --python-example slit_pair_force | python -I -m os_photonics.slit_pair_force
```

Use the installed Python package and Node. The archived synthetic
example pairs the original `slit_counter` input with the high-scale
graded scan above, selected after the experiment. The direct half
alone also runs through `slit_pole_ports` without Node. Inspect
`drive_gap` in dimensionless complex amplitude units, `gap_N` in
newtons and both input-specific diagnostics. Here the common interval
is negative, but status remains unresolved because two outer intervals
overlap. Regenerate the supplemental input in the source checkout
with `python benchmarks/slit_pair_force.py --archive`.

离线样例复用原四通道先导计数，并补充实验后选取的高标度渐变球环带
原始读出。双路复算需要 Node，单独复算直接力只需 Python 标准库。
先读反向比盘间距，再读力间距及分支诊断。共同力区间为负，两个外包
相交仍未证明存在相容球，状态为未决。

### One common incident ratio / 单一共用反向比

With `common_drive=True`, require a single fixed complex ratio in the
two matched acquisitions. Map both disks to the same incident phase
convention. For centers a,b and radii r,s, enclose their intersection
at ta+(1−t)b with squared radius tr²+(1−t)s²−t(1−t)|a−b|².
Minimize over 0≤t≤1 and charge center rounding. Replay both chains
on this disk, including the family force command and any readings
that use it. The raw risk allocations stay fixed. The returned
`drive_gap` refers to original disks, while the two nested reports
use the shared disk. The enclosed intersection need not equal a disk.

Run `python -I tests/slit_pair_force.py` and
`python benchmarks/slit_pair_force.py --common`.
[Registered synthetic replays](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227837123)
kept all four original signs of the joint intervals (three decisions,
one unresolved) and rejected all four reversed drives. Replacing
the direct monitor alone with scale 1e8 gave four further matched
cases. Their direct signs increased from 0/4 to 2/4, joint signs
from 2/4 to 3/4. Both treatments covered the drive and joint force
in all eight matched cases. The extra cases reuse signal data and
are interpreted per pair.

同一固定反向比时，先将监测盘变到同一相位约定，再将交集的外包盘送回
两路重算，保留原始风险分配。原四组联合判号数保持 3/4，错配四组均
拒绝。仅将直接监控降至 1e8 的附加四组，直接判号 0/4 增至 2/4，
联合判号 2/4 增至 3/4。复用信号帧，仅逐对解释。

### Predict under a second illumination / 跨照明预测

Set `predict_drive=True` in `slit_pair_force` only when the second
drive may differ. Keep the same sphere, wavelength, phase convention,
basis and forward irradiance (`matched=True`). Leave the four reading
groups and their monitor errors intact. Evaluate the family force
under the direct monitor disk using the reversal law
F(z) = (1−|z|²)F(0) + Im(z)F(i). The original `drive_gap` is diagnostic.
This mode excludes `common_drive=True`. A force gap tests only a joint
model with the specified transfer discrepancy.

[Registered synthetic check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8227908669)
via `python benchmarks/slit_pair_force.py --predict` prints grouped
intervals in N. The two additional ratios .6+.3i and −.4−.6i gave
8/8 positive intervals for both paths, four graded and four uniform.
Reusing the old force missed all eight. The original and reversed
ratios gave 4/4 graded and 1/4 uniform joint signs. Across these
16 cases each path covered all reference forces after transfer and
no intervals separated. The .05 budget covers each block of eight
separately with two phase cycles at .05/6 each and eight direct
scans at .05/12 each.

允许第二照明改变时，显式开启预测，保留同球、波长、相位、基底及正向
辐照度，原四路读数和误差不动，仅用第二路监控盘计算力，不可同时启用
共盘。原盘距只作诊断。新增两复比下渐变和均匀球各四项，两路均判正，
沿用原预测八项全漏。原复比及反向组联合判号渐变 4/4、均匀 1/4。
预测后两路各覆盖 16/16，无分离。两批各八项分别按 .05 风险解释。

### One sphere across polar scans / 跨照明共用球参数

After installation with Node, SciPy and NumPy, run
`python -I tests/slit_common.py` and `python benchmarks/slit_common.py`.
Pipe the latter with `--export` into `python -I -m os_photonics.slit_common`
to replay one group. Use a single phase cycle in `family`, an array of
monitored annular scans in `direct`, and a total risk `alpha`. Count
the cycle once. Require `matched=true` for one sphere, vacuum wavelength,
lab basis, phase origin, absolute S1 normalization and forward irradiance.
Reverse ratios may differ. Supply absolute `pole_error` including margin,
`force_error_N` and a positive conversion `force_scale_per_N` for the
force residual only.

The cycle returns a necessary plane [b,p,Re q,Im q] for normalized radius
x and complex index perturbation u, with p x + Re(q u) ≥ b. Compare
forward and backward complex pole disks with Mie coefficient enclosures,
charging drive radius times the opposite single-beam pole bound. Project
each residual onto `phases` directions. Add the cycle plane and then both
force limits at each drive. A linear program proposes nonnegative weights.
For weights normalized to sum to one the lower bound on the largest
violation is weighted b minus absolute weighted p and modulus of weighted q.
The support is recomputed on the full index disk. A positive value in
any subset excludes the joint assumptions, while a nonpositive value
cannot establish feasibility. Ordinary floating point applies.

[Registered synthetic trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228143857)
kept the two earlier batches of eight (risk .05 per batch, not pooled).
All 16 independent numerical endpoint pairs and forces were covered.
At pole error 1e−4 plus 1e−7 margin, 32 directions, zero force allowance
and scale 1e18/N, single-drive poles excluded the uniform model in
7/8 graded cases. Low-scale −.4−.6i remained unresolved.
Four drives together gave pole lower bounds 1.3463e−4 and 2.7088e−4
above allowance at low and high scale. Adding the cycle raised the first
to 1.4085e−4. Adding force changed neither. Both uniform controls stayed
unresolved. This relies on new absolute pole data. The original cycle
alone remains unresolved.

共用半径、复折射率、正向辐照度、基底和相位参考，分别使用各次反向比监测。
极点复振幅另要求绝对误差不超过 1e−4，计入 1e−7 余量。数值优化仅提议
乘子，在完整折射率盘上重算最大违反量下界。原两批合成数据各八项，
每批风险 .05。独立数值极点和力均覆盖。逐照明渐变球排除 7/8，
四照明联合后两档都排除，均匀对照两档未决。新增极点约束不能重判原
四通道，非正下界不证明存在共同解。

### Uniform candidate for the original cycle / 原四通道的均匀球见证

With SciPy and NumPy run `python benchmarks/slit_uniform.py`, then
`python benchmarks/slit_uniform.py --frozen` to bypass the optimizer.
Use `slit_uniform.predict` for S1 rows with one reverse ratio per row and
common complex quadrature weights (including the slit response).
The weights are normalized by their sum. Use `search` with known
normalized observations, nodes in [−1,1] and the cycle study to propose
a common radius, index, complex gain and offset. It fits no differential
errors. Check bounds, truncation and residuals independently.

[Registered synthetic test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228215723)
uses the known generating calibration and noiseless signals of the archived
cycle. It keeps reference axes, actual slit, block centers, mask errors,
drift and monitors fixed. Each allowed complex residual is applied to the
normalized prediction before restoring throughput, block gain and drift.
All 178 Poisson means per sample lay in simultaneous intervals
(.025 risk each sample). This checks consistency with archived counts
using known latent inputs. It does not estimate those inputs from data.

SLSQP did not report convergence for the graded case. Its candidate gave
2.365e−5 maximum error including 1e−7 margin. A separate rounded replay
at 142.0999 nm, index 1.500029+.010108i, gain .999553−.000536i and
zero offset gave row errors (1.9625,2.2014,2.9760,2.9773)×10⁻⁵.
With margin the maximum 2.9874e−5 remains below 1e−4. The uniform
control also passed. Closed Mie order 12 and DOP853 order 16 at 16,
32 and 48 Gauss nodes per segment differed by less than 1e−13.
The rounded candidate predicts −1.646e−22 N against −1.398e−22 N.
No force or extra pole observations entered the fit. This is a numerical
witness for the original synthetic cycle, with no optimality claim.

使用原合成生成标定和无噪声场，逐行加入允许的复数偏差后还原计数均值，
两样品各 178/178 在同时区间内。未从计数估计未知标定。渐变样例优化
未报收敛，另固定舍入候选复算，含余量最大误差 2.9874e−5，满足原
1e−4 要求。闭式与独立径向积分复算一致。原四通道可相容，仍有力值偏差。
新增极点数据不在此次拟合内。无最优性、实测或连续误差证明。

### Transfer of inferred pole pairs / 极点复标定

In `slit_common.compare`, optional `pole_transfer` contains a common
`radius` below one and `labels`, one dictionary per scan mapping
`forward` and `backward` to nonempty strings. A label shares one complex
multiplier within that radius of unity. This maps the model pole plus
allowed discrepancy to the inferred pole convention. Charge the product
of transfer radius with all field variation, drive motion and discrepancy.
Retain the linear coefficient for each label when bounding projections.
This tests additional registration **after** inversion. Errors in the
raw annulus calibration or visible detector need their own propagation.
A nonzero radius disables force comparisons because nominal absolute
force calibration may no longer apply. The nested direct results are
nominal diagnostics only.

[Registered synthetic sensitivity](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228296873)
via `python benchmarks/slit_pole_gain.py` reuses the original counts.
At 1e−4 transfer radius, separate labels per point gave a low-scale
graded pole bound −4.39e−6. Adding the original cycle yielded +5.39e−5.
Sharing labels per pole, per drive or globally gave positive bounds
even before adding the cycle. The high-scale graded case was excluded
in all four groupings. At .001 and .01 all were unresolved, as were
all uniform controls. No physical calibration precision is inferred.

可用标签指定两极、各次照明之间共享的复增益，计入交叉误差。
此项仅限反演完成后的基底传递，不替代原始环带和探测器误差。
非零半径下不用名义力判别。合成低档渐变球在 1e−4、逐点独立时
仅极点未决，加原投影后排除。其余三种共享方式仅极点即可排除。
.001 和 .01 时均未决，均匀对照始终未决。

### A shared post-inversion transfer witness / 共享极点传递见证

Run `python benchmarks/slit_transfer_witness.py` with SciPy and NumPy.
The [registered check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228369242)
adds one shared complex multiplier within .001 of one to the four
illumination experiment. It compares the noiseless reference endpoints
with the model after inversion. The original four-channel calibration
is as above. At each reverse ratio z the two pole discrepancies are
d + z reverse(d) for one single-beam pair d, because reversal exchanges
the S1 poles and a shared scalar commutes with reversal. Verify this
again using independent radial solves per illumination.

For the graded sample the fitted multiplier was .99954834−.00050760i.
The worst error over all twelve complex readings including margin was
2.524e−5. Closed and independent fields differed by less than 1e−13.
Both samples retained 178/178 original cycle means. The fitted force
was −1.660e−22 N against −1.398e−22 N. Neither the full polar raw count
set nor the force was fitted. A witness for these reduced observations
cannot establish compatibility with all the raw measurements.

同一个复传递乘子可与 S1 极点交换对易。按单束差值合成四种照明
的偏差，与逐照明独立求解相符。渐变球十二个复读数最大误差含余量
2.524e−5。证据限于原四通道和反演后无噪声极点，未拟合完整极角
计数或力。

### Minimum shared transfer radius / 共用传递所需的最小半径

Call `slit_common.registration_limit` with the same inputs and a
positive `steps` count, or add `steps` to the module JSON. Set the
largest search radius in `pole_transfer`. Inspect `history`.
`excluded_through` is the largest sampled positive radius with a
positive recomputed lower bound, or null. Exclusion extends downwards
by nesting. Bisection can miss stronger exclusions. No unresolved
trial gives a feasible upper bound.

[Registered numerical example](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228409119)
via `python benchmarks/slit_registration.py` starts from .001 and
bisects ten times. With 32 and 64 angular supports the graded data
excluded through .00021289 and .00041015 at low and high scale
respectively. A separate constrained fit against the synthetic true
values gave an upper bound .00048612 in both cases, including 1e−7
margin in the maximum residual 9.991e−5 or less. The inferred drive and
pole disks contained the reference values. The uniform controls admitted
unit transfer. These numerical bounds apply to the reduced cycle and
pole problem only. The two groups reuse the same cycle data.

以传递半径的嵌套性，把正下界对应的排除向下延伸。二分未排除点不能
当作上界。合成渐变数据在低、高计数档分别排除至 .00021289、
.00041015。另用合成真值构造共同见证，给出 .00048612 上界。
均匀对照可以单位传递相容。仅适用于降维后的原四通道和极点盘。

### Independent phase reference for pole transfer / 极点独立相位参考

Use `slit_registration.solve` or run
`python benchmarks/slit_registration_monitor.py --export | python -I -m os_photonics.slit_registration`.
This reduced interface takes the original `family`, a list of `scans`
(source, wavelength_nm, irradiance_W_m2, alpha, drive, forward, backward)
and one `monitor` in slit_counter format with unit command implied.
Supply absolute disks for the reverse drive and both extracted S1 poles.
The monitor maps model poles to the observed convention. Divide both
pole disks by the measured complex ratio center. Keep the relative
radius as a shared disk. Require `matched=true` for stationary common
transfer, source conditions and specimen. Supply combined `alpha` and
absolute `pole_error` including margin. No force comparison is made.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228457917)
via `python benchmarks/slit_registration_monitor.py` multiplies the
extracted disks by 1.00045 exp(.00053i). Independent reference counts
cover this ratio 12/12. The 1e8 scale left both graded cases unresolved.
At 1e10 and 1e12 both were excluded, and all homogeneous controls
remained unresolved. Reusing the forward reference as the reverse
reference missed the ratio 4/4, falsely excluded both controls and
missed both graded exclusions. Risk .05 applies per group only.

在反演后给极点盘加入共同的相位、幅度偏移，独立监测盘 12/12
覆盖。低标度未能判别，中、高标度都排除两档渐变，均匀对照未决。
错误复用正向参考使两档均匀球都被误排，还漏掉两档渐变。每组单独
解释风险，不把参考监控等同原始环带标定。

### Uncertain annulus edges / 环带边界误差

For annular receivers in `slit_pole_ports` supply `annular_edge_deg`
as two [inner,outer] absolute error pairs in degrees, forward then
backward. Every allowed annulus must remain ordered inside its hemisphere.
The calibrated complex profile applies in normalized solid-angle
coordinates at the actual edges. At fixed normalized coordinate the
cosine shift interpolates the two edge shifts. Bound each by its angular
error in radians times the largest sine on the edge interval. For a
uniform receiver charge their mean, plus their maximum times the L1
profile departure. Multiply by m² for Chebyshev mode m before propagating
through the inverse. This does not handle an unknown axis tilt.

Run `python -I tests/slit_pole_ports.py` and
`python benchmarks/slit_geometry.py`.
[Registered sensitivity](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228507125)
kept the true 4–10° edges, shifting nominal inner and outer edges by
.8 and 1 times the error with opposite signs at the two poles.
At .001° and .01° the budgeted results covered 16/16 pole pairs and
forces, settling 12 and 11 force signs. Omitting the .01° budget missed
all eight high-scale pole pairs while covering every force. With the
cycle projection and poles, both graded groups were excluded at both
error levels, and all homogeneous groups remained unresolved.

输入正反向内外缘角误差，各区间需严格有序。固定实际固角归一坐标
下的标定响应，按各阶导数界将几何误差带入反演。两档误差下极点和
力均覆盖 16/16，判号 12、11。漏计 .01° 时八组高档极点全部漏失，
力却全部覆盖。不含极轴倾斜。

### Direct visible-slit constraints / 直接使用可见狭缝

Run `python benchmarks/slit_visible.py` or pipe it with `--export` to
`python -I -m os_photonics.slit_visible`. The installed `compare` takes
the original cycle as `family`, a list of visible `scans`, total risk
`alpha`, common complex `gain_radius`, absolute `error` including
margin and `matched=true`. Require one stationary sphere in vacuum,
forward irradiance, wavelength, lab basis and common gain across
polarizations and illuminations. Use independent drive monitors,
fixed angles with finite slit width, full-slit mask monitors, energy
readings and coherent pixel pilots in the format of slit_pole_ports.
Omit all pole and force inputs. Reallocate risk to the remaining counts.

Apply the detector response matrix directly to the Mie angular modes.
For each visible S1 or S2 row, compare the integrated field against the
measured amplitude times the common gain. Include mask, profile, drive,
gain-times-count, coefficient and angular-tail uncertainties. Test
each polarization separately, both jointly and then with the cycle
projection. The model discrepancy refers to the integrated output
in absolute amplitude units. The test does not invert the angular
response or require the actual sample to have a specified modal tail.

[Registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228551411)
covered all 288 noiseless detector values across the four groups. With
1e−4 absolute discrepancy plus 1e−7 margin and 1e−5 gain radius,
either polarization excluded the uniform family in both graded groups.
Joint lower bounds above allowance were 2.3533e−4 and 2.7163e−4.
The cycle projection left them unchanged. At .001 gain radius both
were unresolved. All homogeneous controls remained unresolved.
New visible constraints leave the original four-channel witness intact.

将有限狭缝响应直接作用于球模，对两个偏振的复振幅共同约束增益，
无需力、极点或角谱反演。合成读数 288/288 覆盖，1e−5 增益半径时
任一偏振都能排除两档渐变，.001 时均未决。均匀对照始终未决。
新增可见角约束不改变原四通道见证。

### A failed joint fit across 84 complex readings / 84 个复读数联合拟合失败

`slit_uniform.predict` accepts `channel="S2"` for the meridional
component and a distinct quadrature row for each angle. Use
`normalize=False` for absolute integrated amplitudes, including
zero-throughput masks. Default S1 rows still divide by their weight sum.

[Registered synthetic joint trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228603815)
via `python benchmarks/slit_visible_witness.py` keeps the earlier
cycle and pole candidate fixed. Its fitted visible gain leaves
1.9368e−4 worst error including margin. Then
`python benchmarks/slit_visible_joint.py` fits common sphere parameters
to the original four, eight post-inversion poles and 72 visible fields,
using separate gain disks of radius .001 for the three instruments.
The graded trial converged numerically with maximum residuals
1.03073e−4, 9.9754e−5 and 1.03073e−4 before margin. Including 1e−7,
the maximum 1.03173e−4 still fails the 1e−4 target. This does not
exclude the family. The uniform control met the target despite SLSQP
not reporting convergence. Independent DOP853 and closed fields
differed by less than 1e−13.

Replay of the generating nuisance parameters retained the 178/178 cycle
means and 2536/2536 visible scan means per sample and scale. Use risk
.025 for each set, per combination. Only the retained signal, pixel
calibration, mask monitor and drive frames enter the additional count.
This mean coverage holds even for a discrepancy above tolerance and
therefore cannot establish a fit. No raw annular data or force was fitted.

原见证固定球参数后，可见狭缝最坏误差含余量 1.9368e−4。重拟合
84 个复数，三路各自共用 .001 增益盘。渐变样品最坏值含余量
1.03173e−4，超过原 1e−4。优化失败不判空，均匀样品优化未报
收敛但复算通过。已知生成标定下两组计数均值都覆盖，不能据此认定
误差达标。仅极点使用降维数据，未拟合原始环带或力。

### Known calibration across the 84 readings / 固定生成标定的支撑检验

Run `python benchmarks/slit_joint_support.py`.
The [registered numerical check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228683314)
fixes the synthetic noiseless readings, drive ratios, slit profiles and
pixel responses. Retain the common cycle angle shift, a radius interval,
an index disk and three independent complex gain disks. For each row
use the fitted residual direction and its three quadrature rotations
to propose projections. Bound the exact cosine-series response for the
chosen quadrature by affine Mie coefficient ranges plus remainders.
Charge the angular Taylor remainder and products with all gain variations.
Allow 1e−4 plus 1e−7 per complex reading in this exclusion test.

The uniform control independently matched all three operators to 4e−15
and gave no exclusions. A single prior region remained unresolved.
Splitting the radius in two and enclosing each index quadrant in a disk
excluded 5/8 regions with the cycle and visible rows. Splitting the
common ±.1° pointing interval into four further intervals excluded
all eight regions across all shifts. The smallest lower bound above
allowance was 3.069e−7, or 3.076e−7 including the poles. Visible data
alone excluded four regions. These small differences are floating-point
results at fixed quadrature. No claim covers all instrument parameters
allowed by the count data.

固定生成时的反向比、无噪声信号和孔径响应，保留三路复增益与原角偏移。
拟合仅提议方向。单区未决，半径二分、折射率四分后原通道与可见数据
排除 5/8。角偏移再四分后所有分区排除，最小超预算下界约 3.07e−7。
均匀对照均未决。仅限固定求积的浮点比较，不能判定全部原始计数下无解。

### A compatible drive change / 计数相容的入射比变化

Run `python benchmarks/slit_visible_joint.py --drive` or use
`--frozen` to replay the successful graded candidate without fitting.
The [registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228742500)
changes only the incident ratios of commands −i, +1 and −1 among the
previously fixed generating calibrations. Both −1 rows share the
changed ratio. The +i target and all four visible drives are unchanged.
Retain all variable sphere and gain parameters from the joint fit.

At relative limits 4e−6 and 1e−5 the best graded trials still missed
1e−4 with maxima 1.01916e−4 and 1.00501e−4 including margin.
At 2e−5, all 84 readings passed with maximum 9.83878e−5. The largest
distance to a monitor disk center was .623 radii. Both scales retained
178/178 original and 2536/2536 additional means within their respective
intervals. DOP853 and closed fields differed by less than 4e−15 on the
frozen trial. All three uniform trials passed independent replay despite
nonconvergence reports. This is a numerical witness under the stated
mean intervals. It preserves the earlier fixed-calibration exclusion.
The annular raw frames remain outside this comparison.

仅放开三个命令的实际反向复比，同一命令共享。前两档渐变拟合仍失败，
相对变化允许到 2e−5 时最大误差含余量 9.83878e−5。监测盘、计数
均值区间均相容。均匀对照三次优化未报收敛，独立复算均通过。
此见证使用不同标定，不推翻固定标定下的排除，仍不含环带原始帧。

### Raw annulus replay / 原始环带读数复算

Run `python benchmarks/slit_annular_witness.py` with the frozen
candidate above. [Registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228804758)
checks the actual 4–10° weighted annular fields. Count the blank, pilot,
signal, first two Legendre probes, energy and dark. The combined risk
per sample and scale is .05, allocated .025 to the cycle and .0125
each to visible and annular frames. Each instrument has a separate
absolute error limit of 1e−4 with 1e−7 margin.

With exact sample-to-pilot transfer the graded candidate misses the
annular requirement at 1.18924e−3. Under the separate hypothesis
that one extra multiplier within .001 of unity maps the sample field
including its discrepancy to pilot units, the frozen pole multiplier
gives 9.53835e−5. Independent DOP853 and closed annular fields differ
by less than 4e−15. The original, visible and annular means respectively
cover 178/178, 2536/2536 and 336/336 per group. The mean replay adds
the actual residual before checking the count intervals, even when
the residual is too large. Only the second transfer hypothesis admits
this graded witness. The homogeneous control passes both.

直接复算环带原始帧，按样品和计数档分别分配总风险 .05。环带样品
与先导严格同标定时，渐变候选误差 1.18924e−3，超限。另假定有
共用 .001 复传递盘，冻结乘子得到 9.53835e−5。原、可见、环带均值
分别覆盖 178、2536、336 项，但加入超限残差后覆盖不能算通过。
均匀对照两种假设都通过。

### Joint raw annular and visible fit test / 环带与可见共同检验

Use `python benchmarks/slit_detector_family.py` or pipe the script
with `--export` to `python -I -m os_photonics.slit_visible`.
Add `annuli`, one entry per visible scan in the same order, and one
`annular_radius`. Each entry supplies the two blank/pilot/signal
records, annuli_deg, ramps, legendre, annular_power, field_margin,
alpha and optional annular_edge_deg in slit_pole_ports conventions.
The annular and visible frames share the same drive per scan, with
matching ideal phase steps and calibrated scales. Each annular
record uses its own risk allocation. Apply one shared complex
multiplier within annular_radius of unity to the predicted annular
means including their allowed errors. The separate visible gain acts
on measured visible amplitudes. No point-pole recovery is required.

[Registered raw comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228841790)
splits each additional scan risk equally between visible and annular
records. At visible gain radius .001 the two graded groups remained
unresolved on visible data alone. Annular observations alone excluded
both with exact transfer or .0001 radius, with lower excesses at .0001
of 1.2326e−4 and 2.0209e−4. At .001 both joint comparisons remained
unresolved. No homogeneous group was excluded. These are synthetic
results under the chosen absolute normalization.

每次照明共享反向监测，可见和环带分别分配风险。直接比较复均值，
无需反演极点。可见误差盘 .001 时两档渐变仅用可见数据都未决；
环带样品传递严格或半径 .0001 时均可排除，.001 时联合未决。
均匀对照均未排除。

### Installed detector replay / 安装后探测器联合复算

```sh
python -I -m os_photonics --python-example slit_visible | python -I -m os_photonics.slit_visible
python -I tests/slit_visible_installed.py
```

The [installed synthetic example](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228887748)
reuses one high-scale graded acquisition from slit_pair_force. It
requires Node. SciPy is optional for the common-sphere support tests.
When SciPy is unavailable, the standard library proposes convex mixtures
by line searches and also averages worst rows of projected steps on
sets of up to 128 rows. Recompute support on the original disks for
every proposal. `proposal` indicates success of the optional LP only.
Different searches can produce different valid lower bounds. Read
all subset scores because the search can be weaker on larger sets.

At .001 visible gain radius both implementations left the visible
pair unresolved and excluded the family using the exact-transfer
annular data. The annular excess was 2.3783e−4 without SciPy and
2.4489e−4 with SciPy. The raw data and physical error budget are
identical. The separate fitting and synthetic generation scripts
still require NumPy and SciPy.

安装示例复用一组高档渐变球，需 Node。无 SciPy 时用标准库凸组合
搜索，并在较小问题上加投影迭代；每组乘子都回到原盘复核。proposal
只表示可选线性规划是否成功。两种实现仅可见角均未决，严格标定环带
均排除。不同搜索下界可不同，应同时查看各子集。

### One readout gain or two / 两路共用读出增益

In `slit_visible.compare`, set `annular_gain="separate"` or
`"shared"` to use model plus discrepancy equal to gain times measured
amplitude on both paths. The shared option requires equal prior radii.
The default `"transfer"` multiplies the annular model plus discrepancy
instead. Inverting the gain changes its prior disk.

For fixed complex readings, call `slit_fixed_gain.check` or use
`python -I -m os_photonics.slit_fixed_gain` with source, radius about
unity and readings containing measured, model (complex pairs) and
absolute error. Test disks for |model − gain × measured| ≤ error.
Each step finds an exact feasible center or circular intersection
for a subset, then adds a violated disk. Incompatible results include
an irreducible conflict in zero-based indices, −1 for the prior.
A compatible result includes a rounded gain and five rational pairs
in radical order x,y,u,v,q for (x+iy)+(u+iv)√q. Arithmetic is exact
on decimal strings of the parsed numbers. Computed inputs still have
numerical uncertainty.

[Registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8228964977)
via `python benchmarks/slit_shared_detector.py` left both raw-count
groups unresolved for each sample under separate or shared .001 gains.
For the frozen graded candidate and synthetic generating means, each
detector alone admitted a gain. With 1e−7 held back from 1e−4, visible
row 63 and annular row 72 conflict even without a gain prior. These
are S2 at the middle visible angle of the fourth drive and the forward
annulus of the first drive. All 80 fixed homogeneous rows admit unity.

指定 separate 或 shared 时，两路都把复增益乘在观测上。用原始
计数盘，两种校准的两档样品均未决。单独固定渐变候选和生成均值，
两路分别有解，共用时第 63 和 72 行冲突（从零计）。仅此候选与
固定均值判空，均匀对照可共用单位增益。根式交点按输入十进制
有理数复核，不能消除光场求解误差。

### Refit with one detector gain / 共享复增益重拟合

Run `python benchmarks/slit_visible_joint.py --shared`.
The [registered trial](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229029662)
uses eight finite annular averages in place of point poles and the
same measured-to-model gain on the annular and visible paths. The
fifth candidate entry is unused in this mode. With fixed drive ratios,
the graded maximum including margin was 1.12315e−4. Permitting 2e−5
changes as above gave 1.07357e−4. Both exceed the target despite
coverage of the raw count means. Holding the respective fitted sphere
fixed, no allowed detector gain can pass rows {63,72} and {18,63,72}
respectively. These decimal disk conflicts do not exclude the full
family. The homogeneous control admits unit gain. DOP853 and closed
readings agreed within 1e−13.

改用八个有限环带均值和共用读出乘子后，固定和允许变化的反向比
两次渐变拟合都失败。分别固定已拟合的球参数时，读数对和三元组
都给出明确冲突。未排除全部可能球参数。均匀球对照可用单位增益。

### Shared detector support over the prior / 共用探测器全域支撑

Run `python benchmarks/slit_joint_support.py --shared` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229062105).
Use the true finite annular and visible calibration and generated
complex means. Include an independent unit disk for every uncertain
cycle command with the two −1 rows sharing a disk. Charge the drive
products with coefficient, angle and gain errors. Project along each
fit residual and its quadrature rotations. The three score columns
are visible alone, visible plus annuli and then all channels.

With a common detector gain, splitting the radius and both index
coordinates in two excluded all eight regions for the graded case.
The two detectors alone suffice. The two choices of projection gave
minimum excesses of 1.980e−6 and 3.878e−6 for this same detector-only
problem. Adding the cycle with four pointing subintervals yielded
9.422e−6 with fixed commands and 4.480e−6 with command errors up to
2e−5. With separate detector gains, only five regions were excluded
in either complete comparison. Uniform controls excluded none.
These numbers use fixed noiseless detector inputs. The earlier raw
count uncertainty still leaves the comparison unresolved.

固定两路生成均值和响应时，共用读出增益导致渐变样品八区全部排除，
仅可见和环带已足够。加入原四通道后，固定和可变反向比条件下的
最小超额分别约 9.42e−6 与 4.48e−6。分开两路增益各排除五区。
均匀对照无排除，原始计数不确定性仍未解决。

### Raw count subregions / 原始计数的参数分区

Run `python benchmarks/slit_detector_boxes.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229108116).
Use `refine=True` to recompute the coefficient bounds over radius
halves and disks enclosing the four index quadrants. The original
cycle plane is transformed to each local coordinate system. An
incomplete or nonpassive cover cannot establish exclusion by
refinement. Region numbers use the sign of radius, real and imaginary
index offsets, respectively, with the last varying fastest.

At 32 directions with a 0.001 gain radius and the original 1e−4
discrepancy plus 1e−7 margin, the graded low scale leaves regions
4–7 open under either gain assumption. At high scale separate gains
leave 5–7 open and shared gain leaves 5 and 7. With 64 directions
both shared results remain unresolved (minimum high-scale score
−3.6855e−7). Adding the cycle projection leaves the minima unchanged.
Uniform controls leave all eight regions open. Open regions may
contain no physical witness. The noiseless exclusions above do not
transfer to these count bounds.

回到原始计数和标定不确定性后，共用增益的高计数组仍有第 5、7
区未决，增加投影方向和原四通道约束未能判空。低计数组仍有
四区未决，均匀对照八区均未排除。不能由未排除推断存在解。

### High-scale count refinement / 高计数子区复核

Run `python benchmarks/slit_detector_split.py` with SciPy for the
[registered subdivision](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229194283).
Return to 32 directions at 10¹⁴ and retain the shared 0.001 gain.
Subdivide only surviving regions 5 and 7 into eight children each.
Cover the original index quadrant squares, which contain the relevant
parts of the index disk. There is no need to cover protruding parts of
their enclosing disks. Minimum signed lower scores for those two
groups were 1.05044e−6 and 1.04591e−6 even before adding the cycle
plane. Thus the six earlier exclusions and these 16 exclusions jointly
cover the prior under the specified synthetic calibration and geometry.
All eight uniform children containing the generating point remain
unresolved. The conditional extra drive test was unnecessary. This
does not resolve the lower count scale or independent gains.

高计数组原始计数在共用增益、固定几何条件下，剩余两区再分的
16 块均排除。包含生成点的均匀对照八块全未排除。低计数组、
分开增益和原四通道问题仍需分别判断。

### Common annulus geometry / 共用环带几何

With NumPy, SciPy and Node, run `python benchmarks/slit_edge_gain.py`
and `python benchmarks/slit_edge_check.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229378857).
In `os_photonics.slit_visible.compare` set `shared_edges=True` only
when each annular edge stays fixed between scans. Supply identical
`annuli_deg` and `annular_edge_deg` in each annular record. Each is a
pair of [inner, outer] pairs for forward and backward receivers in
degrees. Use `annular_gain="separate"` for independent visible and
annular complex readout gains or `"shared"` for one common gain.
The visible pixel geometry stays fixed in this study.

At normalized solid-angle coordinate u, a change to one edge cosine
has weight (1 ± u)/2. Keep its real signed displacement across all
illuminations. Multiply the Chebyshev derivative at the nominal
midpoint by the calibrated average of this weight. For a cosine
half-width d and maximum cosine shift h, bound the integrated
derivative variation by m²(m²−1)(d+h/2)/3 times the edge shift
bound and the absolute weight integral (at most 1/2 plus the L1
response error). Also charge first moment errors and products with
drive and sphere variations. The same normalized coordinate must
apply to both calibration and science exposures.

The script prints gradient, edge budget, gain mode, shared edges,
parent region and signed lower scores (detectors, with cycle).
Each unresolved parent of the graded case contributes eight children
in the same sign order as above. The table counts unresolved leaves
over all final leaves at 10¹⁴, with both gain radii 0.001. Parent
partitions differ between rows. The minimum is over the stronger
score per leaf. The zero-error case uses the original calculation.

|Edge budget|Gain|Row-wise unresolved|Minimum|Common edges unresolved|Minimum|
|---|---|---:|---:|---:|---:|
|0°|separate|4/29|−1.546e−5|same|same|
|0°|shared|0/22|1.046e−6|same|same|
|0.001°|separate|4/29|−1.546e−5|4/29|−1.546e−5|
|0.001°|shared|2/22|−9.777e−7|0/22|7.537e−7|
|0.01°|separate|4/36|−1.546e−5|4/36|−1.546e−5|
|0.01°|shared|4/36|−1.546e−5|2/22|−1.046e−6|

A separate DOP853 radial calculation with 24-point angular
quadrature checked both signs of both edge offsets, two drive
ratios and both ports of the uniform sphere. All 32 complex
changes were covered, with largest residual 0.216 times the
geometry allowance. All 80 uniform leaves containing the generating
point remained unresolved across the ten comparisons. These
floating-point tests do not validate
actual instrument stability or establish a common witness.

四次照明各自有计数和标定误差。假定环带在照明间不动时，可用
同一组实数余弦偏移和响应首矩约束几何误差。0.001° 共用增益
的两块未决区均被排除，但 0.01° 仍有两块。两路独立增益下，
三个几何档均在第 5、6、7 区留下共四块未决。独立径向与角向
积分覆盖 32 项扰动。这里不改变原四通道共同见证，也不能据此
判定低计数、实际标定或真实受力。

### A common point in region 7 / 第七区的共同见证

Run `python benchmarks/slit_edge_witness.py` for the
[registered replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229479668)
and [joint corner check](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229510594).
Reuse the frozen 532 nm sphere, cycle calibration and changed −i,
+1 and −1 commands from the drive comparison. Both −1 rows share a
command. In region 7 child 4 the radius is 142.09999999980002 nm
and the index is 1.500011353667883 + 0.010032754932892525i.
The four direct scans use the same counterbeam for both detectors
per scan. The second is the negative of the first. Neither is the
independently calibrated −i cycle command.

Both readout gains multiply observations. The frozen visible gain
is 1.000499857554043 + 0.0003994622701961923i. Inverting the earlier
annular transfer gives 1.0004794816691236 + 0.0003519056592650652i,
inside its own 0.001 disk. At the high synthetic count scale the
cycle, visible and annular raw means pass 178/178, 2536/2536 and
336/336. Each group uses risk 0.05/6, divided equally among its
means. This rechecks the original generating means with bounded
complex discrepancies. The response profiles are fixed in normalized
coordinates. The cycle and visible peaks before the 1e−7 margin
are both about 9.829e−5. DOP853 and closed fields agree within 6e−15.

At nominal edges the annular peak is 9.52835e−5. With the frozen gain
the 0.001° corners pass 16/16 but the 0.01° corners only 2/16
(maximum 1.09916e−4). Each corner separately admits an annular gain.
Forcing the same gain on both detectors conflicts in rows 63 and 72
at every tested graded corner for this candidate. The uniform control
passes all 33 geometries. Disk intersections treat the input decimal
fields as exact. Numerical integration and actual calibration errors
are outside that exact arithmetic.

For the graded case at 0.01°, requiring one annular gain across
all 16 geometries fails even with independent visible gain. Rows
1 and 27 conflict (zero-based corner-major order, then drive and
port). At 0.001° the same test passes. The approximate gain returned
at a 9.99e−5 disk boundary can exceed the budget by about 1e−16
on floating-point replay, also at nominal edges. The script prints
False for those replays. Solving again at 9.98e−5 gives a rounded
gain passing the original budget. No continuous guarantee follows.

At 1000 W/m² forward irradiance the graded and uniform-candidate
forces are −1.39825 and −1.43025 in units of 1e−22 N on the first
drive, +1.89018 and +1.92288 on the reversed drive. Both other
drives give positive forces for both spheres. Orders 14 and 16
differ by less than 1e−28 N. This witness shows a magnitude ambiguity.
The force sign changes with illumination, with no same-drive sign
reversal in this comparison.

第七区第 4 子块的均匀球可同时解释渐变样品的原四通道、可见和
环带合成计数。两路读出增益独立，冻结环带增益在 0.001° 的
16 个角点全过，在 0.01° 仅过 2 项。后者逐角点另选环带增益
都可行，但要求 16 组几何共用一个增益时第 1 和 27 行冲突。
较小档十进制边界解转浮点后可能微超，另留 1e−7 后回代通过。
两种球在同一照明下的力值不同、方向相同，前两束反向驱动使
两球一起反号。限于该候选和离散几何，不代表真实测量。

### One gain on a continuous edge box / 连续边界范围内的共同增益

Run `python benchmarks/slit_edge_range.py` for the
[registered calculation](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229595811).
Install python-flint (tested with 0.9.0), NumPy and SciPy. Use one
thread. The model and all four direct drives are fixed at the printed
decimal inputs of the previous replay. Only the annular condition is
tested here. Each of the four physical edges may move independently
by up to Δ degrees, with the same geometry across drives. Require
one annular readout gain satisfying |g−1| ≤ 0.001 for **every**
geometry. The visible detector has its own fixed gain.

`os_photonics.slit_edge_range.envelope` takes unmodified output
from `radial_enclosure.enclose`, decimal edge angles and errors,
a pole sign and complex linear and quadratic Legendre coefficients
p and q. The S1 field is integrated against 1 + p P₁ + q P₂ in
normalized solid-angle coordinate u with measure du/2. No conjugation
is applied. For each pole, the mean lies in the convex hull of the
four corner balls plus a disk of the returned radius.

For edge cosines x and y the field argument is
±[(1+u)x + (1−u)y]/2. Its partial derivatives have magnitude ≤1.
For a finite cosine series with coefficients cₘ, bound either pure
second derivative of the mean by
(1 + |p| + |q|) Σ |cₘ| m²(m²−1)/3 using the Chebyshev derivative
bound. Linear interpolation in each cosine costs this bound times
the sum of the squared cosine spans divided by eight. Interpolation
in the other variable is a convex average. Corner balls include a
uniform angular tail, so the interpolated finite series plus the
actual tail is covered without differentiating omitted terms.

For target Y and model corner X, recheck |gY−X| plus that disk
radius against ε = 9.99e−5 in Arb. For exclusion only, approximate
each ball within 1e−12 and relax each decimal disk by 3e−12 before
intersection. Independent bisections retain only a verified gain
or a verified exclusion. At 224 bits, order 10, 20 radial steps
and degree 64, the largest admissible Δ for the graded comparison
lies in **[0.0098828125°, 0.0098876953125°)**. A gain at the lower
endpoint is 1.0004760819778133 + 0.00033155561799103956i.
At the upper endpoint, backward rows 4 and 15 alone give
|Y₂X₁−Y₁X₂| − ε(|Y₁|+|Y₂|) > 2.51e−8, contradicting the triangle
inequality for a common gain. The frozen reciprocal gain covers
0.001°. The uniform control at unity covers 0.01°. Independent
DOP853 quadrature checks at 144 selected points differed by less
than 1.68e−14 including the ball radii. Those samples check the
implementation. Continuous coverage follows from the interpolation
bound under the specified radial and response assumptions.

沿用上一节参数的十进制值，对环带的四条边分别允许连续偏移，
固定照明间几何并要求一个环带读出增益适应所有几何。用余弦
双线性插值及二阶余量把角点检验扩展到内部，最大半宽落在
[0.0098828125°, 0.0098876953125°)。上端仅用反向环带的两条
约束即可排除。均匀对照在 0.01° 内通过。此结论仅对该球、
响应函数和环带条件成立，未重新包络原四通道、可见读出和
真实标定误差。

### Continuous visible pixel geometry / 可见像素的连续几何误差

Run `python benchmarks/slit_pixel_range.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229727314).
Use the preceding dependencies, single thread and radial settings.
Read the same nine angles from the installed slit_visible example.
For each of four drives, use S1 and S2 at each angle. The synthetic
target is the nominal integrated field divided by
1 + 8e−6 exp(1.1i). The four bin weights per channel are the decimal
renderings of the synthetic pixel calibration used for the count
generator. Keep those weights fixed in normalized coordinates when
the candidate center and half-width each vary continuously by ±δ
degrees. The nominal half-width is 0.5°. Require one complex gain
within 0.001 of unity over all 72 fields and every allowed geometry.

`os_photonics.slit_edge_range.pixel` accepts the radial result,
channel, center, half-width, their two error budgets in degrees,
integrated complex weights and a complex profile slope. Each equal
bin uses the normalized linear response 1 + slope u, −1 ≤ u ≤ 1.
For harmonic m, let x and t be m times bin half-width and center in
radians. Its exact factor is cos(t) sinc(x) − slope sin(t)
(sinc(x)−cos(x))/x, with sinc(x) = sin(x)/x. Each pure second
derivative in total pixel center or half-width is bounded by m²
times the response mass. The implementation returns four corner
balls and the extra disk radius from bilinear interpolation, with
the angular tail included. As for the annular comparison, the gain
is checked on those balls with interpolation error included. A
failed sufficient test alone cannot rule out a gain.

The graded case gives these brackets on maximum δ, with the same
9.99e−5 complex budget. The left endpoints cover the full continuous
box. Each right endpoint already fails on a finite selection.

|Visible gain|Covered δ (°)|Excluded δ (°)|First failing or conflicting corner rows|
|---|---:|---:|---|
|Frozen #1399|0.00013671875|0.00013916015625|255|
|One gain selected for the box|0.00017333984375|0.00017578125|219, 255, 280|

For the second row the lower endpoint uses
1.000499990519462 + 0.00040024846658602803i. Indices are zero-based
in drive, pixel, channel, center sign and half-width sign order,
negative first. All three conflicts occur at the fourth drive.
They involve S1 at the first and last angles and S2 at the middle.
The independent DOP853 integral at 16 orders and 24 points per bin
agreed within 1.53e−14 over 1296 fields on the 3×3 sample at 0.001°
for the two spheres, including the Arb uncertainty.

Even the uniform control cannot use one gain across arbitrary
geometries at 0.01°. With the generating gain or one selected gain
its maximum δ is in [0.0035009765625°, 0.003505859375°). This
criterion requires coverage for every allowed geometry. Failing
it leaves open compatibility at individual geometries. The separate
annular condition, original cycle, count uncertainty and actual
instrument calibration are unchanged.

每个可见像素中心与半宽分别允许连续偏移 ±δ。合成渐变样品沿用
冻结增益时，最大 δ 位于 [0.00013671875°, 0.00013916015625°)。
允许为全范围选择一个共同增益后，位于 [0.00017333984375°,
0.00017578125°)。上端冲突均来自第四束照明。均匀对照在 0.01°
也无法覆盖整个连续范围，但在 0.001° 通过。此处要求同一增益
适应所有几何，不能从失败推断某个未知固定几何下无解。环带
增益仍独立，不外推到原四通道或真实仪器。

### One unknown geometry / 一组未知但固定的几何参数

Run `python benchmarks/slit_offset_witness.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229857638)
and [moving annuli](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8229888759).
Keep the preceding models, 532 nm conditions and 9.99e−5 amplitude
budget. Choose **one** center shift and one half-width increment in
±0.01° common to all nine pixels, both polarizations and all four
direct illuminations. Choose a visible complex gain within 0.001 of
unity. The separate frozen annular gain from the common point still
covers every annular edge shift up to 0.001°.

|Quantity maximized|Witness center shift (°)|Witness half-width change (°)|Upper bound on maximum (°)|
|---|---:|---:|---:|
|Center shift|0.00033315985|−0.00294554715|0.000365925|
|Negative center shift|−0.00084263732|0.010|0.000861754|
|Half-width increase|−0.00054303676|0.010|0.010|
|Half-width decrease|0.00010368254|−0.00677753621|0.00712477|

Each row has its own gain, fixed across that row's 72 visible
fields. The script prints full settings. For example, translating
by −0.0005430367639804511° and widening the half-width to 0.51°
works with gain about 1.0004990081283333 + 0.000391935916521936i.
All four witnesses were substituted in the Arb model. Their worst
residual was below 9.98244e−5. The independent DOP853 integrations
at 288 fields differed by less than 1.52e−14 including ball radii.
The table gives coordinate bounds. Combining different rows need
not produce another feasible point.

Use the four corner values to expand the bilinear interpolant in
normalized signed shifts. Add the magnitude of the mixed coefficient
to the interpolation allowance. A floating LP suggests witnesses
and nonnegative combinations of projected inequalities. The script
prints the active row indices, complex projection directions and
unscaled multipliers as hexadecimal floats. Rebuild the weighted
sum in Arb, charging each geometry coefficient by its absolute
value and both gain components by their joint Euclidean norm.
For coordinate bounds first subtract the desired coordinate from
the combined linear form. For exclusion divide the lower excess by
the weighted sum of direction magnitudes. Only a strictly positive
lower excess establishes exclusion.

Requiring the same gain at both detectors excludes this candidate
even with unknown fixed geometry. At annular edge budgets of 0°,
0.001° and 0.01° the lower excesses exceed 1.1481e−5, 1.1313e−5
and 1.0670e−5 respectively. Allow the two edge cosines of each pole
to vary independently, shared across direct illuminations. These
tests concern the fixed generated means and profiles. They do not
repeat the raw count inversion or exclude other spheres.

可见像素共用一组未知但固定的中心平移与半宽变化。允许两路各有
一个读出增益时，四个非中心见证均通过 72 项复幅检验，半宽可达
0.51°。这与上节要求一个增益覆盖所有几何的失败相容。表中各行
分别取值，不可任意拼接。两路强制共用增益时，即使放开环带四边
各 ±0.01° 仍能排除此固定候选。条件为固定合成均值和响应，原始
计数的不确定性、其他球及实测标定另行判断。

### Offline replay of one geometry / 独立复算单一几何见证

Copy [the complete JSON record](../examples/slit_geometry.json)
alongside a local installation with python-flint 0.9.0. From that
directory run the following single-threaded command.

```sh
python -I -m os_photonics.slit_geometry < slit_geometry.json > report.json
```

The Python entry is `os_photonics.slit_geometry.replay(**case)`.
Only the input file and installed package with python-flint are
needed for replay. To regenerate the file from the checkout, run
`python benchmarks/slit_export_geometry.py` with NumPy, SciPy and
Node. The exporter computes the nominal synthetic complex readings
by DOP853 and loads the four corresponding raw acquisitions. This
is the third geometry from #1419 at the high synthetic count scale.
[Registered controls](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8230062457)
use the same record throughout.

This tool checks a specific synthetic experiment. The shared inputs
are the radius in nm, complex index, visible center and half-width
changes in degrees, annular edge angles, integrated complex visible
bin weights and two readout gains. Each exposure contains the actual
complex reverse ratio, proposed readings in detector units and raw
frames. The visible and annular gains multiply their respective
proposed readings. All four direct drives use the same 532 nm
sphere and detector settings. Keep the synthetic dark rates, ideal
quadratures, monitor transfer assumptions and normalized profiles
from the generator. These are explicit hypotheses in the replay
code. The calibrated complex readings are inputs, so a successful
count test alone cannot verify a changed optical prediction.

Each of the 80 amplitude records gives an Arb absolute error and
status at the 9.99e−5 limit. For each count n and proposed mean μ,
check μ − n + n log(n/μ) against log(2N/α), with the zero-count term
defined by continuity. Use α = 0.05/6 separately for the N = 2536
visible and N = 336 annular groups. This includes drive, mask,
pilot, energy and dark records. Failed or undecided count entries
identify their frame and zero-based indices. A definite failure sets
the overall status to `outside`. Otherwise a boundary overlap yields
`unresolved`. Saturation or incomplete records invalidate the input.
The exported case passes all 80 optical and 2872 count checks.
Replacing the annular gain with the visible one fails six annular
fields. Replacing one raw count with zero fails only its frame.
Neither changes the earlier four-channel cycle evidence, which is
outside this direct-detector replay.

复制上述 JSON，安装本仓和 python-flint，即可在源码目录之外复算
第 3 个非中心见证。程序不拟合参数，分别检验给定复读数与球模型、
给定复读数与各原始帧。80 项复幅和 2872 项计数全过。环带改用
可见增益后 6 项复幅失败；单项计数改零则只定位到该帧。限于生成
程序指定的合成标定和暗计数条件，不含另行复算的原四通道周期、
实测精度或其他参数的可行性判断。

### Gain and geometry drift / 增益与几何漂移

After installation run `python benchmarks/slit_drift.py` for 400 JSON lines.
Replay the nominal case above first. Fix its proposed detector readings,
all raw counts and the visible half-width. In each exposure let each of
the two gains move independently in a complex disk of radius ρ. Move the
visible center and each annular edge by up to 100ρ degrees. Only the
optical comparison changes.

For a reading y and nominal gain g, the largest possible |z−gy| at a
geometry corner increases by ρ|y|. Maximize over corners. This gives
an attainable lower bound on the worst residual. Add the interpolation
remainder to get an upper bound. A single field exceeding the cap
breaks a uniform guarantee even with one setting per exposure. Different
failing fields need not share the same worst drift.

| ρ | visible robust, gain / angles / both | annular robust, same order |
|---|---|---|
| 0, 1e−10, 1e−8 | 72 / 72 / 72 | 8 / 8 / 8 |
| 1e−6 | 69 / 70 / 69 | 8 / 8 / 8 |
| 1e−5 | 64 / 62 / 56 | 2 / 8 / 2 |

All remaining fields admit counterexamples. At 1e−5 the S1 fields at
(exposure, pixel) (0,2), (1,8), (3,8) pass each isolated drift but fail
jointly. Indices start at zero. No inference about drift frequencies.

在第三个非中心合成见证上固定复读数与计数，逐次曝光允许两路独立复增益漂移，
同时改变可见中心和各环带边缘。ρ=1e−5 时三项 S1 单独受任一扰动均合格，
合并扰动却有反例。反例不排除标称解，也不改变四通道共同见证。

### Reoptimizing gains under drift / 漂移下重新选择增益

With NumPy, SciPy 1.17 and python-flint 0.9 run
`python -I benchmarks/slit_disks.py`. Use the same synthetic readings,
exposure order, geometry and drift model as above. Refit only nominal
gains. Test all readings together, visible versus annular, four separate
channels (S1, S2, forward, backward), then four per exposure.

For field y and corner prediction z a necessary disk for g has center
z/y and radius 0.0000999/|y| − ρ. Intersect with the disk of radius
0.001 − ρ around unity. Subtract the angular interpolation pad divided
by |y| from each optical radius for a sufficient test. A numerical
optimizer proposes a common point. Recheck with 224-bit balls. For
exclusion use a negative radius, two disjoint necessary disks, or a
positive minimum of a nonnegative weighted sum of squared distances
minus squared radii. An inconclusive search gives unresolved.
Certificate keys index exposure, channel, pixel (0 for rings) and corner.

[Registered study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8231981843).
Counts below are certified robust groups. Every group must pass for the
whole configuration. The others are excluded for these fixed readings.

| ρ | one | two | four | sixteen |
|---|---:|---:|---:|---:|
| 0 | 0 | 2 | 4 | 16 |
| 1e−6 | 0 | 1 | 4 | 16 |
| 1e−5 | 0 | 1 | 2 | 14 |
| 2e−5 held | 0 | 0 | 0 | 10 |
| 3e−5 | 0 | 0 | 0 | 9 |
| 4e−5 held | 0 | 0 | 0 | 8 |
| 5e−5 | 0 | 0 | 0 | 5 |

Even without drift, the fourth exposure's fifth S2 pixel and forward
ring require gains separated by a disk gap above 2.99e−5.

保持原读数、半宽和几何见证，仅重选复增益。零漂移时单一增益已经
不相容，但可见与环带分开即可。ρ=1e−6 时四路分开仍能满足全部
约束。ρ=1e−5 时逐曝光独立也有两组失败。这里不重估计数均值，
不能据此排除其他几何或改变四通道歧义。

Run `python benchmarks/slit_radius.py` for
[reoptimized radii](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8232030350).
Bisection uses nested uncertainty sets. Any gain witness for the
larger uncertainty works at smaller radii, while an exclusion remains
valid at every larger radius. Endpoints carry separate certificates,
even if the midpoint cannot be classified. The table bounds ρ in
units of 1e−6. The angle-only column applies 100ρ degrees and fixes
gain after fitting. The gain-only column fixes angles.

| Groups | Gain only | Angle only | Joint |
|---|---|---|---|
| 2 | 0.1243–0.1252 | 0.1144–0.1153 | 0.0595–0.0603 |
| 4 | 14.3356–14.3364 | 14.1235–14.1358 | 7.3692–7.3700 |
| 16 | 18.3700–18.3709 | 14.1235–14.1358 | 9.4551–9.4559 |

Seven of nine intervals reach the requested 1e−9 width before display
rounding. Angle-only with four and sixteen gains remains unresolved
at that scale. The common printed bracket does not imply equal optima.

逐次重选增益，利用不确定集合嵌套性分别保存可行下端和排除上端。
两项单独角漂移未达到指定宽度，不能把相同区间当作相同阈值。
表中数值都需乘以 1e−6，仅适用于冻结的合成数据。
