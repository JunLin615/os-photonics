# Coated sphere / 同心涂层球

```python
from os_photonics import solve

case = dict(task="coatedsphere", wavelength_nm=532, radius_nm=60,
            core_radius_nm=32, core_n=[1.7,0.03], shell_n=[1.3,0.01],
            angles_deg=[0,90,180])
out = solve(case)["result"]
print(out["scattering_nm2"], out["core_absorption_nm2"], out["shell_absorption_nm2"])
print(out["angular"][0], out["balance_error_nm2"], out["warnings"])
```

## Contract

This synthetic reference treats one homogeneous core and one uniform
concentric shell in an infinite transparent host. All regions are isotropic
and nonmagnetic. Supply **outer radius** radius_nm, positive smaller
core_radius_nm, vacuum wavelength_nm and absolute indices n or [n,κ] for
n+iκ with n>0, κ≥0. background_n defaults to 1. Use exp(−iωt), plane-wave
incidence and the sphere center as the phase origin. Angles run from the
forward direction to 180°. Complex [real,imaginary] S1 (perpendicular) and
S2 (parallel) use the [Mie convention](mie.md). For host wavenumber k in
nm⁻¹ the unpolarized differential cross section is
(|S1|²+|S2|²)/(2k²) in nm²/sr. Multiply any cross section in nm² by
incident irradiance in W/m² and 10⁻¹⁸ to get watts. Layer losses are
integrated totals. They do not specify a local heat source.

The compact radial implementation requires 10⁻⁵ ≤ |k_medium r| ≤ 6 and
Im(k_medium r) ≤ 2 at each evaluated interface. Vary max_order within
1…24. The default is ceil(x + 4∛x + 4), x=k radius_nm. Inspect changes
with order, wronskian_error, balance_error_nm2 and warnings. The heuristic
does not guarantee convergence near resonances. Tiny shell losses can lose
precision when subtracting interface fluxes. Signed residuals are retained.

## Independent partial waves

For order l let ψ(z)=z j_l(z), χ(z)=−z y_l(z), ξ=ψ−iχ and z=m k r, with m
the local index divided by the host index. Evaluate ψ and its derivative
by a power series, χ by upward recurrence. Propagate the continuous
two-component state [u,w u′] with derivative in z, w=1/m for the electric
coefficient a and w=m for magnetic b. Start with the regular core solution
of unit coefficient. Match the two shell basis coefficients at the inner
interface and evaluate the state B at the outer boundary. Match B to the
exterior ψ−cξ. In host state notation,

```text
c = det(B, ψ)/det(B, ξ)
core scale = i/det(B, ξ)
inward(state) = −Im(conj(state[0]) state[1]) |core scale|²
```

The inner flux gives core loss. Outer minus inner gives shell loss.
Multiply the two polarization contributions by 2π(2l+1)/k² and sum.
Scattering and extinction separately use |a|²+|b|² and Re(a+b).
The example gives 362.478 nm² scattered, 89.086 nm² absorbed in the core
and 180.602 nm² in the shell. Extinction is 632.166 nm².

## Geometry versus numerical balance

Run `node tests/coatedsphere.cjs --table`. The tests compare both complex
amplitudes against homogeneous Mie for equal materials and a host-matched
shell, including a host of index 1.25. In the electrostatic limit they
independently integrate the uniform core field and the uniform plus dipolar
shell fields. The cross term vanishes under angular integration. The tests
also check Rayleigh scattering and lossless limits.

For the example, select [voxeliter](voxeliter.md) cells by center inclusion
for both radii. Rescale pitch to match **total** sphere volume. Let g be
the actual core count divided by the number of occupied cells. The requested
core fraction is (32/60)³ ≈ 0.1517. A second concentric calculation uses
core radius 60∛g nm. The following signed differences are in nm².
Volume bias is this second spherical solution minus the target. The remainder
is the dipole result minus the second solution. It includes staircasing of
both interfaces, dipole approximation and numerical error.

| Diameter / 直径格数 | Sites / 点数 | g | Voxel scattering / 体素散射 | Volume bias / 体积偏差 | Remainder / 余差 | Core absorption / 核吸收 | Shell absorption / 壳吸收 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4 | 32 | .2500 | 443.226 | +82.680 | −1.932 | 141.224 | 161.455 |
| 5 | 81 | .0864 | 310.109 | −51.573 | −.796 | 48.778 | 193.455 |
| 6 | 136 | .0588 | 290.159 | −72.509 | +.189 | 33.261 | 199.383 |

The discrete power residual stays below 10⁻⁸ nm² in these runs. The maximum
difference between forward S2 and −ik Fₓ of the volume-matched voxel model
is below 0.0008 using the **second** sphere as the reference. The original
target still has substantial power errors. Both interface occupancies need
to be checked separately as the grid changes.

## 中文约定与复算

合成参考模型为无限透明介质中的均匀球核和单层同心球壳，均为各向同性非磁材料。
radius_nm 是外半径，core_radius_nm 为正且小于外半径。输入真空波长 nm、各区绝对折射率
n 或 [n,κ]，表示 n+iκ，要求 n>0、κ≥0。背景折射率默认 1。采用 exp(−iωt)，平面波入射，
球心为相位原点。观测角从前向算起。复数 S1、S2 分别对应垂直与平行散射面的偏振，
约定见 [Mie](mie.md)。非偏振微分截面单位 nm²/sr。各截面乘入射辐照度 W/m² 和
10⁻¹⁸ 得瓦数。核壳吸收为各区积分总量，无法直接给出局部热源。

在各求值界面要求 10⁻⁵ ≤ |k介质 r| ≤ 6 且 Im(k介质 r) ≤ 2。可在 1 至 24 内改变
max_order。检查截断阶数敏感性、朗斯基误差、能量差和警告。共振附近需另查收敛。
弱吸收壳的两侧通量相减可能损失精度，保留有符号结果。

按上式用幂级数计算正则径向函数及导数，向上递推非正则函数。m 为相对背景的折射率，
电型和磁型的连续状态分别取 w=1/m 与 w=m。从单位正则球核解出发，在内界面解出两项壳层
系数，再在外界面匹配入射正则波与出射波。内界面向内通量给出核吸收，外界面减内界面
为壳吸收。另从散射系数计算散射和消光。示例散射为 362.478 nm²，核吸收 89.086 nm²，
壳吸收 180.602 nm²，消光 632.166 nm²。

上述测试命令可复算同材料与壳层匹配背景时的复振幅、静电极限下两区场强积分、
瑞利散射和无损极限。上表按格心确定两区占用，缩放格距只匹配球体总体积。目标核体积
分数约 0.1517，g 是实际核格数比例。另用核半径 60∛g nm 得到等分区体积的解析球。
体积偏差列为该球散射减目标散射，余差列为体素散射再减该球散射，含两个界面的阶梯误差、
偶极近似和数值误差。三组离散功率闭合差虽均小于 10⁻⁸ nm²，且相对第二个球的复前向
振幅差小于 0.0008，原目标的功率偏差仍显著。加密时须单独核对每层的实际体积。

### Multiple concentric layers in Python / 多层同心球

With NumPy installed, use the Python module independently of Node.

```python
from os_photonics.spherical_layers import standing
result = standing(wavelength_nm=532, radii_nm=[71.04, 110, 142.08],
                  indices=[1.5+.01j, 1.51+.01j, 1.52+.01j],
                  order=16, nodes=28, angles_deg=[0, 90, 180],
                  spin=1, counter=1j, irradiance_W_m2=1000)
print(result["axial_N"], result["torque_Nm"], result["net_W"])
```

Supply one complex absolute index per outer radius in increasing order,
Re n ≥ 1, Im n ≥ 0. The numerical study limits vacuum kr to [0.1,3]
and |nkr| to 4, with 1–16 multipoles. The forward beam travels along +z,
lab Jones vector (1,i spin)/√2. The −z beam has the same Jones vector
times counter at the center. Irradiance is forward only. amplitude
contains the dimensionless S1,S2 pair in a common observation basis
before applying the circular polarization. Use coefficients with only
wavelength_nm, radii_nm, indices and order for the single-wave a,b arrays.

The regular series retains powers through z^(l+49), with upward
recurrence for χ. Match (u,w u′) as above and rescale the pair
after every interface. For the two beams multiply electric and
magnetic terms by 1±(−1)^(l+1)counter respectively. Integrate angular
power and axial momentum by Gauss quadrature in cos θ and subtract
from extinction. Spherical symmetry fixes the torque to spin times
net inward power divided by angular frequency. Weak absorption can
lose precision in this subtraction. Check order, nodes and layer
refinement. No rigorous error bound or non-spherical torque test.

Run `python -I tests/spherical_layers.py` (Node required) and
`python benchmarks/spherical_layers.py` (SciPy). The latter compares
midpoint layers in the outer half of a linear ramp with the graded
ODE. For L,2L,4L layers compare successive extrapolations (4f₂ₗ−fₗ)/3.
Each row reports maximum absolute differences in N, Nm, W and complex
amplitude. shifts lists the two extrapolation changes (orders 12/16,
20/28 polar nodes), the final order change, ODE change and independent
difference. original uses the force study budgets. passed also requires
the independent discrepancy below the refinement limits.

[原登记](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230872608)
与[加密登记](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230902152)。
独立薄层匹配与连续径向解比较，L=16、32、64 时原 31 项轴向力分别过
5、31、31 项。新半径 147 nm、499/621 nm、梯度 ±0.03 的四项分别过
0、2、4 项。三档的力矩、净功率与八角度双复幅均通过。最细档最大
力变化低于 7.30e−30 N。仅验证此合成球族，未改善体素解的绝对误差。

### Surface torque / 包围面力矩

Run `python benchmarks/layer_stress.py` for the
[registered surface comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8230944513).
Supply the undriven coefficients to vacuum_stress.integrate. The
counter wave enters there once. Integrate the moment of the traction
directly on spheres at 1.4R and 2.2R with 20 and 28 polar nodes.
Use multipole orders 12 and 16 and 64,128,256 layers in the outer
half. The vector extrapolation is applied after the stress integral.
The seven entries are Cartesian force (N), torque (Nm), then net W.

For both circular senses and a linear control on eight profiles,
all 24 comparisons to the radial ODE pass. Maximum vector residuals
are 3.94e−31 N and 1.09e−39 Nm or less. The largest linear torque
norm is below 2.38e−41 Nm. Only the ODE target derives torque from
net power. The surface calculation uses the same analytic layer
coefficients as the preceding study.

固定轴 [−1,2,2]，横向 [2,1,0]，对两种圆偏振和线偏振直接积分
牵引力矩。24 项均通过，包含新半径 151 nm、491/603 nm、梯度
±0.017。此球对称参照的力矩通过与旧体素力矩 0/24 属不同试验。

### Equal heating and opposite force / 等吸热与反向力

Install python-flint 0.9.0. Run the first command with the JSON file
alone outside the checkout. Use a single thread for Arb. The searches
also use NumPy and SciPy.

```sh
python -I -m os_photonics.isopower < examples/isopower.json
python -I tests/isopower.py
python benchmarks/isopower.py
python benchmarks/isopower_pair.py
```

In the [first search](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231090891)
change the real mean index and tune the imaginary part to preserve
total absorbed power. Bracket the root in [0.009,0.011] with 128/256
layers and extrapolation. Check each candidate with the independent
graded ODE. Force reverses in 14/36 trials at 532 nm and 0/24 at
488 and 561 nm. All 60 differ by more than 1e−4 in at least one
complex channel at 0°, 90° or 180°.

The [targeted search](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231116617)
starts around a zero of force. Keep the radial ramp fixed and perturb
the real mean by ±3e−6, compensating the loss separately. Read the
fixed decimal inputs in examples/isopower.json for the two cases.
Each model has a constant core to R/2 then a linear ramp to the edge.
At the sphere center the two counterpropagating waves share a lab
spin +1 polarization, relative field i, forward 1000 W/m² in vacuum.

Call os_photonics.isopower.compare for one pair. Use decimal strings
or integers. The sign test requires both interval forces beyond
force_floor_N. For each channel, sum absolute differences of the
enclosed angular cosine coefficients plus both omitted tails.
This bounds the amplitude gap at every polar angle. matched requires
both bounds and the power and torque gaps within limits. False does
not prove separation. The power gap is ω times the torque gap by
symmetry. These two checks share a single observable.

At R=142.08 nm and 532 nm each pair gives forces near ±2e−24 N, and
the largest angular gap is below 4.06e−5. The signs are resolved at
1e−28 N but the difference lies below the earlier 3e−22 N absolute
budget. The sign reversal survives both ±0.0001 nm radius changes.
With wavelength changed by ±0.001 nm at fixed indices, both models
in each pair have the same sign. No material dispersion is inferred.

普通补偿搜索中 532 nm 有 14/36 反号，但每个候选都能被至少一个已选
复幅通道按给定阈值区分。定向零点搜索得到两对全角复幅差上界低于
4.06e−5 的反号模型。半径偏移仍反号，波长偏移则同号。合成反例
仅涉及极小的力，不能当作超出原绝对误差预算或实测可分辨的信号。

### Reverse amplitude tolerance / 反向振幅容差

Run `python -I benchmarks/drive_imbalance.py` for the
[registered drive test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231403442)
on the frozen pairs above. Write the axial force as
A(1−|q|²)+B Im q, where q is the center reverse field ratio,
A is the forward-only force and B the equal-amplitude force at i.
This follows from exchanging the two beams in the Hermitian stress
quadratic. basis lists A, B and the positive root of the force for
q=iρ. With |arg(q)−π/2| ≤ 0.1, interval multiplication encloses the
entire amplitude and phase range. The two edge witnesses instead
use exactly q=i(1±e) for both spheres.

Both pairs at R=142.08 nm switch signs at amplitude offsets near
±9.75e−6. At that radius and the two held radii 142.0799 and
142.0801 nm, all six pairs retain opposite signs for e=1e−7 and
1e−6. At e=1e−5 every pair admits at least one same-sign edge.
At e=1e−4 both edges give same-sign forces in each pair. Direct
Arb solves at 0.99999i and 1.00001i overlap the predicted forces.

固定前向辐照度和波长，两个模型共用相同的反向场误差。三种半径下
振幅比偏差不超过 1e−6、相位偏差不超过 0.1 rad 时仍全域反号。
振幅偏差 1e−5 时六对均有同号反例。这里是电场振幅比的合成容差，
不是功率比或已证实的仪器精度。

### Per-line power ratios / 逐谱线功率比

Run `python -I tests/standing_lines.py` and
`python benchmarks/standing_lines.py` with python-flint 0.9.0, NumPy
and a single thread. For a known incoherent set of lines, use
os_photonics.standing_lines.power_ratios. Supply integer [forward,
reverse] counts per line. Require independent, unsaturated, linear
Poisson counts with zero dark, simultaneous sampling and known
power response. relative_gain bounds the ratio of reverse to forward
counts per watt, applied to each line. Use decimal strings for alpha
and both gain limits.

Condition on the total count for each line. Invert the binomial
Chernoff bounds for the reverse fraction, allocating alpha/(2N)
per tail across N lines. Retain the outer bisection endpoint if
threshold comparison is unresolved. Divide the resulting odds by
the gain interval. An unbounded ratio leaves the study unresolved.
Pass the ratio balls and pairs of forward-only and counter-i forces
in N to force. Each pair must already include that line's forward
irradiance. Sum A(1−p)+B√p for power ratio p. The monitored ratios
supply no evidence of the assumed π/2 optical phase.

In the [two-line comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231449787),
the forward irradiance is 500 W/m² per endpoint. Reverse ratios
1±p preserve total reverse power. At 532±0.05 nm, p=0.1 or 0.5
makes the two models in each pair agree in sign for either assignment.
At 532±0.01 nm, p=0.5 suffices. With actual ratios equal to one,
gain bounds 1±1e−6 and alpha=0.005 per study, all 192 synthetic
interval pairs contain both ratios. At nominal counts 10¹⁰ per
arm per line all 96 force comparisons remain unresolved. At 5×10¹¹
all 96 give opposite signs. These are fixed simulations.

两臂总功率相等不能排除逐线失配。两端等权双线下，仅交换反向功率，
宽带例就能出现同号力。逐线计数的高档在假定增益和零暗计数条件下
可恢复反号判定，低档全未决。不能由这些读数推断实际相位或饱和情况。

### Joint line and phase replay / 功率与相位联合回放

With python-flint installed, replay four synthetic frames with
`python -I -m os_photonics.line_force < examples/line_force.json`.
Run `python -I benchmarks/line_force.py` for the 320 JSON records
[registered here](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231505618).
Rows follow setup line order. Each line uses known forward irradiance,
reverse/forward power ratio p and a separate synchronous unit phase monitor z
in the pilot convention. Sum F_forward (1−p) + F_i sqrt(p) Im(z) across
incoherent lines. Split alpha per frame equally between power and phase.
Power requires zero dark counts, phase requires equal dark means.
The pilot inversion is numerical. The force floor is 10⁻²⁸ N.

At 10¹⁰ nominal power counts per arm per line, 32 frames resolve to
equal signs and 128 remain unresolved. At 5×10¹¹, 68 give equal signs,
64 opposite and 28 unresolved. Every resolved pair matches the simulated
signs. Assuming z=i gives 96 incorrect high-count pairs out of 160.

相位监测与功率计数逐线对齐，已知正向辐照度，功率零暗，导频与信号
同转且各端口暗均值相等。四帧依次未决、反号、未决、同号。
高计数档忽略相位会错判 96/160，联合反演仍有 28/160 未决。
各帧风险单独分配，未验证真实相位传递、探测器校准或连续谱。

### Shuttered power monitors and lag / 功率暗场与滞后

Run `python -I benchmarks/line_dark.py > dark.jsonl` for the
[registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231703660).
Replay the first high-count joint observation using

```sh
sed -n '65p' dark.jsonl | python -c 'import json,sys; x=json.load(sys.stdin); print(json.dumps(dict(setup=x["setup"],frames=[x["frame"]])))' | python -I -m os_photonics.line_force
```

With dark_counts, supply simultaneous [forward, reverse] light readings
and aligned equal-duration shuttered counts with stable background.
Independent arm efficiencies relative to the common nominal scale per
line lie within 1 ± efficiency_error. For L lines and power risk r,
use t = log(8L/r). Each observed k has a Poisson mean interval from
max(0,k−√(2kt)) to k+t+√(2kt+t²), by bounding the Chernoff cost below
by (k−μ)²/(2 max(k,μ)) and taking a union over both tails of 4L counts.
Subtract the shuttered intervals before division. If the forward lower
bound reaches zero the ratio remains unresolved. Supply phase.timing
instead of synchronous as in probe_counts. With unit_projection true,
a known sine sign allows intersection with ±√(1−cos²) from the real strip.

For 160 frames per level the joint model resolves 21 then 94, including
62 opposite at high counts. The disk alone resolves 21 then 93.
Increasing arm uncertainty from 1 to 10 ppm leaves 1 then 32 resolved.
No resolved sign errors occurred. All 32 second-line phase holdouts
per level remain unresolved under the joint model. Assuming synchronous
zero-dark operation gives total force coverage in all 320 draws despite
covering both power ratios in **zero** draws. Opposing background biases
can cancel in the sum. Coverage here compares exported intervals to the
synthetic truth and does not certify hardware or numerical pilot accuracy.

每线两臂分别计数，另有等时、同暗均值的遮光帧，扣除暗区间后再按两臂
独立效率界取比。相位导频延后 500 μs，漂移速率界 2 rad/s。高档联合判定
同号 32、反号 62、未决 66，第二线移相的留出仍全未决。错设同步零暗时
两线功率比联合覆盖 0/320，总力却全覆盖。此处只考察合成弱量符号。

### Affine dispersion and phase / 连续色散与相位

Use `os_photonics.line_band.averages(**args)` with either input from each
JSON row of `python -I benchmarks/line_band.py`. All lengths use nm.
Inputs are integers and decimal strings, indices and their slopes are
[real, imaginary] pairs. The sphere profile and lab polarization follow
line_force. The reverse field at the origin relative to the forward field
is i exp(i(offset_rad + slope x)), x the vacuum wavelength deviation.
Spectral weights refer to incident power, normalized to unity, with
irradiance_W_m2 the total forward irradiance. The phase slopes represent
alternative prescribed models, without interpolation between slopes.

At fixed central wave number use radius R/(1+x/λ₀), multiply the cross
section by (1+x/λ₀)², and evaluate both indices at x. The force for the
equal-amplitude drive acquires a cosine factor. On the complex x disk
of radius D its magnitude multiplier is bounded by cosh(|slope| D).
The symmetric disk also bounds the reflected analytic continuation
of conjugate factors. Apply the radial_band Chebyshev remainder to
this product, with the omitted multipoles bounded on the real interval.
For half width w the first polynomial mode averages to E[x]/w, bounded
using centroid_half_nm. Every higher mode is bounded by one in magnitude.
The direct center and endpoint checks use enclose at physical wavelength
with different exterior evaluation but shared radial equations.

In this [synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231767134)
support alone resolves 0/16. With the centroid constraint 6/8 cases
without dispersion and 2/8 with dispersion guarantee opposite signs.
Equal endpoint weights actually give the same sign in all four held
6 rad/nm cases. At ±2 rad/nm with dispersion the endpoint means give
opposite signs yet the continuous averages remain unresolved.
The assumed local index slopes have no measured or global causal fit.

合成局部线性色散下，中心波长两侧各 0.05 nm，功率质心误差不超过
0.0002 nm。质心约束下无色散反号 6/8，有色散 2/8。留出相位斜率
6 rad/nm 时，两端等重的四项均同号。±2 rad/nm 加色散时两端均值
反号仍不能保证所有容许谱反号。未验证实测色散或计数可行性。

### Two-arm contrast / 双臂计数差

Set `power.contrast` to true with shuttered counts to bound the ratio
directly. Run `python -I benchmarks/line_contrast.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231820328).
Let A and B be observed forward and reverse counts after dark subtraction.
At the true signal count ratio q, B−qA is centered. Use 10% of power risk
r for upper bounds on the 4L Poisson means, replacing t in the preceding
upper endpoint by log(40L/r). Let V_A and V_B bound the sums of the two
means in each difference. With u = log(20L/(9r)), the two-sided Poisson
Bernstein inequality yields

    |B−qA| ≤ √(2u(V_B + q² V_A)) + max(1,q) u/3

on the joint event. This uses independent counts, since each centered
Poisson contribution with weight c has log MGF bounded by
μ(ct)²/(2(1−|ct|/3)) for |ct| < 3. Use q₀=B/A for A positive and
the triangle inequality on the square root. Move all terms containing
|q−q₀| to the left. A nonpositive coefficient gives unresolved. Finally
apply arm efficiency uncertainty. Choose the procedure before sampling.

With 1 ppm uncertainty, low and high decisions rise from 21 and 94 to
32 and 119 per 160 frames, including 14/32 high second-line shifts.
For a new seed and aligned background offsets the contrast resolves 32
and 111, including 8/32 high shifts. No resolved sign errors occurred
with the calibrated models. With 10 ppm both high sets resolve only 32.
The naive synchronous zero-dark control on aligned offsets misses
the total force pair in all 320 draws and gets at least one sign wrong
in 71 low and 115 high frames. Same versus opposite alone is wrong
in 63 and 83 respectively.

在采样前指定计数差法，先界定双臂扣暗后的加权差，再按独立效率界传播。
原高档从 94 提至 119/160 已决。新留出把两线暗偏差改成同向，高档
111/160 已决，错设零暗同步时 115 帧至少一项符号出错，其中 83 帧
同反号关系出错。10 ppm 两组高档均仅判定 32 帧。仅限合成数据。

### Spectral second moment / 光谱二阶矩

Pass `rms_nm` to line_band.averages for two further bounds. With
t=x/w and u=E[t²], coupled_N uses only 0≤u≤1 and rms_N also uses
u≤(rms_nm/w)². This is RMS deviation about the specified central
wavelength. A standard deviation about an unknown mean cannot replace it.

Use E[T₂]=2u−1. Expand T₃ as −3t+4t³ and also as t−4t(1−t²).
The last terms average to at most 4u and 4(1−u) in magnitude.
For each expansion both signed bounds are affine in u, so evaluate
both ends of its interval and intersect the resulting envelopes.
Orders four and above keep their original bounds.

Run `python -I benchmarks/line_moments.py` for the
[registered synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231884655).
Coupling moments alone increases opposite signs from 8 to 12 of 16
cases. With rms_nm=".025" the same four 6 rad/nm holdouts remain
unresolved. Moving three quarters of power from endpoints into the
center changes all eight shifted-centroid holdout examples from same
to opposite. Other distributions may give different signs.

二三阶矩共用同一功率谱，反号从 8/16 增至 12/16。绕 532 nm 的均方根
宽度限制在 0.025 nm，四项留出仍未决。把两端总权重从 1 降到 1/4，
其余放中心并保持质心偏移，八项留出示例均从同号转为反号。

### Asymmetric two-line witnesses / 非对称双线反例

Run `python -I benchmarks/line_skew.py` for the
[32 synthetic cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231911433)
at 6 rad/nm. In every held model pair the lines 532.05 and 531.988 nm,
with power fractions 0.236/1.24 and its complement, give two negative
forces. The centroid offset is −0.0002 nm and the RMS about 532 nm is
0.0243393 nm. Thus the 0.025 nm constraint admits both relations.
All 16 narrower examples at t=±1 and ∓0.15 have opposite signs.
This does not settle all spectra up to 0.020 nm RMS. Independent
64/128/256 midpoint layer calculations use the actual phase directly.
The two second-order extrapolations and the fine comparison against
the radial mean differ by at most 1.95×10⁻³¹ N across all 32 pairs.
This checks the weighted sums, without estimating measurement precision.

四组留出都存在同号双线反例。功率质心偏移 −0.0002 nm、绕中心均方根
0.0243393 nm 时两力均负。更窄的 16 项虽反号，不能推出所有均方根宽度
不超过 0.020 nm 的谱反号。独立同心层计算仅复核合成加权力。

### Quadratic envelopes / 二次包络

Call `averages(..., polynomial=True)` to retain coefficients_N and
remainder_N. Pass these together to `os_photonics.line_band.hermite`
with mean_limit and rms_limit normalized by the support half width.
Both limits refer to deviations from the prescribed center. Keep the
coefficients and error from the same calculation. The method needs
0 ≤ mean_limit < rms_limit < 1 and may return unresolved.

Bound the interpolating polynomial's third derivative using 24 times
the cubic coefficient and the sum of absolute higher coefficients
times j²(j²−1)(j²−4)/15 (Markov's third derivative bound). A fixed
sign makes the Hermite quadratic through endpoint s=±1 and tangent
at x a one-sided bound by the sign of (t−s)(t−x)². Add the uniform
residual separately. For candidate centroid m and second moment u,
choose x=(m−su)/(1−sm). The two-point spectrum at s and x with
endpoint weight (m−x)/(s−x) saturates both moments.

Run `python -I benchmarks/line_hermite.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231957657).
With the same 0.0002 nm centroid constraint all four synthetic model
pairs at 6 rad/nm have opposite signs for RMS limits 0.018, 0.019 and
0.020 nm. Each held 0.021 nm case admits a same-sign example with
s=1 and m=−0.004. These results bracket a change without identifying
the exact threshold. Witnesses use the same polynomial and residual.

质心偏差仍不超过 0.0002 nm，6 rad/nm 的四组在均方根上限
0.018、0.019、0.020 nm 时均反号。留出 0.021 nm 四组均有同号反例。
二次包络使用插值多项式三阶导数的符号，余项另加。尚未定位精确临界值。

### Force bounds from two spectral monitors / 两组谱计数

Run `python -I benchmarks/line_monitor.py > monitor.jsonl` for the
[synthetic count study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8231996748).
Replay an acquisition through the installed JSON interface with

```sh
sed -n '33p' monitor.jsonl | python -c 'import json,sys; r=json.load(sys.stdin); print(json.dumps(dict(setup=r["setup"],frames=[r["frame"]])))' | python -I -m os_photonics.line_monitor
```

The same stationary power spectrum on the declared band feeds both
complementary splitters. For t the normalized offset, first-port power
fractions are (1+t)/2 and t² respectively. Apply spectral_centroid
to t and 2t²−1, with half the frame risk per splitter. In both channels
red_gain refers to the first port and split_error is an absolute
fraction. The resulting centroid interval gives an absolute mean limit.
The upper second moment gives an RMS limit. These numerical count
bounds feed the Hermite envelopes for a single prescribed phase slope.
They cannot check the support, the assumed spectral response functions,
the phase law or the incident irradiance. Reusing a frame for multiple
models adds no independent observations.

All 768 model and calibration comparisons on 96 raw frames cover both
moments (mean interval and RMS upper limit) and both forces. With exact
calibration at 10⁶ nominal counts 42/192 resolve to opposite signs.
With 0.001 efficiency and gain uncertainties and 0.0001 split error
none resolve at that level. At 10⁹ counts both calibration settings
resolve all 128 symmetric cases each, with all 64 asymmetric holdouts
per setting unresolved. No resolved pair has the wrong sign.

两组互补分光分别按 (1+t)/2 和 t² 响应，读数给出质心与绕中心均方根界。
96 帧合成读数复用到四组模型和两套误差假设。低档精确校准 42/192 已决，
放宽校准误差后全未决。高档两套分别判定 128/192，偏斜留出各 64 项
全未决。仍需已知支撑、功率响应与相位变化规律，未证实验可行。

### Spectra sharing both monitors / 两矩等读数

Run `python -I benchmarks/line_cubic.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232056102).
The two spectra have E[t]=−0.004 and E[t²]=0.23696 exactly by rational
arithmetic. Use s=±1 and the two-point formula above. Hence both
monitors in the preceding example have identical expected responses
even with arbitrarily many photons. Equal count distributions do not
imply identical draws.

Supply an optional third channel `cubic` responding as (1+t³)/2.
Split the risk equally among all three. With Chebyshev coefficients
a,b,c,d the mean through order three is
a+(b−3d)E[t]+c(2E[t²]−1)+4dE[t³]. Add all higher absolute coefficients
and the uniform remainder as uncertainty, then intersect with the
quadratic envelopes. This is an outer bound. It does not establish
joint physical feasibility of arbitrary reported moment intervals.

For s=−1 the pair is opposite and for s=1 both forces are negative
in each of the four models. Independent concentric-layer calculations
with 64/128/256 radial subdivisions agree within 1.89×10⁻³¹ N after
extrapolation. For each calibration at low counts 64/128 comparisons
resolve opposite and the rest remain unresolved. At high counts all
128 resolve correctly. All 512 comparisons on 64 synthetic draws
cover the three moments and force pairs under the declared phase law.

两谱一二阶矩精确相同，四组均在 s=−1 时反号、s=1 时双负。新增
(1+t³)/2 分光响应后，每套校准低档判定 64/128，高档 128/128，
已决无误。512 项来自 64 帧合成计数，不能外推实际测量。

### Extra spectral phase error / 附加相位偏差

Run `python -I benchmarks/line_phase.py` for the
[registered deviations](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232111263).
The Python helper `os_photonics.line_band.phase_cost` takes the nominal
force polynomial and residual from averages, a uniform bound H on
absolute nominal offset from i below π/2, and an additional absolute
error limit d in radians. Expand each nominal mean force interval by
the returned cost in N. No assumption of common phase across wavelengths
is needed. The factor multiplying nominal force changes from 1 to
cos(δ)−tan(φ) sin(δ), within d²/2+d tan(H) of 1. Bound the mean
absolute nominal force by absolute coefficients and residual. Multiply
the linear term by the normalized RMS limit since E|t| ≤ √E[t²].
Only use this improvement when the moment bound applies to the same
power distribution. The four endpoint deviations test actual two-line
spectra and reuse the nominal radial polynomial.

At d=0.005 rad the high-count setting with calibration uncertainty
resolves 77/128 using only support for the phase cost, 128/128 with
RMS. At the held 0.02 rad both approaches retain 64/128 high decisions
per calibration. For low counts the RMS approach retains 62 and 29
per 128 with exact and uncertain calibration, versus zero by support.
All 3072 comparisons cover all four corner forces. No corner test
changes the actual relation here. Unresolved bounds do not demonstrate
a same-data ambiguity.

相位附加偏差 0.005 rad 时，高计数且含校准误差一组按支撑界判定
77/128，加入均方根界后 128/128。留出 0.02 rad 时两法高档各套仅
64/128 已决。四角偏差均未改变真实符号关系，未决不等于已有反例。

### Affine phase and power moments / 仿射相位与功率矩

In line_monitor frames supply optional `extra_phase_rad` as a decimal
string. The corresponding phase_cost_N values are additive force
uncertainties already included in force_N. Omission retains the
prescribed phase law without extra error. Use
`python -I benchmarks/line_affine.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232190690).

For φ=a+bt with |φ|≤H=|a|+|b|<π/2, bound |tan φ| by |φ|tan(H)/H
(using limit one at zero). The measured moments directly bound
E[φ²]=a²+2ab E[t]+b² E[t²]. Apply Cauchy–Schwarz to the mean of
|F tan φ|. The sum of absolute coefficients with the linear coefficient
weighted by the RMS limit also bounds the RMS of F by the triangle
inequality in the spectral L² norm. This uses the same frame for both
bounds under the original risk allocation.

For 0.02 rad additional phase error the 10⁹ count setting resolves
128/128 with exact calibration and 96/128 with uncertainty. The
held 0.04 rad setting leaves 64/128 unresolved in each high-count
case. At low counts 62 and 34 resolve there. All four phase corners
are covered in each of 2048 comparisons. No corner changed the sign
relation, so the unresolved cases require further investigation.

在 line_monitor 每帧给出 extra_phase_rad 十进制字符串，即可按相位的
均方根与名义力的均方根共同约束附加偏差。0.02 rad 高档两套校准分别
判定 128、96/128。留出 0.04 rad 时高档各半未决，四角没有变号反例。

### Known spectral lines / 已知离散谱线

For fixed spectral powers, `os_photonics.line_extrema.extrema` accepts
one pair of Arb force quadratures in N per line. Include each power
weight once. At extra phase x each pair contributes A cos x+B sin x
where A and B refer to x=0 and π/2 respectively. This uses the radial
sphere and equal-amplitude counter beam. Set error_rad below π/2.
A phase interval shorter than π has at most one stationary point per
nonconstant sinusoid. Check both endpoints and include the signed
amplitude if endpoint derivatives allow a stationary point. Sum the
quadratures before taking extrema for a common phase, or sum the
individual intervals for independent phase changes.

Run `python -I benchmarks/line_extrema.py` for the
[known-spectrum comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232256323).
Each bisection reports the last resolved and first unresolved phase
half widths in radians to within 10⁻⁶ rad. A null upper value denotes
resolution through 0.2 rad. These bracket decisions at the original
force floor, without proving the exact zero. The same phase choices
apply to both models in each explicit witness.

With known line locations and powers all eight cases retain their
nominal relation at 0.04 rad, including the negative pairs unresolved
by the count bounds. At 0.05 rad independent errors admit two relation
changes while a common error retains all eight. At 0.08 rad a common
−0.08 rad shift gives opposite forces for all four nominally negative
pairs. Their independent-error decision thresholds lie between
0.04454 and 0.05150 rad. Count uncertainty remains a separate limit.

给定准确谱线和权重，0.04 rad 时八项均保持原关系，不能据此改判有限
计数的未决项。0.05 rad 时独立偏差可改变两项关系，共同漂移仍全部
保持。留出 0.08 rad 时共同偏移 −0.08 rad 使四项原双负均转为反号。

### Installed force report / 安装后复算弱力

Install python-flint (tested with 0.9.0) for this optional utility.
Without it, the report returns missing_dependency.

```sh
python -m os_photonics --python-example line_report | python -m os_photonics.line_report
```

The example uses row 389 of benchmarks/line_affine.py. For model
continuous, supply setup and a single frame as in line_monitor. For
discrete, use setup and one frame from line_force. Status reports
the sign test at frame.floor_N. Inspect sign_test for the original
per-model result. Independently, magnitude compares each exported
absolute force interval with instrument_floor_N in newtons.
Intervals wholly below or above give below or above. Touching or
straddling gives unresolved. No force intervals give an empty list.
Text export can widen an interval, so this second test may be
conservative. Both thresholds are specified by the caller.

The bundled synthetic pair has two negative forces at 10⁻²⁸ N
resolution, both below the illustrative 3×10⁻²² N floor.
This does not establish an instrument noise level.

安装 python-flint 后可离线复算。连续谱采用 line_monitor 的 setup 和单帧，
离散谱采用 line_force 的对应输入。status 为符号判定，magnitude 按另外
指定的仪器门限逐项核对绝对力区间。示例在 10⁻²⁸ N 下同为负值，但均低于
示例门限 3×10⁻²² N。此门限并非仪器实测噪声。

### Independent reference exposures / 双臂参考曝光

Use `power.contrast=true` and supply `power.reference` to line_force
or discrete line_report. See `python -I benchmarks/line_reference.py`
for the [registered data](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232365579).
Reference counts and dark_counts are lists of one to 64 aligned
exposures, each following the original line order and arm order.
Every exposure has the same statistical and shutter assumptions.
Declare stable_gain true for common detector gains across all repeats
and the signal. ratio_error bounds the absolute deviation from one
of **each** reference reverse/forward power ratio. The signal may
have a different ratio. Use equal-duration darks per exposure.

Sum independent Poisson means by arm before taking the reference
contrast. Even with varying source levels the effective reference
ratio is a positive weighted mean of the individual ratios.
Divide out its allowed interval, intersect inferred gain with the
efficiency prior, and divide the signal count ratio by that gain.
Reserve one quarter of power risk for the reference and three
quarters for the signal. This changes the simultaneous intervals,
so choose the procedure before observing the counts.

For the 10 ppm arm prior alone both background patterns resolve
32/160 high frames. One balanced reference raises this to 81 and 77.
Sixteen balanced repeats give 115 and 110. In the aligned-background
holdout a 10 ppm reference imbalance, falsely treated as zero over 16
repeats, leaves only 47/160 high power-ratio pairs and 89/160 high
force pairs covered. No resolved sign error occurs despite this loss.
Allowing that imbalance restores coverage but resolves only 38/160.
All inputs are synthetic with stable gains.

独立两臂效率先验为 10 ppm 时，两组高档各判定 32/160。等功率参考
16 次后分别为 115 与 110。留出把反臂参考功率增大 10 ppm，忽略时
高档力覆盖仅 89/160。纳入偏差恢复覆盖，仍仅 38/160 已决。合成仿真
要求增益稳定，未证参考标定精度。

### Interchanged reference arms / 交换参考光臂

For an unknown split, replace ratio_error in the reference dictionary
with reciprocity_error, swapped_counts and swapped_dark_counts.
Keep fixed detector order and exchange the light reaching each arm.
With stable reverse/forward detector gain g and aggregate reference
power ratios r and s, the two count ratios have product g²rs.
Require a bound on |rs−1| for each line. Separate repeats need not
have the same brightness. Per-exposure swaps alone do not ensure
reciprocity of the aggregate if split and brightness vary together.
Share the reference risk equally before and after interchange.
Run `python -I benchmarks/line_swap.py` for the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232417032).

With a 10 ppm input imbalance, exact interchange resolves 80/160
high-count frames for one pair and 99/160 for eight pairs. With a
20 ppm product error, ignoring the drift over eight pairs covers
only 75/160 power-ratio pairs and 121/160 force pairs. Allowing that
error covers all 160, resolving 34. Low-count settings resolve 32
each. No resolved sign error occurred.

探测器顺序不动，交换光路，限制两次总功率比乘积偏离一的程度。未知
10 ppm 偏差下，精确交换八对高档判定 99/160。若交换后乘积偏差为
20 ppm 却未计入，力覆盖 121/160，计入后覆盖全部但仅判定 34/160。

### Variable reference brightness / 参考光亮度变化

For exact per-pair interchange with a possibly different brightness
factor in each pair, replace reciprocity_error by exact_exchange=true
and method="paired". Supply matching lengths in the four count arrays.
Intersect gains from individual pairs, allocating the reference risk
equally across pairs and both directions.

Alternatively set method="weighted" and provide brightness, a list of
predetermined positive swapped/original factors, plus brightness_error
bounding relative deviations. These factors must apply to both arms
and all lines in each pair. Weight each swapped count by the reciprocal
nominal factor and normalize all weights by a common constant so none
exceed one. Exact exchange then makes the weighted optical sums equal
at the nominal factors. For relative error e<1 each pair's weighted
ratio lies between 1−e and 1/(1−e), as does their positive mixture.
Use the contrast inversion with weighted net counts and squared weights
in the variance. The Poisson means for all 8nL raw observations have
individual upper-tail risk r/(320nL) for n pairs and L lines. This
reserves the same tenth of the reference budget r/4 for variance.

Run `python -I benchmarks/line_brightness.py` for the
[registered brightness challenge](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232460512).

A 200 ppm split variation alternates with a 50% brightness change.
Despite exact pairwise interchange the aggregate reciprocity control
is incompatible in all 640 cases. For correlated and anticorrelated
brightness the paired method resolves 67 and 64 of 160 high frames.
Known brightness resolves 104 and 101. A 10 ppm factor uncertainty
reduces both to 32. Low settings resolve 32 each under the valid
models, with no sign errors or coverage misses at either level.

分光比交替变化 200 ppm、交换后亮度交替变化 50%，即使每对精确交换，
误用汇总互易也会使 640 项全不相容。逐对反演高档判定 67 和 64/160，
已知亮度后加权判定 104 和 101，亮度误差界 10 ppm 时又各降至 32。
权重须事先给定，未处理由同一计数估计权重引入的相关性。

### Transfer of brightness error / 亮度偏差的传递

Choose method="split_bound" before collecting data. It uses the same
inputs as weighted. Write r for one original optical power ratio and
δ for the relative error in its exchange brightness factor. After
nominal brightness correction the optical ratio is
(r+1+δ)/(1+(1+δ)r), so its departure from unity is bounded by

    brightness_error |1−r| / (1+(1−brightness_error) r).

Use lower and upper Poisson mean bounds for each reference observation,
halving the per-tail risk to preserve the variance budget. Subtract
dark intervals and divide by the gain prior to bound each r on this
same event. The largest departure bounds the positive weighted mixture.
Keep the original split-independent limit if the ratios cannot be
bounded. Neither the weights nor the method are fitted from the counts.
See `python -I benchmarks/line_transfer.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232507559).

At 10 ppm brightness uncertainty on the original draws, high decisions
increase from 32 each to 104 and 101 of 160. With a new alternating
1% brightness deviation they reach 100 and 99. At 10% both methods
resolve 32 high and 31 low. All 3840 comparisons cover both force and
power ratios with no resolved sign errors. These are repeated analyses
of shared synthetic observations.

用同次参考计数给分光比加双尾界，亮度误差界 10 ppm 时高档从各
32 增至 104、101/160。交替实际偏差 1% 时高档为 100、99；
10% 时两法高档各 32，低档各 31。全部为合成计数，未验证交换精度。

### Timed gain references / 两侧参考增益

In discrete contrast mode use power.calibration in place of reference.
Provide balanced=true and fixed_per_epoch=true, with before and after
records containing counts, dark_counts and time_s relative to the signal.
The epochs straddle zero. Repeats must share a single gain per epoch.
Supply curvature_s2, a uniform bound on the magnitude of the second
time derivative of natural log reverse/forward gain in s⁻².
For times −a and b interpolate log gains with weights b/(a+b)
and a/(a+b), add ±ab curvature_s2/2, exponentiate and intersect
with the per-arm efficiency prior at the signal epoch.
The two independent reference fits each receive 1/8 of the power risk.
Time stamps are exact and exposure averaging is omitted.

Run `python -I benchmarks/line_gain_clock.py` for the
[registered gain trajectories](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232554128).

With log gain changing as 3×10⁻⁵ t+c t² relative to the signal,
the correct curvature bounds resolve 101, 92 and 33 high frames per
160 for c=0, 2×10⁻⁶ and 10⁻⁵ s⁻². All low cases resolve 32 each.
Both power and force pairs remain covered. Ignoring curvature in
the held high set covers only 65 power and 128 force pairs. Reusing
only the earlier reference as stationary gives 14 wrong sign pairs,
one rejection and no force coverage there.

两侧等功率参考用对数增益二阶导数界控制插值误差，正确预算下三组
高档判定 101、92、33/160。留出高档忽略曲率力覆盖 128/160，
只用前次参考当作恒定增益时 14 帧错判、1 帧拒绝、力全漏。
这里假定时刻精确，每组重复采样增益不变。

### Gain averaged over exposure windows / 曝光时间窗内的增益

Replace fixed_per_epoch by proportional=true and support_s, a list of
nonnegative half widths in [before, signal, after] order. Each must
cover the complete exposure including trigger uncertainty and repeated
samples. Windows must be strictly ordered and disjoint. Assume the
two optical powers within each epoch are proportional with fixed
ratio. The signal prior applies to effective gains. The phase monitor
keeps its own independent timing assumptions.

The effective relative gain is an average of instantaneous relative
gain with nonnegative forward-count weights. For continuous log gain
there is a representative time in each window. The after weight
(t−a)/(b−a) for times a<t<b increases with t and decreases with both
a and b. Evaluate the affine interpolant at both weight limits,
then expand by the curvature bound times the product of the two
maximum time gaps divided by two. No waveform is estimated.
See `python -I benchmarks/line_gain_gates.py` for the
[registered gate study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232602489).

The 0.13 s support covers both power ratios and both forces in all
640 synthetic frames, resolving 30 and 25 low frames and 32 high
frames per shift direction. The 0.03 s trigger-only control covers
the sampled outcomes but excludes the actual exposure endpoints.
Ignoring timing misses 104 high force pairs for positive reference
delay and zero for the reversed shift, with 21 and 144 high ratio
pairs covered per 160. No resolved sign error occurred.

计入触发和整个曝光支撑 ±0.13 s 后，640 帧全覆盖，两个方向低档
判定 30 与 25、高档各 32。仅按 ±0.03 s 在本样本也覆盖，却未包含
真实曝光端点。完全忽略时刻偏差时，参考正向延后的一组高档力漏
104/160。要求两臂输入功率成比例，未模拟相位监测的额外漂移。

### Repeating the same gate / 同形曝光平移

For a common translated gate supply translated_half_s=w and
same_weights=true. Here support_s bounds uncertainty in **gate centers**.
The normalized forward count weights including source variation and
detector gain must have identical shape after translation in each line.
The instantaneous log gain curvature bound C must cover the entire
time interval including all shifted supports. The signal gain prior
still applies at the effective exposure level.

For log gain h, effective log gain H(t)=log ∫exp(h(t+u)) dP(u).
Under weights tilted by exp(h), H″ is the average of h″ plus the
variance of h′. The derivative h′ spans at most 2Cw, so its variance
is at most C²w². Use C+C²w² in the center interpolation. This keeps
log-linear gains log-linear for any fixed translated shape.
Run `python -I benchmarks/line_translated.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232642358).

On the original draws, using recorded centers with ±0.001 s
uncertainty and a common translated shape resolves 89 and 88 of 160
high frames versus 32 each using the full support. On the distorted
signal holdout, falsely assuming translation covers only 49 and 68
high force pairs with either gain prior. The support model covers all.
No resolved sign errors occurred despite the interval misses.

相同的归一化正臂计数权重仅平移时，时刻记录误差 ±0.001 s 下高档
判定 89 和 88/160。信号端点权重改为 0.9 和 0.1 后误用平移假设，
高档力覆盖仅 49 和 68/160；保留全部支撑则均覆盖。

### Distorted exposures with known centroids / 已知时间质心的畸变曝光

In a timed power calibration with full support_s, optionally supply
centroid_offset_s and centroid_error_s as three decimal strings or integers
in seconds, ordered before, signal, after. The offsets shift each nominal
time to the estimated centroid of its normalized **forward counts**.
The errors include trigger uncertainty. Each resulting interval must lie
inside its own full support. These deterministic bounds must hold across
all lines including repeats. The shapes can differ between lines and
epochs. Omit same_weights and translated_half_s.

For example, for ±0.1 s gates with ±0.001 s trigger uncertainty and a
signal placing 90% of forward counts at the first endpoint, use

```json
{
  "support_s": [".101", ".101", ".101"],
  "centroid_offset_s": [0, "-.08", 0],
  "centroid_error_s": [".002", ".002", ".002"]
}
```

Let h be log relative gain with |h″| ≤ C. Each reference log effective
gain H lies on h inside its own gate. Thus |h′| ≤ L everywhere between
the outer endpoints, where L is the enclosed absolute difference of
reference H values divided by the minimum gate separation plus C times
the full time span. For any normalized exposure on a gate of half width w
and centroid m, Taylor's theorem bounds |E h − h(m)| by Cw²/2.
Jensen and Hoeffding give 0 ≤ log E exp(h) − E h ≤ L²w²/2.
Subtract the resulting reference biases, interpolate h at the possible
centroids with the curvature remainder, and add the signal bias.
The same count event controls L and the reference endpoint values.

按正臂预期计数权重给定三窗质心偏移与总误差，均以秒表示。支撑须
包含触发偏差和全部曝光。各窗波形无需相同。用参考增益范围限制
对数增益的斜率，再控制加权平均与质心值的偏差。额外质心信息来自
外部标定，不能由同一组三个总计数直接推得。

Run `python -I benchmarks/line_centroid.py` after installation with
NumPy and python-flint. In this [synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232829221)
all centroid bounds covered both ratios and both forces with no sign errors.
Counts below are decisions per 160 high frames for positive/negative shift.
Each centroid variant resolved 32/160 low frames per direction.

|Gate and per-arm prior|Support only|2 ms total centroid error|11 ms total centroid error|
|---|---|---|---|
|Common, 10 ppm|32 / 32|84 / 83|49 / 47|
|Distorted, 10 ppm|33 / 32|88 / 89|61 / 58|
|Distorted, 15 ppm|32 / 32|88 / 89|59 / 58|

The old incorrect translation control still misses 111 and 92 high force
pairs per 160 on the distorted signals. Pilot timing remains separate.
畸变留出在质心误差 2 ms 时高档判定 88 和 89/160，力和功率比均
覆盖。误用同形的旧失败仍在。相位监测仍另计时，未验证实验精度。

### Phase readout during the power exposure / 共窗相位读出

For a **constant** unit optical phasor per line with a drifting readout
reference, replace phase.timing in line_force by e.g.

```json
{"common_quadrature_weights":true,"weight_distance_s":0.002,"max_rate_rad_s":2}
```

All four channels of a given exposure must use the same normalized time
weights for their interference term. The pilot uses its own set. Bound
the mean absolute time difference under a coupling of the two weight
distributions by weight_distance_s (an upper bound on Wasserstein-1).
With rate R and distance D, the averaged unit readout factors differ by
at most RD plus differential_rad. For a true unit line phasor u and complex
signal and pilot disk centers z and a with radii e and r, this gives
|z − ua| ≤ e + r + RD + differential_rad. Divide by |a| to bound the
error about z/a. The average pilot may be attenuated. A pilot disk
touching zero leaves the result unresolved. The existing risk split
and proportional-power requirements apply. Drift of the optical
phase driving the force itself is outside this model.

Run `python -I benchmarks/line_common.py` for the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232885171).
The 640 distorted power frames with 2 ms centroid uncertainty and
15 ppm prior share 90/10 endpoint weights with the phase readout.
Independent phase supports resolve zero cases. With 90/10 and 89/11
pilot weights, the coupled bounds resolve respectively 88/91 and 85/91
high cases per 160 by shift and 32/160 low cases each. The 50/50 pilot
at D=80 ms leaves all unresolved. Both valid methods cover all power
ratios, imaginary components and forces. Incorrectly setting D=0 for the
two mismatched pilots makes all 1280 of those comparisons incompatible.

曝光期间仅允许读出参考相位漂移。每组四通道须共用干涉权重。
以两组归一化时间权重的最小平均搬移距离上界限制导频失配。
合成共窗信号对 89/11 导频高档判定 85 和 91/160，误用完全匹配
则全不相容。50/50 导频即使给出正确失配界也全未决。

### Shuttered phase channels / 相位通道独立暗帧

For integrated pilot timing, switch phase.equal_dark to false and
supply phase.backgrounds with two entries named signal and pilot.
Each entry needs dark_counts in the same row and column order as its
light counts, dark_duration_ratio (shutter time divided by light time),
stable_dark=true and efficiency_error in [0,1). The dark **rates**
must be stable across these exposures but can differ by channel.
The balanced optical model requires known photons N per quadrature
and a unit instantaneous phasor before averaging. In the two channels
of a pair the light means are N(1±x) times separate gains within
1±efficiency_error plus the respective dark means. Here x is the real
or negative imaginary part of the average phasor.

Use both tails of all light and dark Poisson means in the existing
phase risk allocation. Subtract the scaled dark intervals, divide by
the possible gains and intersect both estimates of x. The resulting
rectangle supplies a disk for the integrated pilot division. This
uses floating point confidence endpoints, with no extra allowance
for uncertain shutter duration or unmodeled detector nonlinearity.

Run `python -I benchmarks/line_bias.py` for the
[synthetic test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232936479).
For channel errors of ±0.2%, a tenfold shutter duration and 2 ms pilot
mismatch, high decisions are 85/86 per 160 by shift. Widening the
efficiency uncertainty to 1% gives 73/77. Both retain 32 per 160 low
decisions and cover every pair of phase components and forces.
Ignoring both effects makes all 640 frames incompatible.

相位信号与导频各提供四通道暗帧，假定各自暗率稳定，用时长比换算，
再按独立效率范围约束同一正交分量。合成 0.2% 和 1% 校准界均覆盖，
误用等暗且无效率偏差时 640 帧全不相容。实际曝光时长须另行校准。

### Spectral drift after monitoring / 监测后光谱畸变

In a `line_monitor` frame, supply normalized_distance as a decimal
string in [0,2] to predict a new power spectrum on the same support
with the same total irradiance and prescribed phase law. The three
monitor channels still see one common spectrum. Bound the
Wasserstein-1 distance to the target in t=(λ−λ₀)/half_nm, i.e. mean
absolute displacement under some power-preserving coupling divided
by the half width. This additional bound must come from outside the
monitor counts. At present omit extra_phase_rad when using this field.

Each Chebyshev term Tⱼ ranges from −1 to 1 with derivative bounded by
j². For a polynomial with force coefficients cⱼ, add at most
Σ |cⱼ| min(2,j² normalized_distance) to either side, reported as
transport_cost_N. Both original moment enclosures already include a
uniform interpolation and tail radius around the monitor polynomial
average. Apply that radius to the target polynomial average. This
requires no derivative estimate for the discarded terms.

Run `python -I tests/line_transport.py` for shifted masses and analytic
uniform averages. Run `python -I benchmarks/line_transport.py` for the
[registered holdout](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8232993056).
Each monitored atom t spreads to (1−ε)t+εU with U uniform on [−1,1].
Since E|U−t|=(1+t²)/2 for fixed t, a distance bound is 0.61848ε
for either twin. target_N uses eight-point Gauss integration of the
degree-15 polynomial and adds the same uniform remainder. This
independent integration uses binary64 without a roundoff enclosure.
controls, truth and force_covered refer to the original **monitor**
case. Use target_signs and target_covered for the new spectrum.

若监测后只有功率谱形发生变化，另给归一化平均波长搬移距离上界，
即可在原支撑内估计新光谱的力区间。两端总功率相同，沿用既定相位律。
目标连续谱的高斯积分只独立检查加权，未独立复算整个电磁场。

The transport bound covers all 1536 target pairs. At ε=0.002 it resolves
128/128 high and 64/128 low at each calibration setting. At ε=0.05 and
0.25 it resolves none. Reusing the monitor spectrum at ε=0.05 covers
only 24 and 122 high pairs per 128 (errors 0 and 0.001). At ε=0.25 the
unchanged model covers 0 and 64 high pairs respectively and predicts
the wrong sign pair in 64 of 128 high cases at each setting.
展宽参数 0.25 时误用原谱在两档校准下均错判 64/128 高计数帧。
搬移界可覆盖全部真值，参数 0.05 和 0.25 仍全未决。

### Calibrated broadening / 标定展宽核

With all three channels, a frame can specify e.g.
`"mixing_range":[".249",".251"]` for a fraction q fixed across the
spectrum. Choose this or normalized_distance. This model needs
independent evidence that t′=(1−q)t+qU with U independent of t,
supported in [−1,1] and with raw moments 0, 1/3, 0. Uniform U is one
example. Total irradiance and all material parameters stay fixed.
Use extra_phase_rad for additional phase error at the target wavelengths.

For monitor moments m, v, w and a=1−q the target raw moments are
am, a²v+q²/3 and a³w+aq²m. The output keeps limits for the monitor
and adds target_limits for the broadened spectrum. A wide range of q
can leave large overestimates because interval products lose dependence.
Run `python -I tests/line_kernel.py` for analytic uniform integrals and
`python -I benchmarks/line_kernel.py` for the
[registered study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233065241).
The checks use Arb Gauss-Legendre averages of the nominal polynomial
with its uniform residual and the ratio of displaced to nominal cosine.
The latter makes the integrand nonpolynomial at nonzero phase shift.
Agreement of 16 and 32 nodes is a sensitivity check there.

展宽系数在全谱固定，须另行标定。按三阶矩传递到目标谱，再估计
相位偏差。目标扰动取整体相位平移作对照，非零偏移的高斯积分阶次
一致只检验灵敏度。原监测谱与目标谱分别保留。

All 9216 synthetic comparisons cover the sampled targets, both integration
orders overlap and no resolved signs disagree. Combining both calibration
settings, q=0.25 with ±0.01 uncertainty and 0.005 rad phase error resolves
256/256 high and 137/256 low cases. At q=0.05 the same limits resolve
192 and 128 per 256. Even exact q=0.05 and zero additional phase leave
32 high cases unresolved. The earlier 64/128 high errors for each
calibration when ignoring broadening at q=0.25 remain a separate failure.
在展宽系数 0.25±0.01、相位额外偏差 0.005 rad 时，高档判定
256/256、低档 137/256。若不具备展宽核标定条件，不能套用此结果。

### Wavelength-dependent broadening / 波长相关展宽

With mixing_range, use conditional_errors to allow deviations from
the three reference moments 0, 1/3, 0 for U **at each incident t**.
For example, `[".05",0,".03"]` bounds conditional mean, the
raw second moment error and raw third moment in absolute value. It
requires the conditional second moment to equal 1/3. The perturbation
may vary arbitrarily with t inside those limits. The support stays
[−1,1] and the fraction q remains fixed across wavelengths.

For errors e₁, e₂, e₃, widen the target first moment by q e₁, the
second by 2aq√v e₁+q²e₂ and the third by
3a²qv e₁+3aq²√v e₂+q³e₃. This uses E|t| ≤ √v. Pooled calibration
of U alone cannot establish conditional moments. The symmetric
two-point control in `tests/line_kernel.py` has uniform pooled U but
a target second moment shifted by 1/8 because t and U share a sign.

Run `python -I benchmarks/line_conditional.py` for the
[conditional holdout](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233150240).
The density (1+3b sign(t)u)/2 has conditional odd moments b sign(t)
and 3b sign(t)/5. The 16-point rule integrates the polynomial times
this linear density with the original uniform remainder added once.

每个入射波长都须满足条件矩误差界。即使汇总分布与均匀核相同，
入射波长和展宽扰动相关也会改变目标谱。新增三个误差依次针对
一、二、三阶原点矩，不能把方差直接代入。

With |b|=0.005 the conditional bounds cover all and resolve 256/256
high and 132/256 low cases per direction. At |b|=0.05 they still cover
all but resolve none. Assuming independence at b=+0.05 misses all
high intervals and misclassifies 128 high and 24 low pairs. At b=−0.05
it misses all high intervals despite zero wrong signs.
条件偏差界 0.05 时全部覆盖但全部未决。忽略 +0.05 的偏差会错判
高档 128/256 和低档 24/256，负偏差无错判却仍漏掉全部高档区间。

### Monitoring each side of the center / 中心波长两侧的监测

For the specific conditional density (1+3b sign(t)u)/2, use mixing_range
with bias_range giving two calibrated bounds on b in [−1/3,1/3]. Omit
conditional_errors. Add a sides dictionary with three more complementary
monitors in the same format as linear. Their keys and normalized
coordinates are sign for sign(t), absolute for |t|, and signed_second
for t|t|. Set sign(0)=0. Each nominal red fraction is (1+coordinate)/2.
A finite transition at the center needs its own split_error allowance
or a gap in the spectrum. All six monitors see the same incident
spectrum, and each gets one sixth of the frame risk. The code rejects
some impossible combinations by checking mass, first and second
absolute moments on each side. This is only a necessary check.

Write S, A and B for the three new averages. Add qbS, 2aqbA and
3a²qbB+3q³bS/5 to the three symmetric target moments.
Run `python -I tests/line_sides.py` for individual point controls
and `python -I benchmarks/line_sides.py` for the
[registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233210760).
This comparison doubles nominal monitor photons and assumes independent
calibration of the signed bias. It does not infer that bias from the six
incident monitors.

三项补测分别估计波长偏移符号、绝对值和带符号二次矩。六通道
共用原风险预算，每通道保持原光子数，总光子预算翻倍。偏置方向和
范围仍须独立标定。跨中心波长的实际分光过渡必须另计误差。

All 3072 comparisons covered and no resolved signs disagreed. With
b=±0.05 calibrated within 0.001, each direction resolved 256/256
high and 130/256 low cases. With uncertainty 0.01 the negative
direction resolved 246 high and the positive direction 256 high.
偏差绝对误差 0.001 时双向各判定高档 256、低档 130/256，误差
0.01 时负向仍有 10 个高档未决。原三通道失配失败保留。

### Finite transition at the spectral center / 中心有限过渡

For the three side channels use e.g.
`"transition":{"half_width":0.25,"gap":0.23}` on the frame.
The monitor substitutes clip(t/r,−1,1) for sign(t) with r=half_width.
The **broadening** still uses sign(t). The independently justified
support gap means |t| ≥ gap. Use 0 if unknown. Both are in coordinates
normalized by the spectral half width. At r=0 the monitor is ideal.
The existing split_error must cover remaining nonideal response.

For k=0,1,2 maximize xᵏ(1−x/r) on gap ≤ x ≤ r at
max(gap,kr/(k+1)). The errors vanish for gap ≥ r. Add this uncertainty
to the measured moments. Only increase the upper endpoint for |t|
since the finite transition always underestimates it. These bounds
use floating point with 2×10⁻¹⁵ absolute padding at nonzero errors.
Run `python -I tests/line_transition.py` for analytic and grid checks.
The [registered study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233289242)
in `python -I benchmarks/line_transition.py` halves nominal photons per
channel, preserving the original three-channel total. Backgrounds and
calibration uncertainties remain fixed.

补测分光器采用分段线性过渡，展宽核仍用符号函数。中心无光区
须独立确认，未知时设为零。每通道名义光子减半，六通道总预算与
原三通道相同，单通道背景保持不变。

With the 0.23 gap and r=0.2, 0.25, 0.4 the method resolves respectively
512, 512 and 384 high pairs per 512, and 256, 254 and 109 low. Without
the gap it resolves 128, 128 and 96 high and no low. Both cover all
side averages and forces. Ignoring the r=0.25 transition makes all
high frames incompatible. It misses all low side averages even though
the low force intervals cover. At r=0.4 all such frames are incompatible.
有 0.23 空隙时三种过渡宽度的高档判定 512、512、384/512，
无空隙信息仅 128、128、96。忽略 0.25 过渡时低档力区间虽覆盖，
补测三矩的联合区间却全部漏掉真值。

### Three-channel limits for signed broadening / 三通道推导两侧矩界

Supply mixing_range and bias_range without sides or transition.
The installed monitor will bound the unobserved signed moments from
the three ordinary moment intervals alone and return implied_sides.
This needs the same calibrated signed conditional law but no gap at
the center. All wavelengths in [−1,1] remain admissible.

For either z=t or z=−t and h=8/40 through 12/40 in steps of 1/40, write
Q=(1−z)(z+h)² ≥ 0, C=2/(1+h)² and Hₖ=−zᵏ+C(z+h)².
The difference sign(z)zᵏ−Hₖ lies between multiples of CQ.
For z<0 its ratio to CQ is −1/(1−z) except at the joint zero.
For z>0 the respective ratios for k=0,1,2 are

* (1+z+2h)/(z+h)² ≤ (1+2h)/h²,
* (z−h²)/(z+h)² in [−1,1/(4h(1+h))],
* −(2hz+h²(1+z))/(z+h)² in [−2,0].

The bounds extend to z=1 by continuity of the residual inequality
and to z=0 by taking the mean of the one-sided limits. Integrate Hₖ
and Q using the observed moments. Intersect the bounds from all
directions and h after restoring the sign convention. These are
polynomial inequalities, with no assumed number of spectral peaks.
See `python -I tests/line_dual.py` and the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233380228)
in `python -I benchmarks/line_dual.py`.

只给展宽范围和方向偏差范围，不给额外分光通道。用非负三次多项式
控制符号函数及其一、二次加权值，只需原三矩，不预设谱峰数量
或中心空隙。方向偏差的标定条件仍保留。

At b=+0.05 and −0.05 with independent ±0.001 calibration, the three
channels resolve 256/256 high per direction and respectively 128
and 108 low. All 1024 side triples and target pairs are covered with
no wrong decisions. For context the separate fixed-budget six-channel
study with no gap at r=0.25 resolves 128/512 high and no low using
direct side intervals alone. These studies share truths but use
different draws. The original unsigned uncertainty model at |b|=0.05
still resolves none.
独立标定 b 误差 ±0.001，原三通道双向高档各判定 256/256，
低档分别 128 和 108。原无方向界仍全未决。六通道同预算对照
使用另一组计数，未将两套区间联合收紧。

### Opposite signs in a moment box / 矩区间内的反号证据

Run the following after installation with python-flint, NumPy and
SciPy. Keep the first output as input to the second.

```sh
python -I benchmarks/line_dual.py > sides.jsonl
python -I benchmarks/line_witness.py < sides.jsonl > alternatives.jsonl
```

For the [registered search](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233456905),
each unresolved low frame supplies a box for the three incident
moments and a pair of known target signs. At the true signed bias,
minimize each projected force times its true sign over nonnegative
weights on the same band. The grid contains multiples of 0.01, the
two interior points and ±0.001. The LP uses an inward 10⁻⁸ margin
only to propose candidates. `os_photonics.line_witness.certify`
accepts relative positive masses, rational or decimal normalized
positions, the limits dictionary and a matching line_monitor basis.
It checks normalized moments against the original box and integrates
each conditional polynomial with Arb Gauss-Legendre weights by Clenshaw
evaluation, adding the uniform force remainder. A reversal requires at
least one opposite force beyond the original 10⁻²⁸ N floor.

This demonstrates ambiguity after reduction to three marginal intervals.
The witness need not reproduce the raw Poisson likelihood or the same
nuisance calibrations. A failed search on a finite grid cannot establish
uniqueness. Run `python -I tests/line_witness.py` for an analytic check.

对未决低计数帧，在原三矩区间内寻找另一组入射权重。线性规划只提名，
用原区间和含余项的独立求积复核。若反号成立，说明压缩为矩区间后
存在歧义，未要求原计数似然相同。有限网格未找到反例不能推断唯一。

Of 512 low frames, 236 already resolved. Of the remaining 276, all 552
candidate spectra passed the moment checks. At least one reversed a
force in 248 frames (128 positive-bias, 120 negative-bias). The other
28 negative-bias searches remain unresolved.
低档未决 276 帧中，248 帧有反号证据，余下 28 帧均属负偏置，
尚未找到反例。此处仅对矩区间模型下结论。

### Same nominal counts across monitors / 三通道共同曝光量

Use `os_photonics.split_exposure.fit` with channels (linear, quadratic,
cubic dictionaries in order), red_fractions ((1+m)/2, v, (1+w)/2),
the total alpha and optionally nominal_range in positive expected counts.
This model requires equal nominal photon scale N across channels.
Each channel has its own red gain, efficiency and splitting biases.
The function returns rational strings for a feasible N, split fractions,
gains, efficiency factors and light and dark means. Arithmetic is rational
relative to the binary64 Poisson confidence endpoints. The returned
closure may touch zero even though the witness uses N>0.

After subtracting the possible backgrounds and dividing out gain factors,
write [a,b] and [c,d] for the two nominal arm count intervals. With
[l,u] the red fraction interval including split error, require a common
point in [l,u], [a/N,b/N], [1−d/N,1−c/N]. Pairwise intersection gives
a+c ≤ N ≤ b+d, a ≤ uN, c ≤ (1−l)N, lN ≤ b and (1−u)N ≤ d.
Intersect across all channels, construct the individual nuisance values
and check each predicted mean. See `python -I tests/split_exposure.py`.

Run `python -I benchmarks/line_exposure.py < alternatives.jsonl` for
the [registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233517634).
All 512 original spectra admit witnesses for a common scale of 10⁶.
None of the 552 fixed alternatives admit **any** common scale, hence
none pass at 10⁶ or within 0.1% or 1% either. A separate linear program
with one variable per red arm plus N also found zero jointly feasible
and 552 feasible when the scales are independent. This rejects those
specific alternatives. It leaves open reoptimization under the extra
constraint. Feasibility here concerns confidence intervals for means,
without equating likelihoods.

原 512 帧真值均与共同名义光子数 10⁶ 相容。552 个原候选在每通道
单独定标时均相容，但要求同一名义总量时全部失败。原三矩反号
证据仅针对放宽后的区间模型，不能代替共同曝光约束下的重新搜索。

### Refit the spectra and dose together / 共同曝光下重求候选谱

With the same alternatives.jsonl as above, run

```sh
python -I benchmarks/line_exposure_lp.py < alternatives.jsonl
python -I benchmarks/line_shared.py < alternatives.jsonl > joint.jsonl
```

The first command checks each fixed alternative with one red-arm variable
per monitor and a common nominal count. The second [registered search](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233572058)
changes the spectral weights. For scale reference n=10⁶, introduce
z=n/N. For each monitor add a red fraction r within the allowed split
error of the spectral average. Impose az/n ≤ r ≤ bz/n and
cz/n ≤ 1−r ≤ dz/n in the notation above. Atom masses are nonnegative
and sum to one. The classifier minimizes one signed force at a time,
using 10⁻⁸ inner padding on the arm bounds to propose witnesses.
It checks rational count feasibility and the original Arb moment and
force conditions independently. Check the shared field for new candidates,
including their light and shutter means. The earlier trials remain as
a control. No failure to find a candidate is a uniqueness test.

优化中加入共同曝光倒数及每通道实际红臂分光比例，沿用原网格。
新的 shared 字段保留逐项光暗计数均值和力区间，原 trials 字段
只作对照。核偏差固定在合成真值，校准偏差允许在原界内各自取值。

All 2208 proposals passed both checks. Of 276 unresolved low frames,
248 admit reversals with an unknown common scale. The same 248 have
reversals with ±0.1% or ±1% limits. For exactly 10⁶, 242 have reversals.
No new frame was found outside the earlier 248 moment-box reversals.
After refitting, the reversed spectra satisfy simultaneous light and
dark mean intervals. They need not have equal likelihood to the
generating spectra.
重新优化后 2208 个候选均通过复核，276 帧中共同曝光未知、
±0.1% 或 ±1% 均有 248 帧可反号。精确给定 10⁶ 时仍有 242 帧。
这与固定候选全部失败并存。剩余未找到的帧未定。

### Continuous sign checks after witness search / 反例搜索后的连续界

Run `python -I benchmarks/line_certificate.py < joint.jsonl` with the
preceding output. The [registered subset](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233659617)
contains the 34 low frames without an exact-dose sign reversal in the
search. The two conditions use either ordinary incident moment ranges
or their intersection with the separate red and blue count bounds
at exactly 10⁶ nominal photons per channel. The true generating
moments must still lie inside. A bound concerns every spectrum
satisfying those moment conditions, conditional on the count event
and specified physical model.

`os_photonics.line_certificate.sample` converts the Chebyshev polynomial
into powers and averages each monomial after broadening. On each half
of the band, write β=b sign(t). For even k, E[Uᵏ]=1/(k+1), for odd k
it is 3β/(k+2). The dependence on β is affine. Enclose both bias
endpoints and both limits at zero, hence also their mean for sign(0)=0.
For a proposed cubic at+b₂t²+ct³, subtract it from the oriented force
and check the minimum sampled residual. Deduct the optical remainder
and a curvature allowance of (M+2|b₂|+6|c|)/(8n²) for n equal segments
per half. M is the largest sum of absolute second derivative coefficients.
Finally add the cubic expectation over the moment intervals.
The LP only proposes coefficients. The Arb recheck is independent
of its convergence tolerance. Use the same working precision for both
steps. See `python -I tests/line_certificate.py` for a minimum between
grid points and a discontinuity at the center.

在精确曝光反例搜索剩余的 34 帧上，把候选三次式从带方向的力中扣除，
用二阶导数界覆盖每个网格间隙，再加回三次式的矩区间下界。正负
半轴分开求积，中心同时纳入两侧极限。线性规划只提供候选系数。

Both grid levels give the same counts. At b=−0.05 the original
moment box excludes reversals in 28/34 and exact exposure in 34/34.
The six extra decisions have actual reversing witnesses when the
common exposure is free. Allowing b=−0.05±0.001 leaves respectively
24 and 28 decisions per 34. No projection of the calibrated uncertainty
onto a single fitted bias is justified.
两档网格一致。偏差固定真值时原矩界排除 28/34，精确曝光排除
34/34。多出的六帧在共同光子总量未知时有反号见证。允许偏差
±0.001 时分别为 24 和 28，不能把固定真值结果当成校准范围结果。

### Common versus wavelength-dependent bias / 全谱共同偏差

Run `python -I benchmarks/line_endpoints.py < joint.jsonl` for the
[fixed-bias check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233732983).
The earlier grid construction encloses the worst bias at each
wavelength separately. When one unknown value of b applies throughout
the spectrum, each admissible measure has an average force affine in b.
A lower bound at each endpoint thus suffices for the full segment,
even if the two bounding polynomials differ. A change of sign between
the generating spectrum and a candidate can now involve a change in b
within its calibration range. The common photon scale remains one
variable shared by all three monitors for that candidate.

Recheck with `os_photonics.line_certificate.fixed_bias` using a prepared
model and the saved row. Index i selects the force profile.

```python
from os_photonics.line_certificate import fixed_bias
cases = row["endpoints"]
proposals = [(b, data["checks"][i]["slopes_N"]) for b, data in cases.items()]
direction = next(iter(cases.values()))["checks"][i]["sign"]
check = fixed_bias(model=basis[i], limits=row["limits"], mixing=".25",
                   segments=512, direction=direction, proposals=proposals,
                   floor_N="1e-28")
```

The result excluded means every admissible force has the proposed
sign beyond the supplied floor. It does not verify the inputs or the
direction used as a reference. For an analytic example in
`tests/line_certificate.py`, opposite unit endpoint masses cancel
a common bias but can reverse sign when the bias varies with wavelength.

当偏差在全谱固定时，平均力随偏差仿射变化，可分别用两个不同的
三次式检查端点。候选反例允许在标定范围内更换偏差。方向和模型、
矩限、计数条件须另行核对。随波长改变偏差时保留原逐点界。

On these 34 frames, fixed b in [−0.051,−0.049] excludes reversal for
28 with free common exposure and 30 with exact exposure. The other
six and four respectively have verified reversals at −0.051, including
four free-dose frames also reversing at −0.049. For comparison, varying
b across wavelengths previously gave 24 and 28 exclusions.
全谱共用偏差时，34 帧中总量未知排除 28、精确曝光排除 30，
其余 6 和 4 帧在 −0.051 端点有反号见证。仅限所列合成输入与
各通道标定假设，未证明真实仪器分辨率。

### Replay two candidate spectra / 两个候选谱的安装复算

After installing with python-flint, run

```sh
python -I -m os_photonics.line_report < examples/line_alternatives.json
```

This [synthetic example](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233804134)
uses the first exact-dose reversal from the joint search.
In continuous mode, add alternatives to a three-channel frame request
at the same level as frame, with nominal_counts per monitor, mixing
and bias as decimal strings inside the calibration ranges and two
spectra. Each has positions in normalized t (including rational strings)
and masses as positive relative decimals or integers. Use the nominal
phase law without extra phase uncertainty. This rechecks supplied
candidates without searching or requiring SciPy.

The main status stays unresolved. The alternatives status is reversal
with reversed_profiles=[0]. The first model changes from about
+4.80×10⁻²⁵ to −4.07×10⁻²⁶ N while the second stays negative.
The alternatives share nominal counts and kernel parameters. The
calibration and background witnesses can differ within their intervals.
At double the nominal counts both candidates are incompatible.
A not_demonstrated result cannot exclude other spectra. The diagnostic
uses frame.floor_N, separately from instrument_floor_N for the main
force intervals. Neither magnitude is a measured instrument limit.

三通道使用相同的名义光子数和展宽核参数。两个候选在原始光暗
均值区间内均可行，但各自允许使用不同的校准偏差。全谱结果仍未决，
第一个模型有反号见证。此处不搜索新候选，也不证明实验可分辨。

### Same calibration for both spectra / 两候选共用标定

Inspect alternatives.shared_calibration in the installed report or use
`os_photonics.split_exposure.shared` directly. For each monitor pass
one pair of nominal red fractions as red_pairs, with channels, total
alpha and a positive nominal_counts. One additive red split shift applies
to both spectra with opposite shift in blue. Arm efficiencies, relative
red gain and shutter background are also shared between the two
candidates. Different monitors can still have different calibrations.
The shared check and the sign reversal test are separate fields.

For one arm let the nominal fractions be l≤h, the light mean interval
[A,B] and the shutter mean interval scaled to light time [C,D].
The common positive scale G includes dose, gain and efficiency.
Cap G by (B−A)/(h−l) when h>l. A common shift δ must satisfy
G(l+δ) ≥ max(0,A−D) and G(h+δ) ≤ B−C. With the cap, the shift limits
vary continuously over admissible G and overlap at every G before
clipping to physical fractions. Use the lowest lower and highest upper
endpoint. Intersect with the other arm and split calibration, then
construct and verify the nuisance parameters. A compatible result can
have distinct expected light means for the same observed counts.

Run `python -I benchmarks/line_paired.py < joint.jsonl` for the
[registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233858656).
All 552 refitted exact-dose spectra remain compatible when paired with
the generating spectra. This preserves reversals in 114/128 low
frames with exact calibration and 128/148 with calibration uncertainty.
The separately chosen nuisance values from the previous report are
still available. The new field provides a single simultaneous witness.

逐通道的分光偏移、增益、效率和暗率要求在两个候选之间共用。
精确曝光重求的 552 对均相容，保留 242/276 帧反号。两个光计数
均值可以不同，只要求同在原置信区间内。未要求不同通道共用参数。

### Likelihood of a fixed pair / 固定两谱的联合似然

Set alternatives.independent_poisson=true in line_report only for
independent Poisson light and shutter observations. With a compatible
shared calibration the fixed_pair_likelihood field gives the natural
log likelihood ratio (second over first) for the original counts.
Equal dark means cancel. The spectra and calibration can depend on
these counts, so the ratio is descriptive. For a separate study use
`os_photonics.line_likelihood.compare(means=[[1,4]], counts=[2],
risk=.005, repetitions=[1,16])` with one pair per observation.
If a zero mean rules out positive counts the log ratio is null and
impossible_indices identifies the zero-based hypothesis. Both
impossible raises ValueError.

For **new** independent exposures freeze both vectors a,b of expected
counts including background. For k repetitions the product Poisson
affinity is ρ=exp(−kD), D=Σ(√a−√b)²/2, from summing the geometric mean
of the two mass functions. A likelihood ratio test at unity has each
error ≤ρ by integrating that geometric mean on the error region.
For any test the larger error is at least (1−√(1−ρ²))/2 from the
equal-prior Bayes error and Cauchy–Schwarz on the difference of
square roots times their sum. Compare both bounds with the same
per-side target risk (frame.alpha). sufficient_repetitions is the
smallest integer satisfying this upper bound, null for identical means.
These binary64 diagnostics can underflow for large kD. A zero printed
bound does not mean an error-free decision.

Run `python -I benchmarks/line_likelihood.py < paired.jsonl` on
line_paired output for the [fixed-pair comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234101635).
A repetition uses the same nominal dose on **each** monitor with
its dark exposure. No readout drift, saturation or unknown nuisance
search is included. Even sufficient separation of every listed pair
would leave other feasible spectra untested.

仅独立 Poisson 光暗计数可启用 independent_poisson。原帧已用于选择
候选及标定，似然比只作描述。固定两组均值后，新曝光的逐侧误差
按亲和度给出上界，任意判别最坏侧误差另给下界。两界跨越目标时
保持未决。次数指三通道各自重复同等光暗曝光，未考虑漂移，
原力判据及未决记录不变。

### Test near the force floor / 接近力门槛的两谱

Run `python -I benchmarks/line_mixture.py --example` or pass
line_paired output on stdin without the flag. The
[mixture study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234146285)
holds dose, calibration, phase, broadening law and material fixed.
For each reversing profile, mix the incident **powers** of the two
spectra. The weights in each output row are fractions of the second
spectrum, one fraction per new hypothesis. Use the indicated input
row and candidate indices (zero based). The force and each light mean
are affine in this weight. Every intermediate mean stays inside its
original interval. Recompute the means independently from the
interpolated moments with rational arithmetic. Round the weights
toward a nearby binary64 value targeting twice the force floor on
each side, clipping at the endpoints. Check the signed forces with
Arb at 224 bits before evaluating statistical bounds.

For the example, both mixtures contain about 92% of the second
spectrum. The first profile gives about ±2×10⁻²⁸ N. After 65,536
independent repetitions, any decision between these two fixed mixtures
still has worst-side error at least 0.0822. The affinity upper bound
reaches .005 at 580,165 repetitions. These are conditional bounds
for a new pair, not a required acquisition time for the original
generating spectrum.

沿原反号两谱的非相干功率混合线段选择两点。原模型及标定固定时，
力和读数均值均线性变化。用三矩和分光标定按有理数复核各均值，
沿用原力门槛。示例中新两谱的判别难度远高于原端点，重复
65536 次的最坏侧错误下界仍超过 8%。这是可行域内的合成反例，
不代表生成谱实际接近零力。

### Spectra with exactly equal moments / 严格等矩的光谱

Run `python -I tests/line_metamer.py` then
`python -I benchmarks/line_metamer.py < paired.jsonl > equal.jsonl`.
The [registered search](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234200537)
uses the same paired stream as the mixture study. For each reversing
profile choose a power mixture near its force zero. On any five
distinct normalized wavelengths tᵢ change their masses in proportion
to 1/∏ⱼ≠ᵢ(tᵢ−tⱼ). These coefficients annihilate every polynomial
through degree three by the leading coefficient of the Lagrange
interpolant. Take each feasible step up to the first zero mass.
`os_photonics.line_metamer.alternatives` yields the input and such
endpoints with exact rational checks, here adding ±.001 as optional
positions. No lower bound on spectral line spacing is assumed.

The benchmark checks both extrema against the same six mean signals
before adding the identical backgrounds. Thus independent Poisson
counts have identical joint laws at every dose multiplier under this
monitor model. Evaluate each atom with the same broadened kernel and
224-bit force enclosure as before. The first example spans
−2.11×10⁻³⁰ to +4.86×10⁻²⁵ N. The low end misses the negative
threshold. These extrema cover only the enumerated steps. A failed
search cannot exclude other pairs.

在五个不同波长上按拉格朗日插值最高次系数调整功率，保持零到
三阶矩严格不变。共用同一标定时，六臂信号和暗场均值分别相同。
只对枚举的可行步长比较力。第一例负端仍未达原阈值，不能据此
排除其他反号谱对。

### Equal likelihood with opposite forces / 同似然与反向力

```sh
python -I benchmarks/line_offset.py paired.jsonl < equal.jsonl > offsets.jsonl
python -I benchmarks/line_offset.py paired.jsonl --example < equal.jsonl > replay.json
python -I -m os_photonics.line_report < examples/line_equal.json
```

The last command uses the first generated request directly. Retain
the long integer masses exactly when parsing JSON. The
[admixture check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234267592)
revisits only the failed equal-moment searches. Add the same power
fraction of either original endpoint to both spectra. Their moments
remain identical and both sets of light means stay within the original
bounds by convexity. For each endpoint the smaller of the two signed
margins is the minimum of two affine functions. Test the interval ends
and an approximate crossing, then check the selected forces with Arb.
This searches two segments per pair.

For the first example, adding about 85.7% of the original candidate
gives approximately −3.485×10⁻²⁶ and +3.485×10⁻²⁶ N on profile zero.
A fresh installed replay constructs a shared calibration and recomputes
both forces directly. All six light means and the dark means coincide.
The log likelihood ratio is zero and no repetition can lower the
worst-side error below one half under identical count laws. This
applies to these alternatives at the fixed broadening parameters.
The original generating spectrum and the full force interval remain
separate diagnostics.

只对前一步未过门槛的候选，向两谱加入相同比例的同一种光。
第一例两谱零到三阶矩仍完全相同，第一材料力已严格反号。原三通道
及相同响应条件下，单靠提高计数无法区分。复算请保留 JSON 中的
大整数权重。固定展宽核下的合成反例不代表真实仪器误差。

### Wavelength-dependent bias / 随波长变化的偏差

Run `python -I benchmarks/line_chromatic.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234306367)
on line_equal. Keep q=.25. For each atom the conditional density
is affine in b(t), so evaluate only b=−.051 and −.049. Interpolate
for the midpoint and the two laws −.05±.001t. For free variation
take the interval hull at each wavelength. To bound second minus
first with the **same** bias law, subtract the two atom weights
before accumulating intervals. The independent version subtracts
the final force intervals.

For the first profile both forces keep opposite signs over the full
box. Their centers are about ±3.485×10⁻²⁶ N with radii below
3.14×10⁻²⁶ N. The difference has radius below 1.5×10⁻²⁷ N under
the common law, versus about 6.26×10⁻²⁶ N independently. Both forces
on the second profile stay negative. This covers the specified
kernel variation only, with the monitor response unchanged.

固定前一例两谱和展宽比例，逐波长允许 b(t) 在 −.051 至 −.049
之间任意变化。第一材料仍严格反号，第二材料两谱均为负。
共用偏差函数时先对相同波长的权重作差，可保留两谱间的相关性。
这里未改变监测器分光函数。

### Additional monitor / 补充监测器

Run `python -I benchmarks/line_extra.py offsets.jsonl < equal.jsonl`.
The [frozen comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234383448)
uses all 260 reversing cases from equal.jsonl and all 110 recovered by
common admixture. On each resulting **fixed** pair, add a complementary
monitor at the extra dose N with known background 23 red and 31 blue.
The red fraction is t⁴ or (1+clip(t/h,−1,1))/2, averaged with power
weights. The ideal sign limit splits the center equally. With known
calibration use both arms and the affinity test above. With bounded
calibration use red alone. For either red fraction allow ±.0001 split
error and independent relative gain and efficiency errors ±.001.
When the two red mean intervals separate, call their nearest endpoints
a<b. Decide higher red for counts ≥ceil((b−a)/log(b/a)). Check the
two one-sided Poisson Chernoff bounds at this threshold and one count
below, respectively. An overlap gives no conclusion from this test.

| Red response | Known, 10⁶ | Known, 10⁹ | Bounded, 10⁶ | Bounded, 10⁹ |
|---|---:|---:|---:|---:|
| t⁴ | 0 | 0 | 0 | 0 |
| h=.25 | 4 | 342 | 0 | 48 |
| h=.01 | 345 | 370 | 260 | 339 |
| h=.001 | 369 | 370 | 366 | 368 |
| Ideal sign | 369 | 370 | 366 | 368 |

Counts are sufficient cases out of 370 at .005 per side. No pair had
exactly equal fractions on these extra channels. Even at 10⁹ the
quartic monitor had 368 impossible and two unresolved known-calibration
cases. This synthetic design adds photons and assumes stable dark rates.

表中按新增通道剂量列出满足逐侧错误 .005 充分条件的谱对数。
原三通道不变。已知标定用双臂，有界标定仅用红臂最坏均值。
未达充分条件不一概判失败。固定的 370 对不能覆盖任意新光谱。

### A counterexample for finite ramps / 有限宽斜坡反例

```sh
python -I benchmarks/line_clusters.py > clusters.json
python -c 'import json; print(json.dumps(json.load(open("clusters.json"))["request"]))' | python -I -m os_photonics.line_report
```

The [narrow cluster check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234399078)
starts with a common mixture of the line_equal spectra. Move 1% of
total power from t=.001 to either of two new clusters. On the six
nodes ±1, ±2, ±3 times 10⁻⁵ take the positive and negative parts of
the Lagrange leading coefficients separately and normalize each.
Their first four moments agree by exact arithmetic. Every centered
linear ramp with half-width h≥.001 is affine across all six nodes.
Hence even adding such ramps **and** the quartic monitor leaves the
two spectra with equal expected readings at shared calibration. The
ideal sign monitor has red fractions differing by .002.

In the discontinuous signed broadening model the first force profile
is approximately ±3.184×10⁻²⁷ N and both second-profile forces are
negative. The old three-channel frame remains compatible. This
construction assumes arbitrarily narrow lines, no minimum spacing,
and a target response that changes discontinuously across the center.
A physical spectrometer or target may smooth both responses.

从同一混合谱取出总功率的 1%，分别移至中心附近的两组窄线。
两组前四阶矩相同，所有半宽至少 .001 的中心线性斜坡读数也相同。
原不连续展宽核下第一材料反号。此处允许极窄线距，不能据此推断
真实展宽核在中心有跳变。

### Finite transition in the target / 目标响应也有过渡带

Run `python -I benchmarks/line_smoothed.py < clusters.json`.
This [sensitivity test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234449175)
keeps the same two incident spectra. Replace sign(t) in the **target**
broadening density with clip(t/g,−1,1). The monitor laws stay fixed.
At each atom interpolate the zero-bias and signed-bias forces with
weight min(1,|t|/g). Between successive absolute support values the
force is affine in 1/g. Include all such knots up to .25 and solve
the first loss of the initial (+,−) classification at ±10⁻²⁸ N.

On the first profile, g=10⁻⁵ preserves the initial reversal. The
first loss is near 1.632485×10⁻⁵ (normalized width, uncertainty below
4×10⁻¹¹ in this calculation). At 2×10⁻⁵ the forces are opposite in
the **reverse** order, about ∓7.96×10⁻²⁸ N. At 3×10⁻⁵, .0001 and
.001 both are unresolved. At .01 and .25 both are positive. The
second profile stays negative in all sampled cases. A first crossing
cannot establish a monotonic transition.

只改变目标条件展宽核的符号过渡半宽，保持输入和监测器不变。
两力在相邻折点之间对半宽倒数呈仿射关系。第一材料最初的
正负顺序在约 1.632485×10⁻⁵ 首次失效，2×10⁻⁵ 时变为负正，
随后又有未决和同正样本。第二材料各样本仍同负。

### Optical motion inside a gate / 门内光学相位变化

The integrated pilot option of line_force accepts an extra object
in phase, for example

```json
{"motion":{"optical_span_rad":0.04,"signal_width_s":0.2,
"matched_force_weights":true,"constant_power_ratio":true}}
```

Give an upper bound on the full unwrapped optical phase span for
every line and the full temporal support width. Require a constant
counter/forward power ratio per line and the same normalized weights
for the signal quadratures and the desired force average. The
instantaneous optical phasor u(t) still has unit modulus. The
imaginary output now bounds Im E[u] and unit_projection accounts
for the possible loss in modulus. Omit motion for constant u.

With reference a(t), signal quadratures observe E[ua]. For either
unit phasor on an arc of span w, the RMS deviation from the mean is
at most min(1,w/2) by comparing with the arc midpoint. Apply
Cauchy–Schwarz to E[ua]−E[u]E[a]. Use the optical span for u and
the reference rate times signal_width_s for a. Add this product
bound to the existing pilot transport and differential mismatch.
The mean optical modulus is at least max(0,1−w²/8) by projecting
on the arc midpoint. This remains a quasi-static force model.

Run `python -I benchmarks/line_motion.py` for the
[synthetic gates](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234513444).
Both phase and force intervals cover all 640 moving-model cases.
With optical half-span .02 rad, 7/160 low and 95/160 high cases
resolve both signs. The fixed model misses the true imaginary
means in 96/160 per dose even though the force intervals cover.
At .2 rad the moving model is unresolved throughout and the fixed
model incompatible throughout. No dark drift is included.

光学相位和读出相位在同一门内变化时，不能将两个均值之积当作
乘积的均值。motion 指定光学相位全跨度和时间全宽，各线功率比
须恒定，力与信号权重须一致。输出为门平均量。光学半跨度 .2 rad
时虽覆盖真值，所有判别仍未决。

### Shutter drift during optical motion / 门内运动与暗率漂移

In either phase.backgrounds.signal or phase.backgrounds.pilot set
stable_dark=false and supply dark_change_counts. This is a common
absolute limit per arm and per line on the shift in **expected**
background counts for one light exposure. It excludes counting noise.
If the shutter mean divided by the duration ratio lies in [a,b], the
light background lies in [max(0,a−D),b+D] for D=dark_change_counts.
The original stable_dark=true case takes no D. The separate beam
power monitor retains its own background assumptions.

```sh
python -I benchmarks/line_motion.py > motion.jsonl
python -I benchmarks/line_dark_motion.py < motion.jsonl
```

The [synthetic drift replay](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234550555)
covers the paired imaginary means and both forces in 1280/1280
bounded-drift cases. At optical half-span .02 rad, D=2×10⁷ gives
7/160 low and 95/160 high decisions. For D=2×10⁸ these drop to
0/160 and 68/160. Incorrectly assuming stable backgrounds gives
320 incompatibilities at that larger drift. All .2 rad cases with
declared drift remain unresolved.

将暗场平均计数按曝光时长换算后，另加每臂每线的绝对漂移上界。
此界以一次开门曝光的期望计数表示。光功率监测器的暗场假设另计。
本例漂移变大时保留未决，错误假定暗率恒定出现 320 个不相容。

### Time-tagged line measurements / 带时间标签的双线计数

```sh
python -I -m os_photonics.line_segments < examples/line_segments.json
python -I benchmarks/line_segments.py < motion.jsonl
```

Use `os_photonics.line_segments.solve(**request)` with the same setup
as line_force and one frame. Replace phase with a list phases. Supply
positive relative weights (integers or decimal strings) for the desired
force average. Each phase record has its own photon scales and pilot.
Require matched_force_weights=true and constant_power_ratio=true.
The normalized gate weights apply to every line. They are independent
of the pilot exposure fractions. The power calibration is reused with
the same physical power ratio throughout. Split alpha across gates,
then use the existing split within each gate. This conservatively
counts the shared power risk more than once. Average the force and
imaginary intervals only after per-gate inference. A missing interval
blocks the average. A gate with ambiguous signs can still contribute
a bounded interval.

The [synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234584450)
splits the same photon budgets over two times. Signal fractions are
.9 and .1, pilot fractions .89 and .11. The extra information consists
of the time labels. Both pooled and segmented models cover all
640 cases. With .2 rad optical half-span and high power-monitor counts,
segmentation resolves 128/160, pooling 0/160. Both remain at 0/160
with low counts. Swapping the gates without swapping their weights
gives 64 incorrect decisions at high counts and .2 rad.

总光子预算不变，按各自时间标签先校正导频，再按实际力的权重
求平均。分段权重须与被测功率匹配，所有线使用相同归一化权重。
半跨度 .2 rad 的高档判定从 0/160 升至 128/160，低档仍为零。
错误交换时间标签而保留原权重会在该高档造成 64 个错误判定。

### Uncertain target weights / 目标时间权重不确定

In the line_segments frame, optionally add
`"weight_ranges":[[".89",".91"],[".09",".11"]]` for a nominal 9:1
pair. Provide integer or rational-string limits on normalized weights,
including the normalized nominal vector. The unknown weights sum to
one. Keep the photon scales in the individual phase observations fixed.
For each force and imaginary coordinate start from the lower weight
limits. Fill the remaining mass first at the smallest lower endpoint
for a minimum, or largest upper endpoint for a maximum. Ordering and
allocation use exact rationals on the directed Arb endpoints.
Different extrema need not use the same weights. Printed Arb radii
round outwards, so two formatted intervals need not be nested when
their unformatted ranges are nested.

Run `python -I benchmarks/line_gate_weights.py < segments.jsonl`
with the preceding time-tagged benchmark output. On the
[640 fixed cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234648949)
all four ranges covered both force and imaginary targets. At .2 rad
and high counts the first-weight ranges .9±.001, .9±.01, .9±.1 and
[0,1] resolved 128, 121, 64 and 64 of 160 respectively. The low-count
cases remained unresolved at that span. With unrestricted weights
all 640 reversed-weight force targets were also covered.

各门光子标定不变，目标积分权重在区间内且总和为一。逐坐标求极值，
不要求不同极值同时实现。第一权重全未知时，原始与对调后的两组
力真值分别在全部 640 帧均覆盖，半跨度 .2 rad 高档只判定 64/160。

### Installed time-tag replay / 安装后直接复算

```sh
python -I -m os_photonics --python-example line_segments | python -I -m os_photonics.line_segments
```

The example contains both raw gate records. With python-flint it
returns opposite with signs [1,−1]. Without that dependency the
installed module and solve return missing_dependency. Use
`python -I -m os_photonics --python-guide line_segments` to read this
guide, including the assumption of shared power ratios.

安装示例带两段原始计数，数值环境返回两力异号，缺少 python-flint
时明确报告依赖缺失。该例的光子数和权重均为合成输入。

### Shutter drift with time tags / 分时门与暗率漂移

Run `python -I benchmarks/line_tagged_drift.py < segments.jsonl`
for the [combined comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234737613).
Each gate has a blank exposure ten times as long and a nominal
background of .022 times its photon scale. The absolute mean change
is bounded by .002 or .02 times that scale. At .2 rad optical
half-span, high counts and .002 drift, the internal model resolved
117/160 with known weights, 110/160 with first weight .9±.01 and
0/160 after pooling. With .02 drift all three were unresolved at that
span. All 3840 reported force and imaginary intervals covered their
synthetic targets.

The original printed Arb radii caused six readback disagreements,
including four tagged and one uncertain-weight decision lost to
outward formatting. That leaves 113 and 109 of the above 160 cases
from the original text alone. See the
[rounding investigation](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234757881).
The benchmark reports readback signs separately.

分时模型结合每门暗漂移和权重区间。原三位半径的文本读回有六处
符号与内存结果不一致，五处影响联合判定。单独保留读回记录。

### Verify formatted force intervals / 复核力区间文本

Run `python -I benchmarks/line_readback.py` on each of the three
streams from line_segments, line_gate_weights and line_tagged_drift.
This [audit](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234757881)
uses the study's original 10⁻²⁸ N floor and 224 bits. On the initial
outputs the respective zero-based changed rows were 1226, 771,
and 288, 289, 1074, 1878, 2619, 3774. All but 2619 changed a
two-sign decision into an unresolved readback. The first was in
the intentionally swapped timing control.

line_force and line_segments now check that the output string
encloses the original force and preserves its classification at the
working precision. If needed, format the midpoint to additional
decimal digits and add its exact representation error to the radius.
Round this radius upward. Keep a sign only if the final enclosing
text supports it. Read the result with the same precision. General
intervals elsewhere may still have outward-rounded display radii.

原先三组输出分别有 1、1、6 处符号读回差异。现复核力区间
文本对内存结果的包含性，必要时多保留半径数字并向上舍入，
计入中心值的十进制误差。仍不支持原判定时保留未决。

Replaying all 1920, 2560 and 3840 rows gave no remaining sign
disagreement. Compared to the old in-memory aggregate signs, one
weight-range result also changed because its input gate interval is
now tighter. Row 359 at .02 rad, high counts and unrestricted weights
was unresolved. Both second-profile gate upper endpoints are now
below −6.29×10⁻²⁷ N, so every convex mixture is negative. Keep the
old unresolved record for comparison.

三组复算读回分歧均为零。加权基准第 359 行原为未决，因输入门
区间少了额外的文本放宽，现两门第二材料上端都低于原负门槛。
保留旧记录，未降低力门槛。

### Shared time edges / 共用分段边界

As an alternative to weight_ranges in line_segments, supply
`"boundary_ranges_s":[[0,0],[".89",".91"],[1,1]]`. Give one more
range than gates. The first and last times are fixed. All ranges
are in seconds inside that window, as integers or rational strings.
Nominal weights specify the relative durations and must agree with
the ranges. Neighboring intervals share a boundary. Uncertain times
must be nondecreasing and may coincide. Assume the response within
each state remains fixed as its duration changes.

For fixed gate endpoint values c, the integral on a fixed window
is linear in the times t. Each interior time tⱼ has coefficient
cⱼ₋₁−cⱼ. At a vertex each block of equal times touches a range
endpoint, because a block free to move cannot be extreme. The
`os_photonics.line_timing.time_box` function scans these candidate
times in order and retains the best prefix sum for each final time.
Use directed Arb limits as exact rational coefficients.

Run `python -I benchmarks/line_timing.py < segments.jsonl` with
the updated time-tagged output. In the
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234848497)
two acquired states are reused in the sequence A,A,B,B. This
introduces no new photon observations. Nominal edges .45, .9, .95 s
in a one-second window have 10, 30 or 80 ms tolerances. For .2 rad
and high counts, shared edges resolve 121, 110 and 64 cases of 160.
Treating durations as separately bounded with sum one resolves
110, 64 and 64. At low counts none resolve. All 3840 force and
imaginary intervals cover. The repeated-state case also agrees with
the direct result using only the central edge.

时间窗两端固定，相邻门共享一个边界。允许边界不确定区间重叠，
实际时刻必须有序。例中 A、B 门的观测分别复用两次，未增加计数。
半跨度 .2 rad 高档、30 ms 时限下，共用边界判定 110/160，
独立时长盒为 64/160。此处状态响应不随门长变化。

### Moving gate endpoints / 首尾时刻不确定

Add `"nominal_window_s":[0,1]` to the time-edge frame to permit
uncertainty in the first and last timestamps. For example use
`"boundary_ranges_s":[["-.005",".005"],[".895",".905"],[".995","1.005"]]`.
The nominal times implied by the window and the weights must lie
inside the declared ranges. Normalize by **actual** duration for each
ordered sequence. Individual empty gates are permitted, a total
duration of zero is excluded.

Use `time_box(values, ranges_s, variable_window=True)` directly for
another response. A feasible point is a convex combination of vertices.
Its average is a convex combination of the positive-duration vertex
averages, reweighted by duration. A zero-duration vertex contributes
neither numerator nor denominator. For each possible start knot, track
the best integral ending at each knot before normalizing. This costs
cubic time in the gate count in the worst case.

Run `python -I benchmarks/line_window.py < segments.jsonl` for the
[window study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234898850).
In the preceding A,A,B,B example a common translation changes no
durations and resolves 128/160 high-count, .2 rad cases at all
three tolerances. Independent shifts at all five edges resolve
114, 68 and 64 for 10, 30 and 80 ms. The first-state fraction ranges
from .9−2δ to min(1,.9+2δ) for these tolerances δ in seconds on a
one-second nominal window. Direct endpoint checks agree for all cases.

给出名义时间窗后，实测首尾可各有区间，按每组实际时长归一。
各门可为空，总时长必须为正。所有时刻统一平移不改变观测权重，
允许各自移动时，本例 30 ms 高档大相位跨度仅判定 68/160。

### Timing-only sign witnesses / 仅时刻变化的反号检验

Run `python -I benchmarks/line_time_witness.py segments.jsonl < window.jsonl`
on the time-tagged output and the preceding line_window stream.
For this [timing control](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234948546)
the optical states are fixed at their generating phases and unit power
ratios. Only the target state durations change. The output lists
feasible timestamps at both extreme A fractions and checks each force
against the observed-data interval.

At 10, 30 and 80 ms, respectively, 422, 468 and 473 of 640 independent
timing cases were unresolved using the measured-count model with
synthetic inputs. None of the 1920 fixed-truth comparisons produced
an opposite sign or a force at the floor. Each force is affine in the
A fraction, so its sign is also fixed between those endpoints for the
generating states. This leaves the count-based cases unresolved.

固定两门合成真值，仅在时刻允许范围内改变目标持续时长。三个时限
共 1920 项的端点均没有反号，也没有落入力门槛。由于力对 A 时间
比例呈仿射关系，此固定真值下内部也无反号。计数模型原有 1363 项
未决保持不变。

### When timing alone can reverse a force / 时间误差导致反号的门槛

Run `python -I benchmarks/line_time_floor.py < segments.jsonl`.
This [extension](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234971098)
uses the 20 distinct generating states, removing repeated draws and
dose labels. For 0≤δ≤.45 s in the nominal one-second window the
first-state fraction lies between .9−2δ and min(1,.9+2δ), with δ
expressed in seconds. Its minimum uses the latest start, earliest
central switch and latest stop. For the maximum use the earliest
start and stop, moving the switch up to that stop if needed. The
outer two internal boundaries can be chosen in order throughout.
Each force is affine along either extreme until saturation.

For four of 40 material-state combinations the signed force reaches
the near side of the floor and later its far side as the fraction
decreases. The earliest loss of the initial sign occurs near
141.438302 ms. The opposite sign requires passing a second threshold
near 141.451396 ms. All four occur at .2 rad half-span. Explicit
timestamp witnesses give 0/20 reversing states at 100 ms and 4/20
at 200, 400 and 450 ms. These timing tolerances are synthetic
stress cases. The original count-based decisions are unchanged.

去除重复抽样和光子档位后，共 20 个真实合成状态、40 个材料组合。
其中四个材料组合会因目标时间误差反号。最早约 141.438302 ms
丢失原判定，约 141.451396 ms 后才能严格判反号。这里单独固定
光学真值，未改变计数区间的结论。

### Joint kernel uncertainty / 展宽比例与局部偏差联合变化

Run `python -I tests/line_kernel_box.py` and
`python -I benchmarks/line_kernel_box.py` for the
[registered sweep](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235023563).
Keep the two line_equal spectra and monitoring channels. In this
sensitivity study **replace** the prescribed q=.25 with an interval.
Use one q across all wavelengths and allow b(t) anywhere between
−.051 and −.049. The target coordinate is (1−q)t+qU with conditional
density (1+3b(t)sign(t)U)/2 on −1≤U≤1.

With the working precision set by the caller, pass one prepared
line_monitor model, rational support points and decimal bias limits
to `os_photonics.line_kernel_box.curves`. Substitution in the optical
Chebyshev polynomial gives a polynomial in q. For degree d, integrate
the additional linear density factor using at least (d+2)/2 Gauss
nodes rounded up. For each q interval, `envelope` converts the resulting
curves to Bernstein form. Each ordinate is affine in the local bias,
so take the hull of its two endpoint values per atom and add the
signed masses times those hulls. The Bernstein basis is nonnegative
and sums to one. Enclose the result by the hull of these summed
ordinates plus the optical remainder times total absolute mass.
Different ordinates can select different b values, introducing slack.
Use a single signed measure for the paired difference at shared
settings. Subtracting the separate force intervals instead permits
independent variations of both q and b.

将目标展宽比例改为全谱共用区间，局部偏差仍可随波长任意变化。
对每个波长的目标力多项式关于展宽比例取 Bernstein 控制点，
先按共同阶次加权，再对阶次取包络。光学余项按绝对权重求和。
这是单独的灵敏度研究，原固定标定示例不作修改。

On the first material the interval test preserves opposite signs
for q=.25±.0001. At ±.001 both are unresolved even though all
tested constant-bias corners still give opposite signs. At ±.01
there are both-positive and both-negative corner examples. The
shared difference stays positive through ±.05. The second material
stays negative throughout. All 60 direct paired evaluations,
including repeated q values, fit the corresponding enclosures.

第一材料在展宽比例半径 .0001 下仍严格反号，.001 时两谱均未决，
.01 时已有同正和同负的端点例。共用偏差下的力差到 .05 仍为正。
第二材料均负。60 组对照含重复端点。

### Radius for robust reversal / 稳健反号的展宽比例半径

Run `python -I benchmarks/line_kernel_critical.py` for the
[registered radius check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235056816)
on the first material. Compare b constant across wavelength with
a different admissible b at each atom. In both cases the same law
applies to both spectra. The sufficient lower radius uses the
envelope test above. For constant bias it suffices to check both
endpoint laws because the force is affine in b.

For an upper radius, try both q endpoints. In the local model the
difference of bias-endpoint polynomials nominates the minimizing
and maximizing choices independently per atom. Reintegrate both
spectra with each nominated law by the original direct quadrature.
An upper witness needs the initially negative force strictly above
−10⁻²⁸ N or the initially positive force strictly below +10⁻²⁸ N.
This includes entry into the unresolved zone. The same field
separately indicates whether both are strictly on the same side.
Only a successful envelope and a verified counterexample bracket
the transition. A failed nomination alone excludes nothing.

After 24 bisections per search the constant-bias radius is bracketed
by .0042300415 and .0042300445. The wavelength-dependent radius is
between .0009828519 and .0009828556. At q=.249 choose b=−.051
on negative t and −.049 on positive t. The first force is about
−3.93×10⁻²⁹ N, inside the unresolved zone, while the second stays
positive. Thus the .001 local-bias case in the preceding study
has an explicit failure of robust reversal.

固定两谱共用偏差。全谱常量偏差时，能保证严格反号的 q 半径
约为 .00423004，逐波长偏差时降至 .00098285。q=.249 已有第一
材料首谱落入力门槛内的见证。失去严格反号不等于已证同号。

### Smoothness across wavelength / 跨波长的偏差变化率

Run `python -I benchmarks/line_bias_vertices.py` for the
[slope study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235104393).
Use `os_photonics.line_kernel_box.bias_vertices(points, bias_range, slope)`
on a **small** distinct rational support in normalized wavelength t.
It returns tuples in increasing support order. The local b values
obey |b(t)−b(s)|≤L|t−s|. Piecewise linear interpolation suffices for
extension to the full interval, holding the end values constant.
Only b is constrained. The conditional density still uses sign(t).

At a vertex, adjacent tight slope constraints link knots into blocks.
Each block must touch a bias limit because an unanchored block can
move. Enumerate the signed tight increments and translate each block
to a lower or upper limit. Keep compatible adjacent blocks and remove
duplicate rational vectors. The enumeration can grow exponentially.
For each shared q interval take the hull of the force's Bernstein
ordinates over all vertices. For the worst endpoint suggestions,
evaluate both spectra again by direct quadrature at each bias limit
and interpolate each atom using its candidate bias. The same law
applies to both spectra.

按归一波长约束偏差函数的变化率。每段相邻饱和约束形成一块，
顶点的每块至少接触一次偏差上下限。六支点枚举只适用于小问题。
此处只限制偏差 b 的平滑度，目标条件密度中的符号跳变仍保留。

At L=0 and .001 the first material keeps opposite signs for both
q radii .001 and .002. At L=.01, .1 and 1 the smaller radius permits
a force inside the floor. For the larger radius the same three slopes
admit both-positive and both-negative witnesses. The respective
vertex counts for the five slopes are 2, 240, 192, 144 and 64.

第一材料在 L=0、.001 时，两个展宽半径均保持严格反号。
其余三个斜率上限下，小半径有落入门槛的见证，大半径已有
双正和双负的见证。

### Replay an alternative kernel / 复算另一组展宽参数

After installation, start with the same two-spectra acquisition.
Add kernel_challenge inside alternatives and use the normal line_report
JSON CLI or Python function. The following input comes from a checkout.

```python
import json
from pathlib import Path
from os_photonics.line_report import solve
case = json.loads(Path("examples/line_equal.json").read_text())
case["alternatives"]["kernel_challenge"] = {
    "mixing_range": [".249", ".251"],
    "bias_range": ["-.051", "-.049"]
}
report = solve(**case)["alternatives"]
print(report["reversed_profiles"])
print(report["kernel_challenge"]["profiles"])
```

The [separate sensitivity result](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235154310)
requires two compatible spectra and a shared calibration. Read status
before using profiles. A bounded calculation can give an unresolved
sign. For each profile, inspect the two forces and second minus first
under shared and independent kernel parameters. The shared case allows
b to vary arbitrarily with wavelength and uses one q across wavelengths.
It does not enforce a slope limit. The new ranges replace the target
kernel assumptions **only** inside this field. The nominal fit, sign
diagnostic and likelihood remain unchanged. In this example the
nominal reversal on profile zero persists as a recorded witness but
the challenge cannot guarantee opposite signs. Profile one stays
negative on both spectra.

可选字段独立改变目标展宽假设，不重拟合监测器，也不改写原反号
见证及其似然。先检查 kernel_challenge 的状态，再读取各材料的
符号与第二谱减第一谱的力差。共用参数允许偏差逐波长变化，未
施加斜率限制。示例第一材料未决，第二材料两谱同负。

### Import time-tagged gate counts / 导入分时计数

Read a local UTF-8 CSV with a separate, count-free calibration template.
The [synthetic interchange check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235200285)
uses rows in reverse order. Run after installation from the checkout.

```python
import json
from pathlib import Path
from os_photonics.line_gate_csv import read_gates
from os_photonics.line_segments import solve
record = read_gates("examples/line_gate.csv",
    template=json.loads(Path("examples/line_gate_template.json").read_text()),
    gate_ids=["early", "late"], instrument="synthetic balanced receiver")
print(record["sha256"], solve(**record["request"])["status"])
```

Use the unique columns source, kind, gate_id, wavelength_nm, channel,
c1, c2, c3, c4. Source and kind must match the frame. Gate IDs are
listed in the order of the phase calibrations and weights. Vacuum
wavelengths in nm match setup.lines by decimal value. Each required
gate, wavelength and channel combination occurs once. Counts are
unsigned decimal integers up to 10¹⁵, at most 16 digits. The solver
checks model-specific limits separately.

* For signal and pilot enter 0+, 0−, 90+, 90− in that order.
  With phase backgrounds include signal_dark and pilot_dark rows
  with the same arm order.
* With empty gate_id supply the common power monitor as power, forward
  then counter, leaving c3 and c4 empty. Add power_dark unless
  zero_dark=true. Separate power reference acquisitions are unsupported.

Save the raw file and the returned record together. It contains the
raw byte digest, instrument label, gate order, source-line assignments
and reconstructed request. The reader does not infer gate alignment,
phase calibration, timing or dark stability. It cannot detect a wrong
assignment of otherwise valid gate labels.

按校准模板中的门序传入 gate_ids，波长为真空纳米值。信号与导频
按 0+、0−、90+、90− 填四臂，共用功率按正向、反向填前两臂。
原始计数不得混入模板。保留原文件和带散列、行号与门序的结果。
标签填写本身错误仍可能通过格式检查。此例是合成计数。

### Spectral bias support / 光谱偏差支持函数

For sorted distinct normalized incident wavelengths, maximize a linear
functional of the bias using rational inputs. The returned tuple gives
the optimum and one attaining profile in the same order.

```python
from os_photonics.line_support import maximize_bias
value, profile = maximize_bias([-1, 0, 1], [1, -2, 1], ["-.051", "-.049"], ".001")
```

The slope bound applies per unit normalized wavelength, before any signed
broadening factor. Linear interpolation extends the witness to the whole
band with constant end extensions. Run `python -I tests/line_support.py`
after installation. [Synthetic checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235399763)
matched 2916 small vertex optima and four 257-point analytic bounds exactly.
Arithmetic cost is quadratic in the number of samples, ignoring bit growth.

按严格递增的归一波长传入系数、偏差范围和单位归一波长上的斜率上限。
函数返回精确最大值和一组可行偏差。逐段线性插值并在两端常值延拓即可
覆盖全波段。合成小谱与原枚举 2916 项、长谱与解析界 4 项完全一致。

### Joint slope and center width / 有限斜率与中心过渡

In `line_kernel_box`, build `table = slope_table(model, points, mixing_range)`
once per prepared material and mixing interval. Pass
`slope_envelope(table, weights, model["remainder_N"], bias_range=box, slope=L, half_width=g)`
with rational signed masses keyed by normalized wavelength. Use a fixed
Arb precision throughout. For g > 0 the kernel replaces sign(t) by
clip(t/g, −1, 1). At each Bernstein control the slope recursion bounds
the midpoint objective, adding the bias-scaled coefficient radii
and the total absolute mass times the uniform tail.

```sh
python -I benchmarks/line_bias_vertices.py >vertices.jsonl
python -I benchmarks/line_slope.py <vertices.jsonl
python -I benchmarks/line_clusters.py >clusters.json
python -I benchmarks/line_smoothed.py <clusters.json >smoothed.json
python -I benchmarks/line_slope.py clusters.json <smoothed.json
```

[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235429013)
at 224 bits matched signs and overlapped force bounds for all 20
vertex comparisons and 18 cluster comparisons. For line_equal at
g = 0 and .001 separately, material one retained opposite signs in
4/10 boxes, with six unresolved. At .002 and .01 both spectra were
strictly positive in every box. Material two remained negative.
This sensitivity test assumes the kernel and leaves monitor counts unchanged.

归一宽度 g 控制中心线性过渡，斜率仍约束乘过渡因子之前的偏差。
逐控制量优化精确中点并计入系数半径和原尾界。合成对照 38 项均
符号相同、区间重叠。原谱对首材料在 g 为 0 和 .001 时各 4 组
稳健反号、6 组未决，在 .002 和 .01 时各 10 组同正。第二材料
始终同负。此处只改变目标核，不改变监视计数或替代真实标定。

### Counter power within the window / 窗内反向功率变化

For a calibrated full-window mean counter/forward ratio P per line,
assume instantaneous ratio P X with E[X] = 1 and |X−1| ≤ d ≤ 1.
Use constant forward irradiance and an independent unit phase monitor.
Power, phase and force must use the same integration weights. Phase
motion declarations inside a phase record refer to that monitor.
In `examples/line_segments.json`, the following would replace the
constant ratio assumption by an externally supplied bound.

```python
from os_photonics.line_force import prepare
from os_photonics.line_power_motion import analyze
result = analyze(basis=prepare(**case["setup"]),
    frame=dict(case["frame"], constant_power_ratio=False),
    relative_limit=".01", independent_phase_monitor=True, matched_power_weights=True)
```

The traveling term uses 1−P. For interference, the chord of sqrt
and concavity bound E[√X] between (√(1−d)+√(1+d))/2 and one.
Cauchy bounds the covariance with the phase sine using E[X]=1
and E[sin²]≤1. This permits arbitrary within-window correlation.

[Registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235460825)
uses `python -I benchmarks/line_power_motion.py <segments.jsonl`
after line_motion and line_segments. All 1280 cases per d covered both
forces. Strict decisions for d=.001, .01, .1 were 464, 434 and 140.
The incorrectly locked control also covered all, deciding 464 each.
No wrong decisions appeared. These frames do not establish constant power.

仅当正向辐照度恒定、独立相位监视器与整窗功率及力采用相同权重时，
可对各线输入反向功率相对均值的最大变化 d。用平方根弦界与协方差
约束保留门内相关性。三档各 1280 组全覆盖，严格判定 464、434、140，
其余未决。锁死恒比对照也全部覆盖，每档判定 464，无误判。
不能据此认定实际功率稳定。示例上限仅为假设。

Set `sharp=True` in `analyze` to use the sharp bound given only
the mean sine and normalized power constraints. Given X, randomize
the sine to ±1 with its conditional mean unchanged. To maximize
interference, transfer as much power as possible to +1, using a
constant there and a mixture of extreme powers on −1. The opposite
endpoint follows by negation. Other gate information may exclude
these extremizers.

[Check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235521466)
with `python -I tests/line_power_sharp.py` (264 attained endpoints)
and `python -I benchmarks/line_power_motion.py --sharp <segments.jsonl`.
At d=.001,.01,.1,.5,1 this gave 464,464,414,64,0 strict decisions
per 1280 synthetic cases, all covered. The covariance bound decided
464,434,140,0,0. At d=1 the constant-power shortcut missed 608 force
pairs and gave 254 incorrect sign decisions. A zero counter field
still requires a separate phase reference in this test.

可设 `sharp=True` 求仅给定正弦均值与功率约束时的紧界。
将正弦按条件均值拆成正负 1，正支尽量多分功率并保持恒定，负支
仅取两端。其他门内信息可能排除这些极值。五档 6400 组全部覆盖，
严格判定依次为 464、464、414、64、0。最大变化 d=1 时锁死恒比
漏 608 组且误判 254 组。即使反向场为零也假设有独立相位参考。

### Two gate timestamps / 两门时间戳

Use independent calibration anchors (clock reading u, earliest t,
latest t) and a common t = rate × u + offset in seconds. Pass both
timestamps **in raw phase record order**, with the physical centers
and force weights **in chronological order**. Each timestamp must
travel with the entire phase record, including pilot calibration.
For the same constant-power case as above, after `line_segments.solve`
and with the same working precision, an illustrative call is

```python
from os_photonics.line_tag_clock import combine
result = combine(records=segmented["gates"], weights=[9, 1], floor_N="1e-28",
    calibration=dict(timestamps_s=[".45", ".95"], centers_s=[".45", ".95"],
        tolerance_s=".001", anchors=[[0, "-.001", ".001"], [1, ".999", "1.001"]],
        slope_range=[".9", "1.1"]))
```

Keep the original frame and the calibration. Each returned assignment
includes a feasible rate and offset. No assignment gives incompatible.
Two assignments leave labels ambiguous even if both give the same force
signs. The tolerance covers timestamp errors after conversion. This
model assumes known centers and weights, and cannot detect swaps of
counts without their associated timestamp.

Run `python -I benchmarks/line_tag_clock.py <segments.jsonl`.
The [synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235548013)
and [ambiguity check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235562605)
covered all 1280 cases in each of six configurations. Four gave unique
labels and 464 strict decisions each. At .5 s tolerance both orders
fit, with 320 strict force decisions. Trusting row order missed 160
pairs and gave 64 incorrect decisions per configuration.

以独立锚点校准两钟之间的共同仿射关系，原始时间戳必须随整条相位
与导频记录移动，门中心和权重则按真实先后排列。两种分配都相容时
保留歧义，即使力符号相同也不能据此确定标签。合成六档各 1280 项
均覆盖，四档唯一匹配各判定 464，另两档标签有歧义各判定 320。
直接相信输入顺序每档漏 160、误判 64。时间戳与计数脱配仍待查。

### Joint raw replay / 联合原始计数回放

For two gates with fixed centers and weights, retain the entire raw
`setup` and `frame` from line_segments. Supply the affine calibration
above and the variable-power declarations as shown in
`tests/line_tagged_power.py`. After installation, one JSON object is
accepted on stdin by `python -I -m os_photonics.line_tagged_power`.
The equivalent API is `line_tagged_power.solve(**request)`.
It applies the sharp two-moment bound separately to each feasible
record order before enclosing forces across orders. The clock
constraints are deterministic. The count risk applies to the true
order and does not certify the timing bounds or the power limit.
Keep the input with the result.

```sh
python -I benchmarks/line_power_motion.py --sharp <segments.jsonl >power.jsonl
python -I benchmarks/line_tagged_power.py power.jsonl <segments.jsonl
```

[Joint study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235593752)
covered 15360/15360 synthetic cases with zero wrong signs. At d=.01,
.1,1 the unique order decided 928,828,0 cases per 2560, and uncertain
order decided 640,568,0. Each direction and its swapped copy reuse
the same monitor draws.

两门固定权重时，可按上述命令联合处理原始计数、功率变化和标签。
每种可行顺序单独求力后再取并包。计数风险不覆盖外部校准假设。
合成 15360 项全部覆盖，无误判。三档各 2560 项中唯一顺序判定
928、828、0，顺序有歧义时判定 640、568、0。换序和反向共用原计数。

### Unknown center width / 未知中心半宽

In `examples/line_equal.json` add the following object as
`alternatives.kernel_challenge`. Pass the resulting JSON to
`python -I -m os_photonics.line_report`.

```json
{"bias_range":["-.051","-.049"],"mixing_range":[".249",".251"],
 "slope":".001","width_range":[".001",".002"]}
```

Supply both optional fields together as exact strings or integers.
The same half-width g, mixing and bounded slope profile apply to both
spectra in the shared force difference. For fixed calibration the
force between adjacent positive |t| knots is affine in 1/g and is
constant below the first knot. Thus checking both endpoints and
every interior knot suffices, including g = 0.

After saving line_slope output to slope.jsonl, run
`python -I benchmarks/line_width.py <slope.jsonl`.
[Registered synthetic checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235616991)
matched all eight fixed-width profiles and enclosed direct interior
samples including the shared difference. On [0,.001], [.001,.002],
[.002,.01], [0,.25], the first material gave (−,+), (?,+), (+,+),
(?,+). The second gave (−,−) throughout. The shared difference was
strictly positive on the first three intervals, unresolved on the last.

在原请求的附加核对照中同时指定斜率和宽度区间，原始标定不变。
逐段对半宽倒数为仿射函数，检查端点与内部节点即可。八组定宽
对照一致，直接计算的内部样本均在界内。首材料四档依次为反号、
首谱未决、同正、首谱未决。第二材料均同负。最大宽度范围的
共享力差未决。

### Force ordering reversal / 力差逆序

Run `python -I benchmarks/line_order_witness.py --refine`.
For the same spectra, mixing and bias bounds, both materials have
F₂−F₁ > 10⁻²⁸ N through g=.1. At .2 the [direct witnesses](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235674557)
at q=.249,.25,.251 each give F₂−F₁ < −10⁻²⁸ N. Per-atom response
is recomputed with the original quadrature, using affine extrapolation
from bias zero and .25 with the full error balls. The reported samples
minimize a midpoint objective at fixed q. They need not minimize
the complete uncertain model.

The coarse chord and witness crossings put the first loss of the
10⁻²⁸ N margin between .1172 and .1184 and first loss of strict
ordering between .1408 and .1420 for either material. The interval
[.1,.2] contains no support knot, so positivity at both ends of a
subinterval implies positivity throughout for every common law.

[Refinement](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235694488)
checks a full-domain lower bound on the left and a feasible witness
on the right. All four brackets are narrower than 2×10⁻⁶. The final
margin bracket for material two stopped at an unresolved midpoint.
These widths concern a force difference, independent of individual
force sign decisions.

| Material / 材料 | Loss of 10⁻²⁸ N margin / 失余量 | First zero / 首次过零 |
| --- | --- | --- |
| 1 | [.11758346,.11758385] | [.14194068,.14194108] |
| 2 | [.11757507,.11757584] | [.14190063,.14190102] |

同一标定下两谱之力差，在半宽 .1 以内均超过原门槛，在 .2 有
小于负门槛的直接见证。以全域下界和可行路径二分，第二材料的
余量区间遇到中点未决，保留当时两端。上表针对力差，个体力符号
仍按原结果。直接法逐原子用原求积并计入偏差仿射外推的误差球。

### Common phase shift / 共同相位偏移

Use `line_band.averages` with `polynomial=True, quadrature=True`.
Besides the nominal Chebyshev coefficients, `quadrature_N` supplies
the coefficients for an additional π/2 offset with the same uniform
remainder. The two responses give A cos(Δ) + B sin(Δ). After bounding
A and B separately, `line_common_phase.phase_interval(A, B, radius_rad)`
encloses any common |Δ| ≤ radius < π/2 using endpoint and interior
extrema. Independent A and B intervals can overestimate uncertainty.

Run `python -I benchmarks/line_common_phase.py <slope.jsonl`.
[Registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235701948)
matched the four zero-radius controls and enclosed the separately
computed .01 rad samples. At g=0, material one kept opposite signs
at .0001 rad, lost the first decision at .001 and both at .01.
At g=.002 both signs stayed positive through .01 but became unresolved
at .1. Material two stayed negative. The shared force difference
was positive in all 20 boxes.

两套相差 π/2 的系数复用同一组波长节点。共同相位误差在全波段
相同，不能直接用于逐波长漂移。首材料 g=0 时 .0001 弧度仍反号，
.001 时首谱未决，.01 时两谱未决。g=.002 时 .01 仍同正，.1
两谱未决。第二材料全同负，20 组共享力差均为正。

For g=0 and the first material, run
`python -I benchmarks/line_phase_floor.py`.
[Signed phase study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235763901)
bounds the phase derivative over ±.01 rad. Its strict sign locates the
adverse endpoint. Combine both quadratures before bounding q and b.
The lower radius keeps the signed force above its target for all laws.
At the upper radius an explicit path falls below the target, checked
by direct atomic quadrature on both spectra.

| Spectrum / 谱 | Adverse shift / 不利偏移 | Loss of original sign / 失原判据 (rad) | Strict opposite / 严格反号 (rad) |
| --- | --- | --- | --- |
| 1 | − | [.000982866,.000982876] | [.001017875,.001017886] |
| 2 | + | [.001175556,.001175566] | [.001210670,.001210709] |

The first reversal witness at q=.249 makes both positive. The second
at q=.251 makes both negative. The last bracket retained an unresolved
midpoint. The targets are +10⁻²⁸ and −10⁻²⁸ N after multiplying by the
nominal sign. These are separate adverse laws.

第一材料 g=0，在 ±.01 弧度内用导数定号找到最不利相位端点。
原符号乘力后分别跨越正负门槛，左端是全域保证，右端有两谱
共同可行偏差见证。首谱 q=.249 的反号见证令两谱同正，第二谱
q=.251 令两谱同负。两见证使用不同标定，末格保留未决中点。

In `alternatives.kernel_challenge`, add `"phase_radius_rad":".001"`
alongside slope and width_range to ask the installed line_report
for a common phase shift. The nominal fit and alternative candidates
are unchanged. The report uses separate quadrature enclosures and
can be wider than the signed endpoint study. Run
`python -I benchmarks/line_phase_report.py <phase.jsonl` with the
line_common_phase output. [Six synthetic calls](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235781976)
preserved the nominal comparison. On g∈[0,.002] the first material
gave (?,+) at .001 rad and (?,?) at .01 rad. Material two stayed (−,−).

在已有斜率和宽度的附加核对照中加入共同相位半宽即可。六次
合成请求均保留原标定和原候选。宽度 0 至 .002 时首材料在
.001 弧度首谱未决，.01 弧度两谱未决。第二材料仍同负。

### Independent dose schedule / 独立曝光表

For synchronous, balanced unit monitors with equal dark means per
opposed pair, `line_gate_dose.analyze(basis=basis, frame=frame,
label_alpha=.001, independent_schedule=True)` permits either the
signal or pilot count matrices to be exchanged between two gates.
Keep all other fields in physical order, including the externally
known integer photons and pilot_photons. Only use this if each record
covers all wavelengths and channels for its detector.

Each four-arm sum of Poisson means is at least four times the exposure.
One-sided simultaneous upper bounds can thus reject an assignment
even without a dark-rate upper bound. Split the label risk between
signal and pilot and use the remaining risk for force replay. The
union bound requires the true order to survive and its own force
interval to cover. No independence between these two checks is needed.
A missing or falsely synchronized exposure table voids this inference.

Run `python -I benchmarks/line_gate_dose.py <segments.jsonl`.
[Registered synthetic checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235819041)
at total risk .005 retained a unique correct assignment and covered
both forces in all 2560 cases. 924 were strict, 1636 unresolved.
Zero lower exposure constraints retained all four permutations.

两门信号与导频计数矩阵可分别换序，曝光表与物理门次序仍须由
独立校准给定。利用四臂期望之和的下界分配标签风险，剩余风险
用于力计算。合成 2560 组均唯一正确且全覆盖，924 严格、1636
未决。曝光下限取零时四种分配均保留。表本身错位时保证失效。

### Equal-dose counterexample / 等剂量反例

Run `python -I benchmarks/line_label_pair.py`.
In this [synthetic variant](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235857791)
both gates receive 5×10⁹ signal and 5×10⁹ pilot photons per line,
dark mean five per arm, with no trustworthy timestamps or order.
The physical force weights are still .9 and .1. Reverse both the
physical phase sequence and its record order. Each stored row then
has exactly the same rational phase offsets, photon levels and
dark means. The power monitor can be identical too. Independent
Poisson counts therefore have the same joint law.

At .02 rad half-span all 20 material cases kept their sign. At .2,
four changed sign and 16 kept it, none unresolved. With identical
observations the two error probabilities of any forced sign decision
sum to one for each strict reversal. Worst-side error is at least
one half. Abstention remains available. The independent unequal
schedule above does not satisfy this counterexample's assumptions.

两门等剂量且无可信时间戳时，同时反转物理相位次序和存档次序，
原始记录的相位、光子数与暗底参数逐项完全相同，真实力仍按 .9
和 .1 加权。.02 弧度 20 项同号，.2 弧度 4 项反号、16 项同号。
对每一反号对，强制二选一的最坏侧错误至少一半，允许保留未决。
此前独立不等曝光表的结论仍保留。

### Dose separation / 曝光差异

Run `python -I benchmarks/line_label_risk.py` for the four equal-dose
reversals above with a known physical dose tag ±d ppm and 16 arms per
gate. Only the two whole-record permutations compete. For independent
Poisson observations without dark counts, affinity is exp(−(√a−√b)²)
where a,b are the two total light means. Adding identical independent
dark counts cannot improve the optimal decision. Use the affinity to
bound total variation and hence worst-side error from below. For an
upper bound compare raw totals using the Chernoff exponent with dark
counts included.

[Coarse bounds](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235881928)
at .001 risk exclude d below 5.87497 ppm and suffice above 9.29232 ppm.
At .005 these limits are 4.94786 and 8.13813. Absolute calibration error
±2 ppm of nominal photons adds two ppm to each. At d≤2 the allowed
doses then overlap and minimax error equals .5. These limits concern
the label game alone, with no guarantee for unknown optical parameters.

按两门各 16 臂、整条换序、独立泊松和已知暗底计算标签判别风险。
.001 风险下 5.87497 ppm 以下排除、9.29232 ppm 以上充分，中间未决。
每门相对标称剂量的独立绝对误差为 ±2 ppm 时两界各加 2 ppm，
d≤2 可完全同分布。不能据此认定未知光学力的符号。

### Tight order bounds / 排序风险细界

Add `--tight` to line_label_risk. In the ideal no-dark experiment
the likelihood ratio depends only on the two totals, since each
stored arm has the same shape under both orders. Sorting with random
tie breaking attains equal errors and is Bayes optimal at equal prior.
This gives the lower bound after dark addition. Sorting the actual
noisy totals gives an upper bound. Both use the closest admissible
doses, since raising the high Poisson mean or lowering the low mean
can only help sorting.

For high and low means a,b, put m=√(ab), t=log(a/b)/2, D=(√a−√b)².
Exponential tilting to two independent means m gives error
exp(−D) E[exp(−t|X−Y|)]/2. The Fourier series of exp(−t|k|) turns
the expectation into the average on [0,π] of

```text
exp(−m z) 2 sinh(t)/(4 sinh²(t/2)+z),    z = 2(1−cos x).
```

Through h=min(3,8/√m), bound z between c x² and x² with c=1−h²/12.
Extending the x² integral to infinity gives cosh(t/2) erfc(√D)/2
including the prefactor, by integrating the Gaussian against the
rational kernel. Substitution scales the other bound by 1/√c.
Subtract the extended tail on the lower side and add the actual
tail on the upper side, each using the remaining kernel mass bound.

[Registered refinement](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235906503)
enclosed three independent finite sums. At .001 risk the ideal
lower and noisy upper crossings both lie in [7.72558069,7.72558094]
ppm. At .005 the bracket is [6.43957304,6.43957329] ppm. Add two
ppm for the ±2 ppm case. The original coarse comparison is unchanged.

无暗底时总数是判别这两种顺序的充分统计量，平局随机排序得到
最优最坏侧错误。加暗后以实际总数排序给上界，原最优值给下界。
两泊松均值倾斜到几何平均数后，以余弦二次界包围积分并计入尾项，
三组独立有限和均被包含。.001 风险临界约 7.725581 ppm，.005
约 6.439573 ppm。校准误差 ±2 ppm 时两者各加 2 ppm。粗界保留。

### Raw count ordering / 原始计数排序

For exact integer physical doses, high first and equal across signal
and pilot, use `line_gate_dose.sorted_replay(basis=basis, frame=frame,
dark=5, label_alpha=.001, independent_arms=True, whole_records=True,
independent_schedule=True)`. Keep the calibrated exposures in physical
order. Supply both count matrices in raw record order. Use only known
equal dark means and independent Poisson arms. If the guaranteed order
error is too large, or totals tie, retain both orders. Otherwise assign
the larger total to the higher exposure. Reserve the remaining risk for
the force comparison. Tag selection depends on external calibration.

Run `python -I benchmarks/line_dose_sort.py <segments.jsonl`.
[The synthetic replay](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235936989)
covered all forces at 6,8,32 ppm, deciding 316,462,462 per 1280.
At 8 ppm it dropped the true order twice, both copies of one of 640
draws. Neither produced an incorrect force decision. Known order
decided 462 each. Trusting raw order gave 64,64,52 wrong decisions.
The two copies are dependent and this finite run does not validate
the theoretical error probability.

独立标定且物理曝光量精确时，按风险决定是否采用总数排序。
整条记录的信号与导频必须共同移动。三档各 1280 组全覆盖，
严格判定 316、462、462。8 ppm 错排两次，来自同一原始计数的
两个副本，此处力符号未误判。直接相信存档顺序误判 64、64、52。

### Selective ordering / 选择性排序

For the same exact, independent and equal-dark model, set
`selective=True` in `sorted_replay`. If the fixed-dose risk test
fails, the observed absolute gap k can sometimes resolve the order.
For two Poisson totals with means a>b, conditional on the absolute
gap, the ratio of incorrect to correct ordering probabilities is
(b/a)^k. Assign one order only when this ratio is strictly below
label_alpha/(1−label_alpha). Otherwise retain both. The conditional
statement is about label risk for this fallback. Force coverage still
uses an unconditional union bound.

Run `python -I benchmarks/line_selective.py segments.jsonl`.
[At 6 ppm](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235988418)
1072 of 1280 orders were selected and strict decisions rose from 316
to 436. At 1,2,4 ppm the selections were 0,0,350 with 316,316,364
decisions respectively. At 8 and 32 ppm results stayed unchanged,
including the two wrong orders at 8. All force pairs were covered.

若固定剂量差不足，按观测总数差的绝对值有条件筛序。6 ppm 时
1280 项选定 1072 项，严格判定从 316 到 436。六档力全覆盖，
8 ppm 两次错序仍保留。仅标签的补充筛选有条件风险保证。

### More than two gate labels / 多门排序

With known positive independent Poisson means μ in physical order and
counts n in record order, use
`line_label_set.conditional_labels(means, totals, ".001")`. Condition
on the unordered count multiset. A permutation p of record indices
has weight proportional to ∏ μᵢ raised to n[pᵢ]. Equal counts stay
together. The reported normalizer divides the sum by the largest term.
Two subset recursions give the assignment marginals in O(k 2ᵏ) work
for k gates. Reject only edges with marginal below risk/k², bounding
the chance of any incorrect exclusion by a union bound.

Pass the returned `possible` to `assignment_range(values, weights, possible)`
with Arb response intervals in record order and nonnegative physical
weights. Each record carries the same response interval whichever gate
it belongs to. This assumption requires separate verification when
response inference itself uses exposure settings. Both functions have
a configurable state budget, default 65536. Use adequate working precision.

[Exact checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236014084)
in `tests/line_label_set.py` compare small permutations and a ten-gate
sum check. [Four-gate study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236056384)
in `benchmarks/line_four_labels.py` assumes known individual forces
to isolate label uncertainty. At 0,4,8,16,32 ppm, each 320 trials
retained the true permutation and overlapped the truth. Strict decisions
were 256,256,295,320,320. Direct permutation extrema agreed within
10⁻³² N. Trusting record order gave 52,55,59,57,51 wrong signs.

条件于无序总数，用子集递推算各物理门与存储记录的匹配概率，
按并集界排除小概率边，同计数记录共同保留。逐门响应区间必须
不依赖门序。四门合成例隔离标签误差，已知各门真力。1600 项
真序保留且力区间重叠，五档严格判定 256、256、295、320、320。
直接认定存档次序各错 52、55、59、57、51。尚未计入力反演误差。

### Multi-gate count replay / 多门计数回放

Use `line_gate_set.analyze(basis=basis, frame=frame, label_alpha=.001,
dark=5, independent_schedule=True, whole_records=True, independent_arms=True)`
for a fixed weighted window with constant power ratio. Each physical
gate may have its own exact calibrated integer dose for signal and pilot.
Keep the exposures, phase calibrations and weights in chronological order.
The raw matrices move together in record order. Assume independent
balanced Poisson measurements and one known dark mean in every arm.

The method recomputes each allowed gate-record force and then bounds
complete matchings with `line_label_set.edge_range`. Missing forces
on any allowed edge return unresolved. Only the true permutation and
its gate estimates need to survive the split risk budget.

Run `python -I benchmarks/line_gate_set.py <segments.jsonl`.
[Four-gate comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236091654)
covered all 320 forces with no wrong decisions. At 0,8,16,32 ppm,
unique assignments were 0,2,80,80 per 80 and strict force decisions
20,22,26,26. Known order decided 26 each. Using raw order produced
2,1,3,0 wrong decisions and 0,0,3,64 missing force pairs.

按实际物理门序给出剂量、相位标定和权重，原始信号与导频计数
共同移动。每条可行边按对应物理标定重算，再对完整匹配取界。
四档各 80 项全覆盖，严格判定 20、22、26、26。直接使用记录次序
误判 2、1、3、0，另有 0、0、3、64 项无法给出力区间。

### Uncertain count means / 计数均值不确定性

In `conditional_labels`, set `relative_ppm` to apply an independent
symmetric relative error to each nominal total mean. Subtract the
midrange count rounded down from each exponent. The unknown row
factors cancel in marginal ratios. Bound the remaining positive
weights at their endpoints and run the subset sums twice. The
returned normalizer now uses nominal sorted scaling and the extra
row scaling. These intervals can be loose.

Run `python -I benchmarks/line_four_labels.py >four.jsonl` and then
`python -I benchmarks/line_mean_range.py <four.jsonl`.
[Uncertain means](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236130274)
retained all 1600 true orders and overlapped known force pairs at
each of 0,2,10 ppm uncertainty. Unique assignments fell from 663 to
519 to zero. Strict decisions were 1447,1402,1280 respectively.
The same counts are reused. Only label sensitivity is tested.

按标称总均值的相对误差独立取区间，消去公共行因子后分别计算
正权上下界。三档复用同一组计数，每档 1600 项均保留真序，
力区间均重叠。唯一匹配为 663、519、0。只检验已知门力时的
标签敏感性，不能保证未知剂量下的相位反演。

### Conditional gate pairs / 条件成对判别

For small schedules call `line_label_set.pair_orders(means, totals,
risk, relative_ppm=error)`. It enumerates all orders up to a configurable
factorial budget. For each physical pair condition on the other gates
and its unordered counts. Use the smallest calibrated high/low mean
ratio and reject an inversion only when its relative probability
implies error below risk divided by the number of pairs. Overlapping
mean ranges impose no restriction. Return complete permutations in
physical order without combining risks with the subset method.

Run `python -I benchmarks/line_mean_range.py --pairs <four.jsonl`.
[Separate comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236165726)
retained all true orders and overlapped the known forces. At 0,2,10 ppm
uncertainty, 685,642,609 of 1600 assignments were unique and 1455,1434,
1405 force pairs were strict. Three- and four-gate rational checks in
`tests/line_pair_orders.py` bound the excluded mass independently.

对每对物理门，在其他门固定且本对计数无序的条件下检验倒序，
各对均分风险，标定均值区间重叠时不排除。三档均保留 1600 真序，
严格判定 1455、1434、1405。该方法单独评估，未与子集法择优拼接。

### Unknown phase-monitor scale / 相位监视器倍率未知

Set `direction_only=true` inside each synchronous phase record to
recover a unit phasor from count-difference directions. Each group of
four balanced arms requires one positive common scale and equal
additive dark means in each opposed pair. Signal and pilot scales
may differ. The positive photon fields are nominal metadata.
A disk containing zero gives unresolved. Integrated motion, shuttered
dark corrections and drifting quadrature gains are outside this option.
Existing count intervals and angle computations use floating point.

Run `python -I benchmarks/line_phase_direction.py <segments.jsonl`.
[Nominal metadata scaled](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236188705)
by .5,1,2 gave identical results. All 640 phase and force truths
were covered per scale and 232 decisions were strict. Locking either
wrong nominal dose produced 640 incompatible results each.

同步单位相位可在每门指定仅用方向。四臂需同一正倍率，每对暗底相等，
信号和导频可不同。计数差圆盘含原点则未决。三种标称剂量倍率
结果完全相同，每档 640 组相位和力均覆盖、232 严格。强行锁定
错误剂量的两档各 640 项不相容。计数与角度部分未包浮点舍入。

### Joint calibration and label uncertainty / 联合剂量与门序误差

In `line_gate_set.analyze` pass `pair_error_ppm=10` and set
`direction_only=true` in each phase record to use pairwise label
screening with independent ±10 ppm bounds on each gate's **total
count mean**, including dark. Complete permutations are returned
in `orders`. The default permutation budget is 40320. The exact
exposure path remains available by omitting pair_error_ppm.

Run `python -I benchmarks/line_gate_uncertainty.py <segments.jsonl`.
[Four-gate synthetic replay](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236216709)
retained all 640 true orders and covered both forces. At tags 0,8,16,32
ppm, strict decisions were 40,40,48,52 per 160. Known calibration and
order gave 52 each. Locking the mean excluded 25 true orders and missed
two force pairs at 8 ppm. No incorrect strict signs occurred.

将每门含暗底的总计数均值误差设为 ±10 ppm，并以计数差方向恢复
相位，640 项真序全保留、力全覆盖。四档各 160 项中严格判定
40、40、48、52。锁死均值时共排除 25 项真序，8 ppm 漏两项力，
未出现严格误判。

### Installed gate-set replay / 安装后门序回放

After installation from the repository root, convert the local
synthetic CSV to one JSON request.

```python
import json
from pathlib import Path
from os_photonics.line_gate_csv import read_gates

template = json.loads(Path("examples/line_gate_template.json").read_text())
for phase in template["frame"]["phases"]:
    phase["direction_only"] = True
template.update(label_alpha=.001, dark=5, independent_schedule=True,
                whole_records=True, independent_arms=True, pair_error_ppm=10)
record = read_gates("examples/line_gate.csv", template=template,
                    gate_ids=["early", "late"], instrument="synthetic balanced receiver")
Path("gate_request.json").write_text(json.dumps(record["request"]))
```

Run `python -I -m os_photonics.line_gate_set <gate_request.json`
or call `os_photonics.line_gate_set.solve(**record["request"])`.
This path treats gate_ids as the order of raw records. Template
exposures and other settings remain in physical order. Save the CSV
and record including its digest separately. Fit maps use zero-based
string keys for raw record columns. [Installed checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236247092)
matched CLI and API, including missing_dependency without python-flint.
Reversing only the record order reversed the unique assignment and
preserved the force pair.

此入口的 gate_ids 是存储记录顺序，模板曝光和标定保持物理次序。
保留原 CSV 和带散列的读取记录。返回的逐门拟合映射用从零开始的
字符串索引。安装后命令行与函数一致，交换存储次序后唯一匹配
相反、力不变。缺 python-flint 时明确报告缺依赖。

### Differential detector errors / 探测臂差异

For synchronous direction-only phase records, set `equal_dark=false`
and add `"arm_errors":{"efficiency_ppm":1000,"dark_difference":1000000}`
to each record. The optical splitter stays balanced. Each detector
multiplies the ideal light mean by 1±e before an additive nonnegative
dark mean. Opposed arms can differ in mean dark counts by at most D.
For observed mean upper bounds U,V the difference error is bounded
by e(U+V)/(1−e)+D. Use both pair bounds to enlarge the direction disk.
This option does not calibrate dose labels.

Run `python -I benchmarks/line_arm_errors.py <segments.jsonl`.
[Four synthetic settings](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236284503)
covered all 1280 phase and force pairs with 118,118,112,58 strict
decisions per 320. Ignoring the errors missed every phase pair at
1000 and 10000 ppm, but no force pairs. The power uncertainty can
mask phase failures.

在同步方向法中声明探测臂效率误差和每对暗均值差上限，光学分光
仍平衡。四档 1280 组相位和力均覆盖，各判定 118、118、112、58。
忽略误差在后两档相位各漏 320，力仍全覆盖。力覆盖不能证明
相位无偏。

Set `arm_box=true` alongside arm_errors to intersect the original
disk angle with a directional rectangle. For opposed mean intervals
[L₊,U₊], [L₋,U₋], the maximum ideal light difference is
U₊/(1−e) − max(0,L₋−D)/(1+e). At the extreme gains any common
dark hurts the positive arm more, so choose zero dark there.
Interchange arms and negate for the minimum. If the rectangle lies
in the positive half-plane of the original direction, its corners
bound the angle. This is a relaxation of the full four-arm problem.

[Repeat](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236321151)
line_arm_errors with `--box`. Strict decisions were 118,118,114,60.
All 1280 truths and previous strict signs remained covered.

与 arm_errors 同时启用 arm_box，可用两对均值差的极值矩形进一步
约束方向。逐坐标极值可达，未要求四臂同时达到。各档严格判定
118、118、114、60，保留原严格结果和全部真值。

### Continuous incident spectra / 连续入射谱

Replace each incident t by X=(1−h)t+hU, U uniform on [−1,1].
This leaves support inside the band and produces an ordinary density
for every h>0. In `line_uniform`, `transferred` updates the first
four raw moments exactly. The two transformed spectra still agree
through order three. They need not retain the original moments.
Use `response(coefficients_N, mixing, bias)` and
`average(pair, t, h, g)` for the polynomial force per component
before adding the original uniform tail. The target broadening
coordinate is independent of U conditional on X, with signed
density bias multiplied by the center ramp evaluated at X.

Run `python -I benchmarks/line_uniform.py`.
[54 synthetic comparisons](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236382773)
matched direct 12×12 quadrature on each piece, including the force
difference. At h=.0001 the original common calibration remained
compatible and material one retained strict opposite signs for g=0
and .001. Thus discrete input lines are unnecessary for this ambiguity.
At h=.0005 and larger tested widths the original observed intervals
were incompatible even when a sign reversal remained.

用均匀成分替代每条离散谱线，h>0 时得到连续分布。两谱前三矩
仍相同，但不一定保持原值。分段原函数与直接求积 54 项相容。
h=.0001 时原共享标定仍可行，第一材料在 g=0、.001 严格反号。
h=.0005 及以上测试档与原观测不相容，保留反号也不能当作原观测
的反例。

### Restore the original monitor means / 恢复原监视均值

For the same uniform components allow new positive masses on the
union of the incident centers. Call `line_uniform.restore(points,
target, half_width)` with exact normalized raw moments of orders
0 through 3 including unit mass. For h<1 the affine moment map is
invertible. Each vertex needs at most four centers. Evaluate cubic
Lagrange polynomials against the inverse moments and retain only
nonnegative, exactly verified weights. An empty list rules out this
finite family of mixtures.

Run `python -I benchmarks/line_restore.py` with SciPy.
[Registered study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236406110)
found four vertices per tested h through .02 and none at .05. At
h=.0005 the first material now admits strict opposite signs for
g=0 and .001 while preserving the original three monitor means.
At h=.001 this held only for g=0. The second material stayed
negative. Independent LP centers agreed within 10⁻³¹ N on all 96
feasible extrema. The other 12 LPs reported infeasibility.

对原支持并集重新配重，用逆矩和三次拉格朗日多项式精确枚举
基本解。h=.0005 时 g=0、.001 皆有恢复原三矩且力反号的首材料
见证，h=.001 时仅 g=0。第二材料始终同负。96 个极值中心与
独立线性规划相容，另 12 个无解只限本族成分。

### Free incident centers / 自由入射中心

Call `os_photonics.line_free.witness(target, half_width, shape)` with
exact raw moments 0..3 including unit mass. For X=(1−h)t+hU every
center t in [−1,1] shares h in [0,1] and independent U with density
1/2 (`uniform`) or 1−|u| (`triangle`) on [−1,1]. Use rational strings
or fractions. The returned dictionary maps centers to positive masses.
Check it with `line_free.broaden(centers, half_width, shape)`.
None excludes even arbitrary probability measures over centers under
these assumptions.

For h<1 invert the triangular moment transform to obtain latent
moments 1,m,v,w. If v=1 only endpoints can carry mass. Otherwise
c=(m−w)/(1−v) must be interior as the mean weighted by 1−t².
The interpolatory rule on −1,c,1 integrates cubics exactly because
(1−t²)(t−c) has zero expectation. The two endpoint masses must
be nonnegative by integrating (1±t)(t−c)². For h=1 check U directly.

Run `python -I benchmarks/line_free.py`.
[All 28 synthetic cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236598789)
agreed with an independent moment matrix check. For both shapes
all tested h through .02 admit the original moments and all tested
h from .05 fail, even with free centers. This does not bound force
or exclude different widths across centers.

用有理数输入质量及前三阶原始矩，对共享半宽 h 的均匀或三角成分，
允许任意中心混合。逆变换后取 1−t² 加权均值为内节点，另加两端点。
该求积对三次多项式精确，端点权重由非负多项式的期望决定。
返回正权字典或无解 None。28 项与独立矩阵判定一致，两种形状均在
所测 h≤.02 可行，所测 h≥.05 无解。未判力符号或各中心半宽不同的情形。

### Lipschitz incident spectra / 有限斜率入射谱

Use `line_triangle.vertices(points, target, half_width)` on a fixed
candidate set of at least four centers with 0<h<1. It restores the
original moments by accounting for the difference in centered variance
between uniform and triangular components. Each positive mixture has
a continuous density with Lipschitz bound 1/h² in normalized coordinates.
Pass a `line_uniform.response` pair to `line_triangle.average(pair, t,
half_width, transition)` for one component. Add the force remainder
after taking the positive weighted average.

Run `python -I benchmarks/line_triangle.py`.
[All 288 component checks](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236640467)
overlapped direct 12×12 integration. Among 42 feasible cases five
had opposite signs, all for material one. In particular h=.0005,
g=.001 admits opposite signs with both a continuous incident density
and continuous target ramp at the original monitor moments. Material
two stayed negative. Six cases at h=.05 were infeasible.

固定候选中心，用三角密度恢复原监视矩。分段原函数与独立二维求积
288 项相容。42 项可行中首材料 5 项有反号见证，包括 h=.0005、
g=.001，入射密度和目标斜坡均连续，归一入射密度的斜率绝对值至多
4×10⁶。第二材料均负。h=.05 六项无解。结论限本合成模型。

### Common phase for triangular spectra / 三角谱共同相位

Use `line_triangle.quadratures(model, spectra, half_width, transition,
mixing, bias)` on normalized positive spectra. Enable polynomial and
quadrature in `line_band.averages`. Each pair A,B includes separate
force remainders. Pass them to `line_common_phase.phase_interval(A, B,
radius_rad)` to enclose A cos δ + B sin δ across the symmetric interval
of common offset errors. This holds phase slope fixed.

Run `python -I benchmarks/line_triangle_phase.py` with the vertex
order in `benchmarks/line_triangle.py`.
[All 168 vertices](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236683526)
overlapped direct recalculation at .11 rad. Five of 42 cases retain a
fixed pair of opposite signs throughout ±.001 rad about .1 rad. At
±.01 rad, 34 cases have a common sign across all vertices and eight
remain unresolved. Nominal counterexamples still apply.

对每个正权顶点计算正交分量及余项，保持斜率固定，包住整个共同偏差
区间。168 个顶点均与 .11 rad 重算相容。以 .1 rad 为中心，±.001 rad
内 42 项中 5 项保持固定顶点对严格反号，±.01 rad 内 34 项同号，8 项
未决。这些未决项不能排除名义相位下已有的反例。

### A fourth monitor on the triangular twins / 三角谱第四通道

Use `line_free.triangle_red(centers, half_width, ramp)` for the exact
expectation of clip((1+X/r)/2,0,1), where r is the positive ramp
half-width. A triangular component equals a center plus two independent
uniform offsets of full width h. Integrating each hinge twice gives
the second difference of a truncated cubic divided by 6h².

```sh
python -I benchmarks/line_triangle.py >twins.jsonl
python -I benchmarks/line_triangle_red.py <twins.jsonl
```

[800 synthetic rounded mean records](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236744165)
kept the generating spectrum in every case. Use the linear channel
calibration and .005 risk for this added channel alone. At r=.001
and .002 even separate nuisance fits rejected every opposite vertex.
At r=.1 separate fits kept 90/160 alternatives and a common calibration
kept 70/160. At r=1 the response repeats the first moment and all
160 pairs remained compatible. Joint interval compatibility does
not imply identical count distributions or an observed coverage rate.

第四通道的红端响应为截断线性斜坡。三角成分用两次均匀积分求精确值，
独立分段辛普森求积复核。风险 .005 只用于新增通道。800 项取整均值
均保留真值。r=.001、.002 均排除全部受测反号顶点。r=.1 时独立标定
保留 90/160，共用标定保留 70/160。r=1 重复一阶矩，160 项均保留。
区间双解不能证明同分布。结果限已枚举顶点对。

### Equal count laws / 同分布判定

Call `split_law.compare(red_pair=pair, nominal_counts=n,
split_error=".0001", relative_error=".001", dark_means=(20,30),
dark_change=d)`. Use fractions or rational strings. The two alternative
calibrations can differ. Each has complementary splitter errors, independent
efficiency errors and red gain uncertainty with unit blue gain. Both
share shutter means scaled to a light exposure. Only the light background
may drift independently within d counts of each nonnegative baseline,
clipped at zero. Move the two red fractions together as far as allowed.
This minimizes both arm separations since the blue ordering is reversed.
Intersect each arm's attainable intervals or report the closest endpoints.
The result gives the exact minimum maximum absolute light-mean gap,
fractions and per-arm witness values. Zero gap gives identical joint
laws under independent Poisson sampling with equal shutter durations.

```sh
python -I benchmarks/line_triangle_red.py <twins.jsonl >red.jsonl
python -I benchmarks/line_triangle_law.py <red.jsonl
```

[All 3000 synthetic comparisons](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8236773712)
agreed with a separate SciPy feasibility LP. At 1000 ppm with zero
drift 30/100 pairs had identical laws at either dose. At 10⁶ counts
the separate interval fits above kept 70/200 directed alternatives,
while exact equality is possible for 60/200. Allowing 20000 counts of
drift increased equality to 60/100 pairs at 10⁶ and left 30/100 at
10⁸. These witnesses need not fit any particular observed record.

允许两个假设采用不同增益、效率和分光误差。暗曝光均值相同，亮曝光
暗底可独立漂移。让两个红端份额尽量接近，同时最小化红蓝两臂间距。
返回最小的最大均值差及可达参数。在独立泊松模型下间距为零即同分布。
3000 项均与独立线性规划一致。1000 ppm 无漂移时两剂量各 30/100
对可同分布，允许暗底漂移 20000 计数，10⁶ 档增至 60/100，10⁸ 档
仍为 30/100。这些参数未要求符合某次具体观测。

### Unknown whole-record labels / 整门标签未知

Use `split_law.match_gates(first=a, second=b, **settings)` with two
sequences of red fractions and the settings of `compare` excluding
red_pair. Dose and uncertainty limits are the same at every gate.
Nuisance values vary independently across gates and alternatives.
The returned zero-based order maps each first gate to a second gate,
keeping both arms together. Threshold the pairwise mean distances and
find the lowest threshold admitting a perfect matching by augmenting
paths. Zero distance gives equal independent Poisson laws under that
assignment. Fixed labels use known_gap_counts.

Run `python -I benchmarks/line_triangle_labels.py <red.jsonl`.
[All 2400 cases](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237042547)
agreed with enumeration of six orders. Given the preceding red fraction
p, use .25+.5p, .98−.5p and .615. This design uses the previously seen
p near .73. Equal laws occurred in 890 cases with known labels and
1669 with unknown labels. At 10⁶ counts, 1000 ppm and zero dark drift,
30/100 became 65/100. These are synthetic cases with fixed but unknown
correspondence, without a random permutation prior.

两序列输入各门红端份额，整门匹配保留双臂。二分均值差阈值，用增广路
寻找完全匹配。剂量与误差上限各门相同，允许各门分别标定。用已知 p
约 .73 设计三个门，2400 项均与六排列穷举一致。标签已知时 890 项
可同分布，未知时 1669 项。仅固定未知映射，不含随机置换先验或跨门
共享增益约束。

### Calibration held across gates / 跨门共用标定

Use `from os_photonics.shared_law import match` and
`match(first=a, second=b, unknown_labels=True, **settings)` with the same
settings as match_gates. Labels stay fixed by default. Each hypothesis
holds both efficiencies, red gain and both light backgrounds fixed
throughout the schedule. Only the split shift can change at each gate.
An equal result supplies the order, paired actual red fractions in first
schedule order and one calibration per arm per hypothesis. False excludes
equality of independent Poisson laws for those schedules. It supplies
neither a finite-count decision nor a minimum positive distance.

Let x,y denote paired red fractions. Common red means require x=t y+c,
where t is the second red scale divided by the first. Blue means impose
a second affine relation. Either both fractions are constant over all
pairs (test their interval intersections separately), or both relations
coincide. Then t is also the ratio of blue efficiencies, hence in
[(1−e)/(1+e),(1+e)/(1−e)] for relative error e. With this ratio held
fixed, both first efficiencies can be reduced to (1−e)/min(1,t) and
both red gains to 1−e, preserving any equality by scaling background
differences toward zero. For each arm j=0,1, set H to its allowed
light background interval width divided by n(1−e)^(2−j). We need

    |c| ≤ H_red min(1,t)
    |1−t−c| ≤ H_blue min(1,t)
    x_low − t y_high ≤ c ≤ x_high − t y_low   for every pair.

Compare every affine lower bound with every upper bound and intersect
the resulting intervals for t using fractions. Unknown labels need only
rank pairing. Actual splits can be sorted into nominal order since the
split interval endpoints are nondecreasing (swap inverted values).
Positive slopes preserve this rank across hypotheses, including ties.

每个假设内增益、效率和亮时暗底固定，分光偏差逐门独立。
两臂均值相同给出两条直线。若所有门的实际分光固定，先检验两组
区间的交集和最近端点，否则直线必须重合。固定斜率后，缩小增益
可同比缩小暗底差。把各门和双臂的截距上下限逐对比较，有理数
求交得到斜率与见证。分光区间两端单调，正斜率保序，未知标签
只需按名义分光排序配对。默认标签已知。排除同分布仍不能保证
有限计数足以区分。

Run `python -I benchmarks/line_triangle_shared.py <red.jsonl` with SciPy.
On the [same synthetic design](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237756101)
all 2400 decisions agreed with linear programming over six permutations.
With shared calibration, known and unknown labels respectively admit
480 and 648 equal laws, falling from 890 and 1669. At 10⁶ counts,
1000 ppm and no dark drift the corresponding counts are 20 and 27
out of 100. The old 242-frame bound is unchanged.

同组 2400 项均与六排列线性规划一致。标签已知和未知时可同分布数
分别从 890 和 1669 降至 480 和 648。10⁶ 档、1000 ppm、无暗漂
为 20 和 27 对（各 100 对）。保留原 242 帧下界。

### Shared calibration on finite records / 有限读数共用标定

Use `from os_photonics.shared_counts import fit`, then
`fit(red_fractions=a, counts=rows, alpha=".01", **settings)` with the
settings above. Provide measured pairs of red and blue counts in rows.
Dark means are known baselines per gate. For a fixed Poisson design,
count_decimal.interval allocates alpha equally across all entries
(each count 0 to 10¹² and each share at least 10⁻¹⁵). Use the same
boxes across all candidate schedules and label permutations. Optional
unknown_labels=True enumerates orders until one succeeds, factorial
in the worst case. The returned order maps each scheduled gate to a
zero-based input row. signal_counts gives the two full-arm signals
before splitting, including gain and efficiency. Compatible means the
intervals admit common scales and backgrounds. It does not identify
the schedule.

For reciprocal full-arm signals u,v and scaled backgrounds X,Y, the
actual red fraction must lie in its split limits and in uR−X and
1+Y−vB, where R,B are count-mean intervals. Pairwise intersection of
these three intervals gives bounds on X, Y and X+Y. Include background
limits, then require the sum of the first two intervals to intersect
the third. This clips a two-dimensional rectangle by rational half-planes.

Run `python -I benchmarks/line_triangle_finite.py <red.jsonl` with
NumPy and SciPy. The [synthetic subset](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237815767)
uses every fifth pair starting at index zero and seed 1592.
All 80 generated records covered the true six means. All 320 fits
agreed with independent linear programs. With known labels, 10/40
opposite candidates remained compatible at 10⁶ counts and 6/40 at
10⁸. With unknown labels the figures were 40/40 and 15/40. These
frequencies describe this subset only.

输入逐门红蓝计数，已知每门暗底基线，亮时背景允许有界偏移。
每项均分风险，用外扩的泊松区间，对所有候选复用。对两臂满量程
信号取倒数，连同按倒数缩放的背景，把实际分光限制写成三个区间求交。
消去两背景后用有理半平面裁剪。默认保留标签，未知时最坏枚举阶乘个
排列。返回的 order 从计划门映射到读数行。80 组合成读数均覆盖真均值，
320 次判定与独立线性规划一致。标签已知时两剂量各留反号 10、6 对，
未知时 40、15 对（各 40 对）。相容不证明可辨识，抽样比例仅限该子集。

### Mixing vertices at one exact reading / 精确读数下的凸混合

Use `line_slice.opposite(readings=p, bounds=force, floor=limit)` with
a scalar monitor reading and a signed response interval per vertex.
Both observables must mix linearly in the same weights. Use fractions
or rational strings. The result gives a common reading and two maps
from zero-based vertex indices to positive weights. To use this for
additional monitors, all input vertices must already agree on them.

For each sign, take the lower signed margin over the floor at each
vertex. Intersect the convex hull in reading and margin with strictly
positive margin. The projection endpoints of its closure come from
positive vertices or crossings of segments to nonpositive vertices.
At the midpoint of the overlapping closures, maximize each margin
using at most two vertices (mass and reading fixed). Test strictness
again because an isolated common endpoint might have zero margin.
None leaves open stronger response estimates or a larger family.

两种线性观测共用同一混合权重。对每种符号，求超出近零阈值的
余量下界，在读数与余量平面取凸包。只保留余量严格为正的部分，
由顶点和跨零线段求读数投影闭包。在重叠中点分别求最大余量，
固定总权和读数只需两个顶点。单点交集仍须复核严格性。若还有
其他监视通道，各输入顶点须已在这些通道一致。None 保留未决。

Run `python -I benchmarks/line_triangle_slice.py`. The
[synthetic comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237906875)
uses material one, h=.0005, g=.001 and the original 10⁻²⁸ N floor.
Ramps .001, .002, .01, .1 and 1 are tested separately at .1 rad
and over ±.001 rad. The original four vertices give seven opposite
pairs in ten tests. Adding centers 0, ±.0005 and ±.002 gives fourteen
vertices and eight pairs. At ramp .002 the old individual vertex
comparisons excluded every tested opposite vertex. With mixed spectra
on the expanded support the same red fraction (about .782693) and
the same first three moments allow forces within [6.21,7.36] and
[−2.57,−1.42] × 10⁻²⁶ N across the phase interval. All fifteen pairs
were recomputed with 224 and 320 bits. Ramp .001 stays unresolved.
These are separate pairs per ramp, without simultaneous matching
of different ramps or exhaustive search over continuous centers.

首材料三角谱固定 h=.0005、g=.001，沿用 10⁻²⁸ N 阈值。五种第四门
斜坡各自比较名义相位和 ±.001 rad，原四顶点凸混合 7/10 反号，
增设五中心后十四顶点混合 8/10 反号。r=.002 原单顶点测试全部
排除反号，扩展集混合却在前三阶矩和红端份额完全相同时仍能反号，
且共同相位偏差覆盖 ±.001 rad。十五对均以 224、320 位重算。
r=.001 仍未决。未同时匹配不同斜坡，未穷尽连续中心。

### Continuous support at a fixed monitor reading / 固定读数的连续支持界

Use `line_ramp_dual.certify` with python-flint. Supply a polynomial pair
A,B from `line_uniform.response`, an absolute force remainder, positive
transition g and monitor ramp r, exact raw moments 0 to 3 including unit
mass, exact red fraction, panel count and five rational coefficients.
The last coefficient multiplies the red fraction, the others the moments.
The expectation of this combination is known. Subtract its integrand
from A(x)+clip(x/g,−1,1)B(x), splitting panels at ±g and ±r. Recenter
the polynomial on each panel and enclose the residual by interval
evaluation. Adding back the known combination and absolute remainder
covers any input probability law on [−1,1] sharing those readings.
It assumes consistency. It cannot prove the readings are attainable.
The benchmark uses SciPy only to propose coefficients and intersects
two enclosures per quadrature.

Run `python -I benchmarks/line_ramp_dual.py`. For the
[previously unresolved .001 ramp](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8237977530),
keep the preceding material, h, g, phase and floor. At each original
vertex's exact reading, even arbitrary input laws give the same sign
as that vertex. Both 256 and 1024 panels give +,+,−,− at nominal
phase and throughout ±.001 rad. These statements require all three
moments and red fraction to be exact.

A different reading changes the answer. Add the quarter-step grid
from −1 through 1 to the expanded centers above, yielding 108 vertices.
At red fraction about .79973300656 (use the exact output for replay),
two triangular mixtures with the original moments give forces near
+2.3114 and −2.2964 × 10⁻²⁸ N at nominal phase. Both clear the original
floor. Opposite signs throughout ±.001 rad remain unresolved.

用前三阶原始矩、单位质量及精确红端份额的线性组合逼近力核。在目标
斜坡和监视斜坡的折点切开每格，移至局部中心，用区间多项式包住残差，
再加已知组合和力余项。只要读数相容，适用任意连续或离散入射概率律。
线性规划只提议系数。r=.001 原四顶点各自的精确读数，在 256 和 1024
格均可定号，覆盖 ±.001 rad。扩展中心再加步长 .25 格点得到 108 个
顶点，另一个读数约 .79973300656 却在名义相位允许严格反号，±.001 rad
仍未决。不能把四个特定读数的保证推广到全部读数。

### Four finite monitor readings / 四路有限读数

Call `ramp_readings.readings(counts=rows, dark_means=offsets,
relative_error=e, split_error=s, risk=".01")` for four red and blue
Poisson count pairs with known additive backgrounds in the same units.
The input spectrum is fixed, the positive dose per channel unknown.
Red fractions are (1+m)/2, v, (1+w)/2 and the clipped ramp reading,
where m,v,w are the first three normalized raw moments. Allow absolute
split shifts s and independent relative errors e on both efficiencies
and red gain. Assume linear unsaturated detectors. Use count_decimal
limits with one eighth of the risk per count. Subtract the known
background and divide by the allowed scale range before taking the
red share, cancelling dose. None indicates an impossible channel
under the intervals. Returned boxes include unit mass and can admit
inconsistent combinations across channels.

Use `ramp_readings.enclose(boxes=boxes, ...)` instead of the exact
target and red in certify. Bound each coefficient times the half-width
of its monitor interval by absolute value and add all contributions
to the residual radius. The benchmark penalizes interval width in
the proposal LP by splitting coefficients into positive and negative
parts. The LP solution requires a separate polynomial residual check.
Only the enclosure step needs python-flint.

四路分别测量 (1+m)/2、v、(1+w)/2 与斜坡红端份额，m,v,w 是同一
归一谱的前三阶原始矩。线性无饱和泊松计数，每路输入已知暗底，
先扣暗底再去除双臂效率和红增益区间，通过比例消去各自未知正剂量。
八计数均分风险，分光误差为绝对值。输出矩区间并不保证共同谱存在。
在各区间中点复用连续支持界，另加各系数绝对值乘半宽的总和。
计数反演只需标准库，连续支持包络需 python-flint。

Run `python -I benchmarks/ramp_readings.py` with NumPy and SciPy.
The [synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238065929)
keeps r=.001, 256 panels, ±.001 rad and the previous four vertices.
Seed 1594 generates twelve records with unit calibration and known
20/30 dark means. Test each with e=s set to 0, .0001 or .001. All
36 interval sets contained the true moments and ramp reading. The
numbers with resolved signs out of four at 10⁶, 10⁸ and 10¹⁰ nominal
counts per channel were respectively (0,0,0), (2,2,2) and (3,2,2)
across those error settings. All thirteen agreed with direct force
signs. These are repeated analyses of twelve draws.

原四顶点，每路名义剂量 10⁶、10⁸、10¹⁰。十二组读数各用三档误差
0、.0001、.001 处理，36 项均覆盖真矩和红端份额。各剂量下能定号
的数量依次为 (0,0,0)、(2,2,2)、(3,2,2)，每档四项。十三项与直接
计算一致。仅合成抽样，真实标定无偏，未决不作反号。

### Excluding opposite signs at every reading / 任意读数下排除反号

Use `line_monitor_span.half_gap` for two normalized input probability
laws at the same phase. Pass the two polynomial pairs from
`line_uniform.response` for cosine and sine, a common absolute remainder
per quadrature, raw_degree m and signed_degree k. The monitored values
are E[xʲ] for j=1..m and E[ρ(x)xʲ] for j=0..k. Both hypotheses must use
the same known function |ρ|≤1. Supply radius_rad and half_error as
decimal strings. Each monitored value can differ between laws by at
most twice half_error. For a complementary splitter with response
(1+ρ(x)xʲ)/2, the error in normalized signed moment units is twice
the error in red fraction.

Expand each polynomial in Chebyshev functions and truncate at the
monitored degree. Bound each discarded coefficient over the common
phase range, using |Tⱼ(x)|≤1. Expand retained terms back in powers.
The raw constant cancels since the masses agree. The other coefficients
give the sensitivity to moment error, including the signed constant.
Add the two quadrature remainders with absolute phase factors.
If the resulting upper bound on half the force difference does not
exceed the near-zero floor, strict opposite signs are impossible.
This allows both solutions to remain near zero. It gives no sign for
a particular record or for unrelated material or phase choices.

同一相位、同一材料及同一有界函数 ρ 下，比较两个归一入射谱。监测
一至 m 阶原始矩和零至 k 阶乘 ρ 的矩。对每个归一量，允许两解相差
至多两倍 half_error。按切比雪夫基截断，逐项包住舍去项及共同相位
偏差。保留部分转回幂基，消去相同的总质量，带 ρ 的零阶项仍需计入。
若力差一半不超过原近零阈值，即可排除严格反号。两解均近零也可能
满足条件，不能由此给某条读数定号。

Run `python -I benchmarks/line_monitor_span.py` for the two synthetic
profiles, fixed mixing and bias, common phase radius .001 or .01 rad.
The [initial grid](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238121652)
(m=3..6, k=0..3) excluded strict reversal in 0/256 cases, including
exact readings. At m=6, k=3 and .001 rad, material one still gave
1.06650 × 10⁻²⁸ N for zero error. The
[extension](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238155339)
to m=7 and k=5 added 224 cases. Forty-eight passed, exactly m≥5,
k≥4 and error 0 or 10⁻⁸. None passed at 10⁻⁶ or 10⁻⁴. Thus adding
the fourth signed power to m=6, k=3 suffices at the two lowest
errors in these tests. This sufficient condition does not establish
minimality or realistic instrument precision.

原 m=3..6、k=0..3 共 256 项无一排除反号。扩大至 m=7、k=5 后
新增 224 项，其中 48 项过线，均为 m≥5、k≥4 且误差 0 或 10⁻⁸。
因此在 m=6、k=3 上增加一项 E[ρx⁴] 即可在两档低误差下过线。
10⁻⁶ 和 10⁻⁴ 两档均未决。未证明通道最少或实际可达精度。

### Different phase offsets / 两解相位偏差不同

Use `line_monitor_span.phase_gap` with the same arguments and
`separation_rad` bounding the absolute difference between the two
phase offsets. Both offsets must stay within radius_rad. Write their
midpoint as θ and half their separation as d. Half the response
difference is the common-phase half difference at θ times cos d,
plus or minus the average derivative there times sin d. Bound the
derivative by swapping the quadratures and negating the original
cosine term for the new sine term. Sum the full absolute Chebyshev
bounds over the phase range.

Run `python -I benchmarks/line_phase_gap.py` for
[material one](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238191905)
at g=.001 and offset radius .001 rad. For m=5,k=4 and normalized
half-error 10⁻⁸, d≤2915 nrad excludes strict opposite signs for
arbitrary spectra. For m=7,k=5 the sufficient limit becomes 2976 nrad.
The next integer in each case is unresolved. At d=17537 nrad a
single triangular mixture with h=.0005 and the original moments
gives opposite signs at −d and +d. It has identical readings under
every phase-insensitive spectral power monitor. At 17536 nrad the
same witness is unresolved. This is not a sharp global threshold.
A separate phase-sensitive reference can distinguish these hypotheses.

相位中点处的共同相位力差乘 cos d，再计入两解平均相位导数乘
sin d，其中 d 为两解相位差的一半。传入 separation_rad 用全差。
首材料、g=.001、各自相位偏差不超过 .001 rad，归一误差半宽
10⁻⁸ 时，m=5、k=4 在 d≤2915 nrad 排除严格反号，m=7、k=5
可到 2976 nrad。取固定 h=.0005、原前三阶矩的同一三角混合谱，
d=17537 nrad 可在相反偏差下严格反号，17536 nrad 未决。所有
与相位无关的光谱功率读数都相同。两界之间仍有空隙，未包含相位参考。

### Correlated phase derivative / 相位导数与力的相关性

Call `line_phase_dual.budget` with the arguments of half_gap, a
positive transition g for ρ=clip(x/g,−1,1), panel count and rational
multiplier λ. Optionally supply exact common raw moments 0..3 as
target and two triples of coefficients as slopes. In each quadrature
subtract the indicated linear combination of xʲ−E[xʲ] (j=1..3)
from F′−λF. Its expectation is unchanged. Bound the residual by
piecewise interval polynomials. The optional SciPy search in the
benchmark only proposes these coefficients.

Pass the result to `line_phase_dual.excludes` with decimal strings
half_separation_rad d and floor_N. Both offsets must still respect the
original phase radius. Let C and K bound the half differences of F
and F′ at the midpoint, R bound |F′−λF|, M denote the mean of the two
forces at their actual phases and H their half difference. The mean
force at midpoint phase has magnitude at most (|M|+K sin d)/cos d.
Consequently, with t=|λ|tan d,

    |H| ≤ C + (R + t K) sin d + t |M|.

For t≤1, bounding the first two terms together by the floor excludes
strict reversal since that would require |H|>floor+|M|. False remains
unresolved. This applies to harmonic dependence on one phase offset
per spectrum and a common material.

对 F′−λF 用区间多项式求界。可另以两谱已知且相同的原始矩消去
中心化幂次项。令 M 为实际相位下两力平均，H 为半差。严格反号
要求 |H| 超过原阈值加 |M|。当 |λ|tan d 不超过一时，可用上式
消去未知 M。d 是相位差上限的一半，另保留各自的偏差上限。
要求同一材料且相位以正弦余弦进入力，未通过仅表示未决。

Run `python -I benchmarks/line_phase_dual.py` for
[the same phase study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238241565).
At both 256 and 1024 panels, m=7,k=5 with exact monitor agreement
excludes reversal through d=4600 nrad, increasing to 17517 nrad if
each spectrum has the original first three moments exactly. The
17537 nrad same-spectrum witness above also has those moments.
With normalized half-error 10⁻⁸, the limits become 4553 and 17338
nrad, keeping the extra moment condition exact in the latter case.

两种分格在 m=7、k=5、监视矩完全一致时，均可保证 d≤4600 nrad
不严格反号。若各谱另有原前三阶矩精确约束，可到 17517 nrad，
与 17537 nrad 同谱见证之间相差 20 nrad。归一误差半宽 10⁻⁸
时相应为 4553 和 17338 nrad，后一项仍要求前三阶矩精确。

### Two response-specific power tables / 两张响应专用分光表

Use `line_split_table.design` separately for the two polynomial
quadratures of the same material, phase slope and broadening law.
Supply a response pair from line_uniform.response, absolute
remainder_N, positive ramp half-width transition g, panel count and
1..64 bits. The calculation requires python-flint. In normalized
coordinates x∈[−1,1], insert ±g inside the band as additional knots.
Quantize node midpoints across their range to integer ticks between
zero and 2ᵇⁱᵗˢ−1. Use `line_split_table.red(table, x)` for linear
interpolation of the red share. Keep tables unchanged and save the
model and settings with them.

If p is the resulting red share averaged over the incident power,
offset_N + span_N p estimates the integrated force quadrature. The
absolute error_N covers the maximum node error, a linear interpolation
error (panel width squared times a second derivative bound divided by
eight), and the original uniform remainder. All table scalars with
units are rational strings. This design assumes the target response
law known when constructing the tables.

Call `line_split_table.half_gap_N(cosine=a, sine=b, radius_rad=".001",
half_error="1e-8", shift=0)` for a common phase offset bounded by
radius_rad. Each pair of candidate red shares differs by at most
twice half_error, with shift bounding each table's normalized
horizontal error. Hold end values outside the band during shifts.
The maximum slope converts the shift to share error. Compare the
result to the near-zero floor as in half_gap above. An unresolved
test does not imply ambiguous signs actually occur.

两张表分别针对同一模型的两个正交分量。将斜坡折点加入节点，
按指定比特数量化为红端份额并线性插值。以读数乘跨度加偏置恢复
相应力分量。误差含节点偏差、二阶导数控制的插值误差和原力余项。
每张表的归一光谱坐标误差按最大斜率转为份额误差，平移出界按端值
延拓。要求模型已知且两解相位相同，不保证表可制造或用于其他材料。

Run `python -I benchmarks/line_split_table.py`. Of
[108 synthetic tests](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238309569)
with g=.001, sixteen excluded strict reversal at zero shift. They used
512 or 2048 panels before inserting knots, 24 bits and half-error 0
or 10⁻⁸. With 512 panels, material one, .001 rad and 10⁻⁸, a normalized
shift of 3.852 × 10⁻⁸ still suffices. At the .05 nm half-band this is
only 1.926 × 10⁻⁹ nm. Neither achievable calibration nor physical
implementation has been established.

108 项中 16 项在零偏移下排除严格反号，均为 512 或 2048 格、24 位、
误差半宽 0 或 10⁻⁸。首材料、512 格、.001 rad、10⁻⁸ 时，允许的
充分偏移量 3.852 × 10⁻⁸ 在半带宽 .05 nm 下仅为 1.926 × 10⁻⁹ nm。
这是计算充分条件，未验证标定可达性。

### A common wavelength zero point / 共用波长零点

Call `line_registration.slope` for the two quadrature polynomial pairs,
common ramp half-width transition, remainder_N, radius_rad and panel
count. Suppose two candidates have the same entire apparent input
spectrum. Their true coordinates can differ from apparent coordinates
by up to d each, remaining within the modeled band. At the same phase,
half the force difference is at most d times slope_N plus residual_N.
The piecewise derivative bound splits at both ramp corners and uses
continuity across them. The uniform force tail enters without taking
its derivative. This assumption of identical apparent spectra is
stronger than equality on just two power monitors.

两解在仪器波长坐标中的完整入射谱相同，真实坐标各自偏离至多 d，
且留在建模波段内。相位相同时，力半差不超过 d 乘 slope_N 再加
residual_N。在斜坡折点分段求导并利用连续性，不对原力余项求导。
仅两路功率读数相同不足以使用此界。

Run `python -I benchmarks/line_registration.py` for
[material one at g=.001](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238363732).
Both 256 and 1024 panels exclude strict reversal for d≤6.6809 × 10⁻⁸
at nominal phase and d≤6.6802 × 10⁻⁸ throughout ±.001 rad.
A triangular mixture at apparent centers .0004 and −.75 with h=.0005
has strict opposite forces at nominal phase for true shifts
±6.8191 × 10⁻⁸, equivalent to ±3.40955 × 10⁻⁹ nm. The search did not
certify a witness at 6.8190 × 10⁻⁸ or for this mixture across the
phase interval. These bounds leave a gap. An independent wavelength
reference would change the inference. No extra moment constraints
apply in true coordinates.

首材料 g=.001，在名义相位时 d≤6.6809 × 10⁻⁸ 可排严格反号，
共同偏差 ±.001 rad 时 d≤6.6802 × 10⁻⁸ 可排除。表观中心 .0004
和 −.75 的三角混合谱在名义相位、真实偏移 ±6.8191 × 10⁻⁸
时严格反号，折合 ±3.40955 × 10⁻⁹ nm。前一搜索点和整个相位
区间均未决。未加独立波长参考或真实坐标下的额外矩约束。

### Local wavelength standards / 局部波长标准

Use `line_registration.standards` with the same model as slope.
Provide ordered anchor coordinates including −1 and 1, an absolute
coordinate error limit e at every anchor, and a bound B on the
absolute second derivative of coordinate error with respect to
apparent normalized coordinate. Between anchors a,b, interpolation
bounds the coordinate error at u by e+B(u−a)(b−u)/2. Take the maximum
on each apparent panel and expand that panel by the resulting shift
on both sides. The local force estimate uses all derivative bounds
intersecting this expanded interval inside the band. This covers
transport across a ramp boundary. Compare local_N and global_N
to the floor. The latter combines the largest shift and steepest
slope anywhere. Both estimates assume identical apparent spectra
and a shared phase as above. The example assumes monotone maps.
The calculation only uses the error bounds and in-band support.

按表观归一坐标提供含两端点的递增标准位置。每点的绝对误差限为 e，
误差函数二阶导绝对值限为 B。相邻标准 a、b 间，位置 u 的偏移上限
为 e+B(u−a)(b−u)/2。逐格求偏移上限，在两边扩格后取真实坐标区间
内的最大力导数，覆盖平移越过斜坡折点的情况。local_N 为局部组合，
global_N 直接组合全域最大偏移和最大导数。仍需完整表观谱相同，
两谱真实坐标留在建模带宽中，且相位相同。

Run `python -I benchmarks/line_standards.py` for
[three synthetic layouts](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238411879).
At both 256 and 1024 panels, 5/36 global and 9/36 local bounds excluded
strict reversal. With endpoints only the local bound passed once in
twelve. Adding the center brought this to four. Adding ±.01 as two
further anchors still gave four. No tested layout passed for e=10⁻⁷
or for B≥10⁻⁵. Unresolved outcomes need not be physical failures.

256 和 1024 格分类一致，36 项中全域方法 5 项、局部方法 9 项排除
严格反号。仅两端点时局部法 1/12，增加中心点后 4/12，再增 ±.01
两点仍为 4/12。e=10⁻⁷ 或 B≥10⁻⁵ 时三种布局均未决。

### Choosing calibration positions / 选择标准位置

Call `line_registration.placement` with the settings of standards,
replacing anchors with the ordered candidates and supplying the
decimal string floor_N. Both endpoints are mandatory. A pair of
candidate indices (i,j) is an edge when the intervening segment alone
passes the local bound using only these two anchors. Connecting such
edges from first to last covers every apparent coordinate. The shortest
path gives the fewest standards passing this sufficient test on the
candidate list. The returned zero-based indices include both endpoints.
Unresolved means that even this discrete search found no certificate.
The number of tested edges grows quadratically with candidate count.

用候选位置替代指定布局，另输入力阈值。若仅用两个候选标准即能
覆盖它们之间的区间，连接该有向边。从首点到末点的最短路径给出
此充分条件及候选集下所需的最少标准数。返回从零开始的编号，包含
两端点。未决只表明未找到充分布局，不能推断实际所需标准数量。

Run `python -I benchmarks/line_placement.py`. For the
[quarter-step candidate grid](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238468951)
the shortest paths agreed with enumerating 128 subsets of the computed
edges in every case. The 256-panel check found a sufficient layout
in 6/12 conditions and the 1024-panel check in 7/12. For B=10⁻⁵
and e=5×10⁻⁸, both found five anchors sufficient, including the
coarse solution at −1,−.25,0,.25,1. The earlier layout with ±.01
was unresolved. At B=10⁻⁴ and e=10⁻⁸, only the fine check passed,
requiring all nine candidates under this test.

标准候选间距 .25，对计算所得边枚举 128 个子集，最少点数均与
最短路一致。256 格下 6/12 组条件有充分布局，1024 格下为 7/12。
B=10⁻⁵、e=5×10⁻⁸ 时五点即可，粗格选 −1、−.25、0、.25、1，
原 ±.01 布局未决。B=10⁻⁴、e=10⁻⁸ 时只有细格用全九点过线。

### Installed gate comparison / 安装后比较互补门读数

After installation, run without a checkout or numerical packages.

```sh
python -I -m os_photonics --python-example shared_counts | python -I -m os_photonics.shared_counts
```

Use `os_photonics.shared_counts.solve(**request)` in Python. Give a
source and kind (synthetic or measured), named candidate schedules of
red fractions and rows of red and blue counts. Use rational strings
for exact fractions and risk. nominal_counts is the known full-arm
count scale per gate. Declare equal dose, one calibration per arm
throughout each candidate, stable input spectrum, known dark baselines
with bounded light drift, linear Poisson response and no saturation.
Missing assumptions give unsupported. Limits and witness fields follow
the finite-record fit above. With unknown labels keep both arms together.
Worst-case permutation time grows factorially. The same simultaneous
mean boxes apply to every candidate and permutation.

The installed example returns multiple for A and B. With
unknown_labels=false only A remains. The status single refers only
to the supplied list. A none result means no candidate passed these
interval tests. Counts cannot establish equality of entire probability
laws by this test.

安装后仅需标准库。输入来源及类型、具名红端份额序列和逐门红蓝计数。
要求已知等剂量、每臂跨门共用标定、入射谱稳定、暗底基线已知且亮时
漂移有界、线性泊松响应、无饱和。缺失假设返回 unsupported。未知
标签整门置换，最坏阶乘复杂度。所有候选共用相同计数区间。示例中
A 与 B 同时相容，指定标签已知则只保留 A。single 只针对候选列表，
none 表示所给候选均未通过区间检验。相容不代表同分布。

To replay the [finite comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8238523351),
use `python -I benchmarks/line_triangle_finite.py <red.jsonl >finite.jsonl`
then `python -I benchmarks/shared_report.py red.jsonl <finite.jsonl`.
The 160 paired reports reproduce all 320 decisions and witnesses.
160 份双候选报告复现原 320 项判定和见证。
