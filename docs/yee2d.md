# Time-domain strip diffraction / 时域条纹衍射

```python
from os_photonics import solve
case = solve({"task":"examples"})["yee2d"]
for pol in ("s", "p"):
    out = solve(dict(case, polarization=pol))["result"]
    print(out["reasons"], out["fine"]["orders"], out["fine"]["A"])
```

Run `python benchmarks/yee_strip.py` after installation. Inputs and
results below are synthetic. Use [grating](grating.md) for the independent
s-polarized comparison and [tm](tm.md) for p. No Fourier-layer solve
enters the time updates.

## Model and normalization / 物理模型与归一化

The original binary layer of thickness_nm in vacuum occupies z from zero to its
back surface. A ridge of width fill × period_nm is centered at shift_nm
in the periodic x cell, invariant along y. All dimensions and vacuum
wavelengths use nm. Incidence is from −z toward +z in the xz plane. Both
materials use a constant real index n ≥ 1 and optional nonnegative
conductivity sigma_S_m. With exp(−iωt), the comparison uses the positive
square root of n² + iσ/(ωε₀) at the specified frequency. equivalent_device
holds that frequency-domain input. This does not model arbitrary dispersion.

The 2D Yee update uses square cells. For s, U = Ey at centers and
V = −Z₀Hx, W = Z₀Hz at z and x faces. For p, U = Z₀Hy, V = Ex and
W = −Ez. Face electric coefficients average adjacent permittivities and
conductivities. The centered electric conduction current is implicit
only in its own component. The Courant number cΔt/h is at most 1/√2.
spacing_nm is the coarse h. Both material edges, period and depth must
align on that grid. The fine run halves h and Δt. The budget limits
each padded grid to 80 million space-time cells.

A uniform envelope source injects a Gaussian pulse of width parameter 0.7 optical
periods centered at period 5. Subtract a separate 1D vacuum reference on
the front monitor and normalize by its complex incident spectrum.
Fourier project periodic envelopes in x with exp(−2πimx/P). Propagation from the monitors
to the two interfaces uses the Yee dispersion relation

    sin²(kz h/2) = sin²(ωΔt/2)/(cΔt/h)² − sin²(πh(sin θ/λ + m/P)).

The output r and t are tangential electric amplitude ratios at the front
and rear faces. For p convert the reflected and transmitted magnetic
ratios by −q/q₀ and +q/q₀, with q = √(1−(sin θ + mλ/P)²) and q₀ = cos θ.
For either polarization the power fraction is q/q₀ times squared center-field amplitude ratio. Reject
grazing or disagreeing continuous and discrete propagating sets. Only
propagating orders are returned.

A integrates σ|E|² using actual electric component spectra and cell
areas, divided by incident power. The discrete flux uses sin(kz h)
relative to the incident order. discrete_A corrects for centered current
and incident spatial staggering. Inspect both balance residuals.
Neither certifies field accuracy.

## Independent checks / 独立对照

The z padding keeps the earliest possible reflected stencil path past
the last recorded step. Updates outside the source and monitor causal
region are skipped. Compare extra_pad = 8 separately. This excludes
boundary echoes for the record only, without estimating late energy.
Compare the first 80% with the entire record, the late peak relative to
the overall peak, and 22 versus 32 cycles. Compare the two spatial
grids and the Fourier solution at M = 5 and 8 with 80 axial slices.
A quarter-period shift tests the complex order sign. Unit tests also
compare the uniform absorbing limit and empty-space phase.

At 480 nm, period 640 nm, 80 nm depth, half fill, n = 1.4 with
5000 S/m in the ridge and air grooves, the 22-period run gives

| Pol | A at 20 nm | Fourier A at M=8 | Max complex order difference | Relative tail |
| --- | ---: | ---: | ---: | ---: |
| s | 0.048039 | 0.048504 | 0.011080 | 0.06053 |
| p | 0.051202 | 0.050442 | 0.004553 | 0.00345 |

Both results are unresolved at tolerance 0.01. The mesh test checks all
order amplitudes and powers plus total R, T and A. The window test also
checks the relative tail. Increasing the record need not monotonically
reduce errors. For s the last 20% changes a complex order by up to
0.00777 at 22 periods and 0.01360 at 32 periods. Time and space steps
change together on refinement. The Fourier solution has its own
discretization error. No test bounds errors outside these samples.

## 中文说明

单层二元条纹沿 x 周期、沿 y 不变，真空中由 −z 侧在 xz 平面入射。脊宽为周期
乘 fill，脊中心为 shift_nm。长度与真空波长用 nm。两材料给出恒定实
折射率 n ≥ 1 与非负电导率 S/m。采用 exp(−iωt)，仅在指定单频按
n²+iσ/(ωε₀) 的正平方根换算复折射率。正方格的周期、厚度和脊边界
均须对齐。细网格将时空步长同时减半。每次计算的含留白时空格数
至多八千万。

s 偏振在格心更新 Ey，p 偏振在格心更新 Z₀Hy。面上切向电场采用两侧
介电常数与电导率的算术平均。用独立一维真空参考扣除入射波，经
x 向傅里叶投影与离散传播相位校正，输出前后表面的切向电场比。
p 偏振磁场反射与透射系数分别乘 −q/q₀、+q/q₀。仅列传播级，掠射或离散
截止错位时报错。吸收来自电场谱的焦耳损耗积分，另列交错网格修正的
功率残差。

沿 z 留白使边界反射在记录结束前无法到达监测面。另增八格留白验证。
这不排除器件迟到响应。脚本分别比较 80% 时窗、22 与 32 周期、
粗细网格、频域两级截断及四分之一周期横移。上表两个合成算例在
0.01 容差下均未解决。s 偏振延长时窗后末段振幅变化仍达 0.01360。
不能从吸收接近或守恒残差小推断复振幅收敛。


## Same-stencil control / 同网格对照

Set `harmonic_check=true` to solve the outgoing block tridiagonal
problem at a single frequency. The vacuum boundary multiplier per
transverse order is exp(i kz h), with the decaying root for evanescent
waves. The discrete time derivative replaces ω by 2 sin(ωΔt/2)/Δt
and the centred conduction term multiplies σ by cos(ωΔt/2).
The zero-step limit retains all spatial staggering. The block solver
shares pivoting code with the Fourier solvers. Limits are 96 cells per
period and (depth cells + 2) × period cells³ ≤ 8 million.

`harmonic` 中 lattice 为细网格同时间步出射解，continuous_time 为
保留空间交错的连续时间极限，spatial_coarse 为粗网格同一极限。分别
比较细网格脉冲与 lattice、lattice 与 continuous_time、两级连续时间解。
max_change 取传播级复振幅差的模、各级功率和总 R/T/A 绝对差的最大值。
这些差值可定位误差来源，不可相加作为误差界。时窗项包含有限记录的
参考谱归一化。能量残差另按离散通量计算。

| polarization | finite_window | time_step | space |
|---|---:|---:|---:|
| s | 0.009958 | 0.001519 | 0.015006 |
| p | 0.000202 | 0.001491 | 0.017474 |

## Layered cells / 多层周期单元

~~~python
from os_photonics import solve
air = dict(n=1)
a = dict(n=1.4, sigma_S_m=5000)
b = dict(n=1.2, sigma_S_m=1800)
layers = [
    dict(thickness_nm=80, shift_nm=-80, segments=[[200,a],[120,b],[320,air]]),
    dict(thickness_nm=40, shift_nm=120, segments=[[240,air],[400,b]]),
]
out = solve(dict(task="yee2d", wavelength_nm=480, period_nm=640, spacing_nm=40,
                 cycles=22, layers=layers, polarization="s", harmonic_check=True))["result"]
print(out["fine"]["layer_absorption"], out["status"], out["reasons"])
~~~

Replace the top-level profile with layers along +z. Each layer takes
thickness_nm, optional shift_nm toward +x, and either fill/ridge/groove
as above or segments [width_nm, material] spanning −P/2 to P/2 before
translation. All edges must align to the coarse mesh. For all-segment
inputs equivalent_device can be unpacked directly into [RCWA](rcwa.md)
with source, polarization, harmonics and tolerance. The same
angles, ports, material model and total grid budgets apply.

layer_absorption gives fractions of incident power in input order.
Each TM face attributes half the squared electric amplitude times each
neighbor's own conductivity to that neighbor, before area and incident
flux normalization. Grid, window and optional harmonic differences
include each layer. The transit estimate sums the maximum index times
depth in each layer divided by wavelength. It omits resonant dwell time.

沿 +z 依次给出 layers，省去顶层几何。每层独立选择二元脊槽或从
−P/2 到 P/2 的连续分段 [宽度 nm, 材料]，再向 +x 平移 shift_nm。
边缘对齐粗网格，仍限真空端口，遵守原时空预算和材料模型。
全分段输入的等效复折射率可直接传给 RCWA。逐层吸收占入射功率
的比例按输入顺序列出。TM 面电场按相邻各半格自身电导率分配损耗。
网格、时窗和可选时谐比较均计入逐层吸收。穿越周期估计逐层累加
最大折射率乘厚度除以波长，未计共振驻留。

Run `python -I tests/yee_layers.py` after installation with NumPy.
Synthetic 40/20 nm grids vs independent M=9/16 RCWA at 480 nm.
Differences use fine solutions and tangential electric conventions.
Both time records remain unresolved at 0.01. Regression checks in the
script do not override solver status.

| Pol | Fine layer fractions | Max layer difference | Max order amplitude or power difference | Pulse vs lattice max |
| --- | --- | --- | --- | --- |
| s | 0.034080, 0.015284 | 0.000815 | 0.010404 | 0.008517 |
| p | 0.037496, 0.014596 | 0.000659 | 0.005337 | 0.000433 |

安装后运行上述合成测试，表中独立对照采用细网格与高截断 RCWA，
换算为切向电场。0.01 下两种偏振均未决，网格与时谐空间比较超过
容差，s 另有粗细时窗未决。回归测试通过不代表收敛。

## Signed incidence / 有符号入射角

~~~python
for theta in (-21, 21):
    case = dict(task="yee2d", wavelength_nm=480, period_nm=640, spacing_nm=40,
                cycles=22, layers=layers, polarization="p", harmonic_check=True,
                angle_deg=theta)
    out = solve(case)["result"]
    print(theta, out["reasons"], out["fine"]["orders"], out["fine"]["layer_absorption"])
~~~

Use the layers above or any supported profile. angle_deg defaults to 0,
is strictly between −90 and 90 and is positive toward +x. At each Yee
site remove exp(iβx) with β = 2π sin θ/λ. A transverse difference uses
exp(−iβh/2) on the left and exp(iβh/2) on the right, including across
the seam. The 1D vacuum reference retains the same transverse difference
via 2 sin(βh/2). Power and Joule fractions use incident **normal** flux.

Only the requested frequency has the specified angle. The pulse holds β
fixed, so low frequencies near cutoff can give long tails even in the
reference. Rerun at each desired wavelength. The transit estimate is
still an axial optical thickness and omits oblique delays.

angle_deg 默认 0，严格在 −90° 与 90° 之间，向 +x 为正。任意上述
单层或多层均适用。每个交错格点除去 exp(iβx)，横向差分在两侧
分别乘半格相位，周期接缝同样处理。一维真空参考也保留相同横向
波数。功率和焦耳吸收均按入射法向通量归一化。整个脉冲固定 β，
仅指定单频对应输入角。低频近截止可使参考也有长尾，换波长需重算。
穿越时间估算仍按轴向光学厚度，不含斜入射延迟。

Synthetic two-layer test above, 22 cycles, absolute maxima vs M=16 RCWA
and the discrete harmonic control. All remain unresolved at 0.01.
上述合成双层 22 周期对照为绝对差最大值，四项在 0.01 均未决。
−21° s 另有细网格离散平衡残差 0.02750。

| angle_deg | pol | layer vs RCWA | order vs RCWA | pulse vs lattice | harmonic space |
|---|---|---|---|---|---|
| +21 | s | 0.004126 | 0.010574 | 0.011641 | 0.025079 |
| +21 | p | 0.001562 | 0.005348 | 0.001729 | 0.021159 |
| −21 | s | 0.005777 | 0.019072 | 0.018816 | 0.035444 |
| −21 | p | 0.001844 | 0.005748 | 0.001729 | 0.021825 |

## Lorentz dispersion / 洛伦兹色散

~~~python
from os_photonics import solve
a = dict(n=1.1, lorentz=[[.22, 380, .4], [.1, 290, .3]], sigma_S_m=1400)
b = dict(n=1, lorentz=[[.3, 420, .5]])
layers = [dict(thickness_nm=t, shift_nm=s, fill=.5, ridge=m, groove={"n":1})
          for t, s, m in [(80, -80, a), (120, 120, b)]]
case = dict(wavelength_nm=520, period_nm=640, spacing_nm=40, angle_deg=15,
            layers=layers, polarization="s")
out = solve(dict(case, task="yee2d", cycles=18, harmonic_check=True))["result"]
print(out["status"], out["reasons"], out["fine"]["layer_absorption"])
~~~

Every ridge, groove or segment may add **lorentz**, a list of positive
[strength, resonance_nm, gamma_over_omega0] triples. Each adds
strength / (1 − u² − i u gamma_over_omega0), u = resonance_nm / wavelength_nm,
to the background relative permittivity n² plus Ohmic loss. equivalent_device
uses this continuum formula at the requested wavelength.

The pulse advances polarization and current at each electric site by the
trapezoidal rule with the mean electric drive. TM faces retain both sets
of poles with half weight. Limit 80 million pole steps per grid, counting
four sites per TM cell. For the matching lattice and spectral absorption
use Ω = 2 tan(ωΔt/2)/Δt for the material, giving equivalent conductivity
σ + ε₀ Ω Im χ(Ω). This is single-frequency dissipation inferred from field
spectra. The transit estimate uses background n and excludes group delay.
Check longer windows and smaller steps for weak damping or fast poles.

每个脊、槽或分段可附加 lorentz 正数三元组列表，依次为强度、共振真空波长
nm、阻尼率除以共振角频率。在背景 n² 与电导项之上累加上述极化率。
时域按梯形法耦合极化、电流与电场，TM 两侧各保留各自半权振子。
每网格最多八千万振子步，TM 每格计四个位置。等效器件采用连续公式，
同格时谐解和单频谱吸收采用上述离散等效电导。穿越估计仅计背景 n，
不含群延迟。弱阻尼或快振子需另查长时窗与细步长。

Installed check with NumPy, `python -I tests/yee_dispersion.py`. Synthetic
18 cycles, 40/20 nm grids, independent continuum index evaluation and M=14
RCWA. The 480 nm control fills both layers uniformly at normal incidence.
All four remain unresolved at 0.01 including spatial differences.
合成双层，480 nm 为两层满填正入射，520 nm 为上述斜入射。表中逐层吸收
与逐级复振幅为相对独立 RCWA 的最大绝对差。四项均有空间未决。

| nm | pol | layer vs RCWA | amplitude vs RCWA | pulse vs lattice |
|---|---|---|---|---|
| 480 | s | 0.004830 | 0.007227 | 1.18e−10 |
| 480 | p | 0.002128 | 0.006702 | 1.31e−10 |
| 520 | s | 0.009885 | 0.009063 | 0.010495 |
| 520 | p | 0.002662 | 0.005129 | 0.001032 |
