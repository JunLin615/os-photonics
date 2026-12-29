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

One binary layer of thickness_nm in vacuum occupies z from zero to its
back surface. A ridge of width fill × period_nm is centered at shift_nm
in the periodic x cell, invariant along y. All dimensions and vacuum
wavelengths use nm. Only normal incidence along +z is supported. Both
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

A uniform source injects a Gaussian pulse of width parameter 0.7 optical
periods centered at period 5. Subtract a separate 1D vacuum reference on
the front monitor and normalize by its complex incident spectrum.
Fourier project in x with exp(−2πimx/P). Propagation from the monitors
to the two interfaces uses the Yee dispersion relation

    sin²(kz h/2) = sin²(ωΔt/2)/(cΔt/h)² − sin²(πm h/P).

The output r and t are tangential electric amplitude ratios at the front
and rear faces. For p convert the reflected and transmitted magnetic
ratios by −q and +q, with q = √(1−(mλ/P)²). For either polarization the
power fraction is q times squared center-field amplitude ratio. Reject
grazing or disagreeing continuous and discrete propagating sets. Only
propagating orders are returned.

A integrates σ|E|² using actual electric component spectra and cell
areas, divided by incident power. The discrete flux uses sin(kz h)
relative to normal incidence. discrete_A corrects for centered current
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

单层二元条纹沿 x 周期、沿 y 不变，真空中沿 +z 正入射。脊宽为周期
乘 fill，脊中心为 shift_nm。长度与真空波长用 nm。两材料给出恒定实
折射率 n ≥ 1 与非负电导率 S/m。采用 exp(−iωt)，仅在指定单频按
n²+iσ/(ωε₀) 的正平方根换算复折射率。正方格的周期、厚度和脊边界
均须对齐。细网格将时空步长同时减半。每次计算的含留白时空格数
至多八千万。

s 偏振在格心更新 Ey，p 偏振在格心更新 Z₀Hy。面上切向电场采用两侧
介电常数与电导率的算术平均。用独立一维真空参考扣除入射波，经
x 向傅里叶投影与离散传播相位校正，输出前后表面的切向电场比。
p 偏振磁场反射与透射系数分别乘 −q、+q。仅列传播级，掠射或离散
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
