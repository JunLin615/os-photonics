# Coherent line focus / 相干线聚焦

After installation run `python benchmarks/line_focus.py` or

```python
from os_photonics import solve
case = solve({"task":"examples"})["linefocus"]
out = solve(case)["result"]
print(out["status"], out["collected_W"], out["heat"]["grid"])
```

device specifies [open2d](open2d.md) without angle_deg or absorption.
The object is invariant along y. Assign power_W to length_y_m, with the
simulation grid centered at center_m in bench coordinates and source a
provenance label. All examples are synthetic. Forward pupil bins are ordered,
nonoverlapping angle intervals (degrees from +z toward +x in [−90,90])
with complex amplitude [real,imag] per radian of Ey (TE) or Hy (TM).
Unspecified bins are dark. The optional focus_nm = [x,z] is a displacement
relative to the object center, implemented by a negative plane-wave phase.
Use exp(−iωt). No evanescent illumination or finite-y effects.

Normalize the angular spectrum A to ∫|A|² dθ=1. The incident field is
the integral of A exp(i k·r) over angle. Parseval in x cancels the normal
flux cosine against dkx/dθ, giving a reference width 2π/k (host wavelength).
reference_W_m2 scales this width to the specified power. It is not peak
irradiance. heat contains SI fields and the grid from open2d.

Solve once for the coherent incident field. With the open2d far-field
convention, the outgoing angular amplitude is A+iF/(4π). Integrate
its squared magnitude for transmitted_W and reflected_W. collected_W
is the forward subset inside collection_deg. Scattered power alone omits
the interference term. Integrate Im(conj(A) F)/k for extinction width.
flux_balance_error_W uses the discrete contour and balance_error_W
uses continuum angular radiation. Both require separate checks.

panels sets the target midpoint count per 180°, rounding each pupil
segment up independently. Collection weights partially intersected bins
by angular overlap without changing the incident field. Refine panels
for displaced beams and narrow features. Also vary pitch, PML and padding.
Converged describes the linear solve only. On the L-shaped TM sample
32→64 panels changes absorbed power from 3.6935 to 3.6914 µW. At 32
panels the continuum balance residual is 33.1 nW despite a discrete
residual below 1 pW. The cylinder benchmark uses analytic Fourier moments
of the uniform pupil with independent cylindrical scattering amplitudes.

给定沿 y 的归一化长度及对应输入瓦数。角谱按弧度积分，各段复振幅先相干
叠加再求解。输出前向功率包含入射和散射的干涉项，不能仅累加散射强度。
采集角区间的边缘面板按交叠比例计算。收敛状态只针对线性方程，另需检查
瞳面角度积分、空间网格、开放边界及连续远场的功率闭合。热源按台架坐标
和 SI 单位输出，位移只改变焦点相对器件的位置。

## Thermal moment check / 热源一阶矩

Install the [paired snapshot](../README.md) and run `python examples/focus_heat.py`.
Use `from os_photonics.subcell import quarter_grid` and pass either a linefocus
heat object or an open2d absorption object. quarter_grid returns a bench grid
with the same corner and y length, halved x and z spacing, x-fastest W/m³.
TE center power divides evenly. For TM allocate each staggered half-cell loss
equally to its two quadrants. moment_change_W_m is the change from assigning
all power at parent centers. This is a uniform half-cell reconstruction,
not a field refinement or localization of material within a curved cell.

Two identical absorbing regions exchange roles under opposite ±π/2 pupil
phase steps. Compare source watts, reflected x centroid about the object
center, heat rejected at the fixed left face and mean far-face temperature.
With homogeneous conductivity and insulated other boundaries the latter
rise equals the source first moment about the fixed face divided by area
and conductivity. The equal-power constraint alone cannot test the mapping.

双半瞳相对相位反转使左右热源交换，吸收总量不变。把 TM 每个交错半格的
功率均分到对应两个四分之一格，保留左右和前后偏置。示例以左边界为原点
独立核对一阶矩与远端平均温升，其他各面绝热。这里只检验热源映射，
未解决真实材料内部的亚格场。
