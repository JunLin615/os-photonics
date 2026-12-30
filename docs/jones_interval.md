# Phase ranges from four quadratures / 四相读数的区间

Use `python -m os_photonics --python-example jones_interval | python -m os_photonics.jones_interval`
or `os_photonics.jones_interval.solve(**case)`. Standard library only.

Supply a source description, quantity (axial_N, torque_Nm, net_W or other_W),
values at 0, π/2, π and 3π/2 in that order and four nonnegative absolute
errors in the same units. Use center_rad and half_width_rad for the unknown
phase and resolution for the smallest magnitude allowed to receive a sign.
Each reading is a hard interval. This model assumes linear response under
fixed E0 + exp(iφ) E1 and a quadratic observable. The phase angles of the
four calibration inputs are exact. The full output interval combines
uncertainty in readings and unknown phase.

The default parity is none. Select odd for axial force or even for the
other three quantities only if a z reflection maps φ to π−φ for this
observable. See [opposed equal x,y waves](vector_shell.md#reflection-constraints--相位镜射约束)
for sufficient material and illumination symmetries. The program cannot
verify those assumptions. A mismatch returns incompatible. sign zero
leaves direction unresolved. Power bounds include every value permitted
by the supplied intervals, with no passivity or positivity clipping.

Write the response as M+A cos φ+B sin φ. At a fixed M, intersect the
first reading minus M with M minus the third for A. The other two
readings bound B in the same manner. Each axis endpoint is piecewise
linear in M. Evaluate the corners at the mean interval endpoints and
all switches of those linear bounds. At a fixed phase the extrema occur
among these corners. For each corner also test stationary phases inside
the requested window. Odd parity sets M=B=0. Even sets A=0.
The feasibility and switch calculations use rational representations
of the supplied Python numbers. Trigonometric extrema are floating
estimates without directed rounding. Include numerical allowances in
resolution and the input errors.

仅用标准库。四个输入是相位依次为 0、π/2、π、3π/2 时的读数及非负
绝对硬误差。固定两束场振幅，假设线性响应和二次观测量。以共同
均值约束两对读数，在分段线性边界的折点求候选，再求未知相位窗
内的极值。默认不加对称约束。仅在物理条件支持时选轴力奇对称或
其他量偶对称。无解返回 incompatible，方向 0 表示未决。三角函数
未包舍入，输入误差和判断门槛应考虑数值误差。

Run `python -I tests/jones_interval.py` with either installation.
`python benchmarks/jones_interval.py` requires NumPy and SciPy ≥1.15
and adjacent scripts for the [registered shell study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233294461).
At each of the two input-error scales and with or without mirror parity,
all 72 observable intervals cover the synthetic reference extrema.
The independent grid of 1001 phases per window checks the harmonic
formula. Two off-grid field solves check its use for this model.
These checks do not certify a measurement error model.

| Error scale / 误差倍数 | Reflection / 镜射 | Force sign resolved | Fz accurate | Tz accurate | Net accurate | Other accurate |
|---|---|---:|---:|---:|---:|---:|
| 1 | no | 8 | 0 | 18 | 18 | 12 |
| 1 | yes | 8 | 0 | 18 | 18 | 12 |
| 10 | no | 4 | 0 | 0 | 18 | 11 |
| 10 | yes | 8 | 0 | 3 | 18 | 12 |

Each column counts windows out of 18. Unit scale uses absolute errors
of 1e−28 N, 1e−33 N m, 1e−18 W and 1e−20 W. Accuracy requires both
endpoints within 5% of their respective reference magnitudes and the
absolute caps 3e−22 N, 1e−32 N m, 3e−17 W, 1e−17 W.

每种误差档与镜射设定均覆盖全部 72 个合成区间。表中每项分母 18。
轴力没有一个区间同时满足两端的绝对与相对误差要求。定号、覆盖和
端点精度分开判断。额外两个相位复算了连续场，不代表真实仪器校准。
