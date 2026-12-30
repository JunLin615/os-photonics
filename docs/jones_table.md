# Axial response table / 轴向响应表

```sh
python -m os_photonics --python-example jones_table | python -m os_photonics.jones_table
```

The installed example is a synthetic diagonal matrix check, independent
of the shell solver. With NumPy, it gives axial extrema of ±4e−21 N
before numerical padding. Without NumPy expect missing_dependency.
The Python entry is `os_photonics.jones_table.solve(**request)`.

For a computed case call `jones_table.export` with forms from
[axial_forms](jones_axial_flux.md), radius_nm, wavelength_nm,
irradiance_W_m2, squared_norm, source, operator_error and budget_source.
Retain the full generating input and commit. Each complex matrix entry
uses [real, imaginary]. Use a single wavelength and geometry, +z and
−z waves with lab xy components at the sphere center, vacuum exp(−iωt).
Irradiance is per unit squared norm. The table applies only to the
specified total squared norm and leaves lateral observables unspecified.

Provide a nonnegative spectral norm error per matrix (N, Nm, W, W)
per unit squared norm. For vᴴ M v its contribution is at most the
squared norm times that error. Specify forward_fraction=[low, high],
a nonnegative absolute numerical tolerance per quantity and a separate
fraction_tolerance. For a fixed fraction use [p,p]. The solver checks
the absolute dual gap and power fraction errors. A failed check leaves
the interval null. Otherwise the bounds add both operator and numerical
padding. Inspect signed gaps and the source of each budget. Floating
checks cannot certify rounding or establish a material error bound.
An extremal input for one observable need not realize the others.

Run `python -I tests/jones_table.py` and
`python benchmarks/jones_table.py` for the
[registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234791256).
The second script requires SciPy too. Its budgets are computed from
the order-15 reference itself and test only propagation of the
difference from order 13.

安装示例用合成对角矩阵检验接口。响应表只限所列真空波长、球心
参考、几何和总平方范数，按正向 xy 和反向 xy 排列复分量。
矩阵元为实虚数对。每量输入单位平方范数下的谱范数误差、数值
绝对容差和共同的分束比容差。对偶间隙或分束误差超限时该量范围
为空。其余加上模型与数值预算，仍依赖调用者提供的误差依据。
算例直接用两截断阶的矩阵差作预算，只验证该差的传播。

## Calibration at fixed total power / 定总功率标定

Use `jones_probe.states(squared_norm=2)` for the 16 rows in input
order. First excite each component separately. Then for each pair
(i,j), i<j in lexicographic order, use equal powers with the second
component at phase 0 then +π/2 relative to the first. Keep the same
total incident irradiance throughout. For one observable call

```python
from os_photonics.jones_probe import recover
estimate = recover(squared_norm=2, readings=readings, errors=errors)
```

Repeat for the four observable keys. Supply each matrix and
operator_error to jones_table.export. Readings and absolute errors
must be in the same units as the exported quantity. Each input is
assumed exact. Divide by the squared norm and subtract the mean
of the two corresponding diagonal readings to obtain the real and
negative imaginary off-diagonal entries. Sum absolute error bounds
and include coefficient conversion to floating point. The largest
row sum bounds the Hermitian operator norm. This conservative bound
requires no statistical independence, but cannot detect a common
unknown bias from the 16 readings alone. No positivity is imposed.

Run `python -I tests/jones_probe.py` and `python benchmarks/jones_probe.py`.
In the [registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234843044)
the declared cases cover 48/48 matrices, 96/96 held readings and 144/144
extremum pairs. With a common offset of 32 times the declared error
the counts fall to 0/16, 0/32 and 0/48. These synthetic inputs use
the same finite multipole model throughout.

保持总功率固定，先分别只激励一个分量，再对字典序各对分量等功率
激励，第二分量依次同相和超前四分之一周期。按量输入 16 个读数和
硬误差，返回矩阵和谱范数误差上界，含系数转成浮点数时的舍入。
假定入射态准确，不要求独立误差。合成对照中声明误差内全部覆盖，
公共偏置达到声明误差 32 倍时全部漏覆盖。仍需独立校准偏置。

### One lower-power repeat / 一次低功率复测

For each quantity, pass `repeat=[ratio, reading, error]` to recover()
when the first pure forward-x input is repeated at a known power
ratio 0 ≤ r < 1. With a constant additive bias b and linear power
response, the low and high readings estimate

    b = (low − r high) / (1−r).

The hard radius is (low error + r high error)/(1−r). Read
bias_interval as exact fraction strings. Subtract the common
bias only on the diagonal after dividing by squared norm. Off-diagonal
differences already cancel it. Close powers amplify uncertainty.
A changing bias or nonlinear detector invalidates this calibration.

Run `python benchmarks/jones_repeat.py` for the
[registered check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234884763).
For each of 1/4, 1/2 and 7/8, the constant offset with and without
added errors covers 32/32 matrices, 64/64 held readings and 96/96
extremum pairs. An extra low-power shift of 32 times the error
gives 0/16, 0/32 and 0/48 at each ratio.

以更低功率复测第一项正向 x 输入。若偏置恒定且读数随功率线性
变化，就可估计共同加性偏置。其不确定度只需加入对角项。两功率
越接近，误差放大越强。三档复测均恢复恒偏例的全部覆盖，复测时
偏置再漂移 32 倍误差则三档都完全漏覆盖。

### Linear drift during acquisition / 采集期间的线性漂移

Use `jones_probe.timed` with squared_norm, readings and errors as
above, adding times_s for the 16 observations, power_ratio and two
anchors. Each anchor is [time_s, reading, absolute error]. Both repeat
the first state at the same known lower power and bracket all 16 times.
Assume a constant response matrix and an additive bias affine in time.
The difference of the anchor readings determines the slope. Subtract
the slope times elapsed time from the first main reading before using
the low-power offset equation. Combine coefficients of each reading
before taking absolute values. Remaining errors across corrected
records are enclosed separately. The returned initial and slope_per_s
are exact fraction estimates relative to the first anchor.

Run `python benchmarks/jones_timed.py` for
[the registered test](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234922998).
With linear drift, the three ratios together cover 48/48 matrices,
96/96 held readings and 144/144 extrema pairs. A single anchor gives
0/48, 16/96 and 135/144. Unmodeled quadratic drift gives 0/48, 16/96
and 144/144. Containing the response extrema can miss substantial
errors for individual input states.

在全部采集之前和之后各以相同低功率复测第一态。假设矩阵恒定，
加性偏置随时间线性变化。用两次读数求斜率，再校正首个高功率读数
并估计初始偏置。线性漂移下全部覆盖。若偏置另有未建模二次漂移，
144 个极值对仍全部覆盖，48 个矩阵却全部漏覆盖，96 个留出读数
仅覆盖 16 个。极值范围不能代替具体入射态的读数核对。

### Bounded drift curvature / 漂移曲率

Use `jones_probe.pilot(anchors=anchors, reading=[time_s, value, error])`
for an independent interior reading of the same lower-power probe.
The residual after subtracting the anchor chord must fit within the
pilot error plus interpolated anchor errors under affine drift.
If it does not, the test returns incompatible. Otherwise it remains
unresolved. The returned curvature_lower is a necessary lower bound
on peak absolute second derivative for twice differentiable bias.

For an independently justified upper bound K on the absolute second
derivative (observable units per s²), pass `curvature=K` to timed().
At elapsed time t across duration D, add K t(D−t)/2 to the reading
error, plus r/(1−r) times this remainder at the first main reading.
Here r is the lower power ratio. The reported slope describes the
anchor chord. The independent pilot cannot supply the required upper
bound on its own.

Run `python benchmarks/jones_curvature.py` for the
[registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234961100).
At both 8.5 and 0.5 seconds the pilot excludes 48/48 quadratic cases
under the affine assumption and none of 48 affine cases. Allowing the
known synthetic curvature covers all 48 matrices, 96 held readings
and 144 extrema pairs. All 36 net intervals exclude zero, but no
sideband interval does. The largest operator budget exceeds 1130
times a single reading error.

对同一低功率探针增加独立内点读数，可排除线性漂移并估计所需
曲率下界，不能推出全程上界。另有绝对二阶导上界时可传 curvature，
按线性插值余项扩大误差。两种导频时刻各排除 48 个二次案例，
仿射案例无误排。给定真实曲率上界后全部覆盖，但 36 个侧带范围
均不能排零，最大谱范数预算超过单次误差的 1130 倍。

### Shared drift weights / 共享读数系数

Set `shared=True` in timed() to combine the weights of each raw
reading in each real coefficient of the Hermitian matrix. The
coefficient's weights c annihilate affine functions of time. For a
twice differentiable drift, the remaining bias is bounded by K
times the integral of the absolute Peano kernel

    sum_i c_i max(t_i − s, 0).

Integrate each linear segment, splitting at a zero if necessary.
This calculation uses fractions and includes matrix conversion
error. The returned separate_error retains the previous budget.
Different matrix entries are still bounded separately.

Run `python benchmarks/jones_peano.py` for the
[registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8234991009).
All previous coverages are retained. For the quadratic cases the
new budgets are smaller by factors 2.28 to 5.29, but no sideband
interval excludes zero. For affine cases 9/36 now exclude zero.

启用 shared 后，对每个矩阵实系数先合并同一读数的权重，再用
分段线性 Peano 核绝对值积分传播曲率上界。二次漂移下预算缩小
2.28 至 5.29 倍，保持原覆盖但侧带仍全部含零。仿射漂移下侧带
排零增至 9/36。矩阵各项间的相依性仍未联合利用。

### Interleaved low-power readings / 穿插低功率读数

Use `jones_probe.segmented` with the arguments of timed(), supplying
curvature and at least two strictly time-ordered anchors instead of
the shared switch. At each main observation subtract the locally
interpolated lower-power reading. Denote these differences by d.
The corrected readings are dᵢ + r d₀/(1−r), where r is the lower
power ratio. Shared coefficients and drift kernels use all anchor
times. This assumes the same response and lower-power state throughout,
instantaneous readings and known sampling times.

Run `python benchmarks/jones_interleave.py` for the
[registered synthetic study](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235019271).
For 1, 2, 4, 8 and 16 equal divisions of 17 seconds, the largest
operator budgets in units of a reading error are 213.82, 133.85,
53.15, 29.69 and 21.39, rounded. Each retains full matrix, held
response and extremum coverage. Sideband zero exclusions are 0, 0,
0, 6 and 6 out of 36. The one-division tables and results reproduce
the original shared calculation.

多锚点使用严格递增时刻，在每次高功率读数处减去两侧低功率读数
的线性插值，再由首个差值恢复低功率参考量。所有读数共用相同
偏置函数。17 秒分成 1、2、4、8、16 段，均保持全部覆盖，侧带排零
依次为 0、0、0、6、6 项（各 36 项）。未模拟切换时间和曝光长度。

### Rectangular probe shutters / 矩形探针曝光

Supply the combined high- and low-power lists to
`jones_probe.shutter_errors(times_s=centers, widths_s=durations,
errors=errors, curvature=K)`. Use full widths in seconds. Split the
returned absolute errors back into main and reference lists before
calling segmented(). The helper rejects overlapping gates and adds
K d²/24 per gate of duration d. This follows by averaging the quadratic
Taylor remainder about the gate center. Input states are constant
during each exposure. The curvature bound must cover entire shutters,
including extensions beyond the first and last reference centers.

Run `python benchmarks/jones_shutter.py` for
[the registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235069305).
Fixed 0.1 s gates overlap at 16 subdivisions. Adaptive durations of
80% of the nearest center spacing capped at 0.5 s fit all schedules.
Assume the reading error scales as the inverse square root of duration.
This is a hypothetical hard budget. At 8 and 16 adaptive divisions the
largest operator errors are 22.39 and 22.61 times the 0.1 s reading
budget. Both exclude zero for 6/36 sideband intervals. All nine
usable schedules preserve matrix, held and extreme-value coverage.

合并所有曝光并检查互不重叠。每扇全宽 d 的矩形门增加 K d²/24
绝对误差，再把各项分回主探针和参考探针。假设门内光态固定，
曲率限制覆盖首尾完整曝光。固定 0.1 秒在 16 段发生重叠。按最近
中心间距八成且上限 0.5 秒调整后全部可排，但 16 段最坏预算略宽于
8 段。误差随时长平方根反比是假设，未经实测。

### Known Jones inputs / 已知入射态

To predict only particular states, pass `inputs=[v1, v2]` to
segmented(). Each v lists the four complex incident components in
the same normalization as the probes. The predictions list gives
a value and an absolute error for each vector. The scalar functional
combines calibration weights before applying absolute errors and
the common drift integral. Input vectors are treated as known.
For a new total intensity check linearity independently.

Generate shutter.jsonl with the preceding benchmark and run
`python benchmarks/jones_specific.py <shutter.jsonl` for
[the held-state comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8235094125).
Two specific elliptical inputs give 216 checks per observable.
Both bounds cover all 864 readings. State-specific propagation
excludes zero in 82/216 sideband readings compared with 35/216
for the operator budget. The two overlapping schedules remain
unusable. These counts are distinct from zero exclusions over
all possible polarizations.

已知入射态时可逐一组合校准权重，直接传播该标量的不确定度。
两个椭圆留出态各量共 216 项，两种方法均覆盖全部 864 个读数。
侧带排零从统一矩阵预算的 35 项增至 82 项。只限指定输入，不能
外推至任意偏振。重叠协议仍不可用。

### Mean relative phase / 相对相位的复均值

For fixed arm magnitudes and polarizations, pass the real and imaginary
parts of the known mean of exp(iφ) to `segmented(..., inputs=held,
coherence=(Fraction(3, 5), Fraction(4, 5)))`. Only the reverse arm of
the query acquires exp(iφ). The calibration probes retain their specified
phases. The default is (1, 0). The unit disk check uses exact fractions,
so binary floats (.6, .8) fall slightly outside. No allowance is made
for uncertainty in this mean or for amplitude drift.

Run `python benchmarks/jones_coherent.py <shutter.jsonl` to compare
three means against direct mixtures of two opposite phases. Each of the
four observables has 648/648 covered cases with the known mean. Assuming
(1, 0) throughout covers 0/648 each for axial force, torque and net power
and 491/648 for the sidebands. Neither method reports a wrong sign here.
Two overlapping schedules remain unusable.

两臂振幅和偏振固定时，指定留出态反向臂的相对相位因子复均值，
只改变跨臂项。单位圆边界宜用精确分数。校准相位不变，均值误差、
振幅漂移未计入。三种均值与对跖相位直接混合对照，四量各覆盖
648/648。忽略相位变化时轴力、转矩、净功率各覆盖 0/648，侧带
491/648。两法均未见错误判号，两项曝光重叠仍不可用。

### Unknown coherence / 未知相干均值

Use `segmented(..., inputs=held, coherence=(.5, -.25), coherence_radius=.25)`
to allow any mean in that closed disk. The entire disk must lie in the
unit disk. For a completely unknown mean set the center to (0, 0)
and radius to 1. The extra absolute error is the radius times an
upper bound on the Euclidean norm of the two real slopes. Each slope
uses the difference of probe weights before applying noise and drift
limits. The piecewise linear drift kernel is integrated in a single
right-to-left pass over sorted times. Different slopes and different
observables may take their worst errors at different points. These are
marginal enclosures. Simultaneous attainability is unknown.

传入圆心和半径，整个闭圆盘须在单位圆内。完全未知时用原点和
半径 1。相干均值的实部、虚部各对应一个斜率，先做探针权重差，
再传播噪声及漂移。用两斜率的模上界乘半径追加误差。各量最坏
误差不一定同时达到。两臂幅值及校准相位仍假定已知。

Run `python benchmarks/jones_disk.py <shutter.jsonl`. For radii 1,
1/4 and 1/1024 the four direct phase readings give exact support
of the fitted affine response up to numerical precision. Each observable
has 648/648 covered intervals. For each of the larger two disks,
fixing the center falsely excludes a possible opposite axial force
sign in 54/216 cases. The disk bound leaves these undecided. The two
overlapping schedules still fail the timing check.

四相位直接通量给出仿射响应在圆盘上的极值。三半径合计每量
648/648 覆盖。半径 1 和 1/4 的两组各有 54/216 项，固定圆心会
漏掉可能反号的轴力。圆盘法保留这些未决。两项重叠协议仍不可用。

### Query arm amplitudes / 查询态两臂幅值

To allow independent nonnegative real field multipliers, pass
`arm_amplitudes=((.99, 1.01), (.98, 1.02))` to segmented() with
the query inputs. The ranges apply to the +z and −z arms in that
order. Each pair of multipliers x, y stays constant during the query.
Use a coherence disk for phase fluctuations. The calibration still
uses the specified probes.

For each scalar output bound the coefficients of A x² + B y² + C xy
directly from the shared calibration weights. The disk contributes
only to the error on C. Minimize the lower and maximize the upper
quadratic over the rectangle using corners and stationary edge points.
An interior stationary point away from the origin extends along a ray
to the boundary at constant value. The origin is already a corner if
present. The reported value is the enclosure midpoint. Independently
bounding the three coefficients can introduce slack.

查询态正反两臂分别指定非负场幅倍率区间，单次查询中倍率固定，
相位波动仍用相干圆盘。分别传播两臂平方项及交叉项，圆盘仅影响
交叉项。用角点和边上驻点求上下二次式的极值，返回区间中点及
半宽。各系数取独立预算可能偏宽。

Run `python benchmarks/jones_amplitudes.py <shutter.jsonl` for
the eight-segment schedules and a coherence radius of 1/1024.
All 384 intervals cover the nine sampled amplitude pairs and their
phase extrema. Fixing the amplitudes at unity misses all 288 force,
torque and net power intervals, with 12 possible opposite axial signs
at amplitude half-width 1/32. The direct check samples the amplitude
box and does not establish the accuracy of the optical model.

八段曝光、相干半径 1/1024 的 384 个区间均覆盖九个幅值采样点及
其相位极值。若锁死标称幅值，轴力、转矩和净功率 288 项全漏，
其中幅值半宽 1/32 时 12 项轴力可能反号。采样仅核验传播结果。

### Shared arm response / 共用双臂响应

When the same unknown complex arm gains D apply to every probe,
anchor and query, the calibration recovers Dᴴ M D in command
coordinates. Enter the commanded query directly. A change since
calibration requires relative gains. A constant complex D commutes
with the reverse arm phase factor. This argument requires the same
linear response and valid power ratio throughout.

Run `python benchmarks/jones_arm_drift.py`. All 96 effective matrices
are covered. Relative field bounds of ±1/32 cover 384/384 queries.
Applying D again loses all 288 force, torque and net power queries.
Ignoring a change of +1/32 and −1/32 in the two amplitudes loses
144/144 of those three quantities. No false sign occurred here.
The reference symmetrizes the transformed matrix after logging the
maximum entry of its difference from the conjugate transpose.

探针、锚点、查询共用固定复倍率 D 时，校准已得到指令坐标下
的 Dᴴ M D。直接输入指令态，只对后续变化使用相对倍率。
96 个矩阵和相对半宽 1/32 的 384 个留出全覆盖。重复施加 D 后
轴力、转矩、净功率 288 项全漏，忽略幅度变化时这三量的变化组
144 项全漏，未见错误判号。此处 D 在整个校准期间恒定。

### Exposure gains / 逐曝光增益

Use `jones_probe.gain_intervals` with the first seven keyword inputs
of segmented(), plus `gains=[(.999, 1.001)]*16` and one such bound
per anchor in `anchor_gains`. Each positive gain multiplies the
optical signal only. The known low-power ratio still applies before
the anchor gain. Drift remains additive.

After subtracting the local interpolated anchors, reading i encloses
gᵢ fᵢ − r hᵢ f₀, where hᵢ interpolates the two anchor gains. Divide
the first difference by g₀ − r h₀ to bound f₀. If the denominator
includes zero, status is unresolved. Otherwise use this interval
in each other equation, recover the Hermitian response and report
an operator error. The returned intervals contain rational strings
for the ideal sixteen readings. Shared terms may widen the result
because the interval operations drop dependencies.

Run `python benchmarks/jones_gain.py <shutter.jsonl`. At ±1e−7,
±0.001 and ±0.07 the method covers 96, 96 and 64 of 96 matrices
respectively and both queries in each bounded case. At ±0.07 all
32 cases with ratio 0.875 remain unresolved. Ignoring gain uncertainty
covers only 75, 25 and 20 matrices and gives eight wrong query signs
in the last group. All gain limits and disturbances are synthetic.

每次曝光给出正增益区间，仅乘信号项。减去局部锚点插值后，
首项系数为主增益减低功率比乘插值锚点增益。若含零则未决，
否则先解首项再传播至其余探针。共享量按区间独立传播可能偏宽。
三档各 96 个矩阵，96、96、64 项有界且均覆盖矩阵和两留出。
最后一档的 32 个高功率比案例未决。忽略增益后矩阵覆盖各
75、25、20，末档有 8 项留出反号。均为合成扰动。

If part of the gain error is common, pass `gain_offset=(-.069, .069)`
and individual intervals such as (.999, 1.001). The same offset c
is added to every gain. The first denominator changes by (1−r)c.
Each subsequent reading is linear fractional in c at fixed f₀, so the
two endpoints suffice for its range after enclosing f₀ separately.
Dependence between f₀ and c is still lost.

Run `python benchmarks/jones_gain.py --common <shutter.jsonl`.
The two synthetic offsets ±0.068 with alternating residuals ±0.0008
give 192/192 bounded matrices and 384/384 covered queries. The broader
independent model leaves 64 matrices unresolved. With the common model
128 queries exclude zero, compared with 64 under independent intervals.
The independent-gain failures above remain in effect for that data.

增益共用偏移 c 时首项系数只改变 (1−r)c。先求首项区间，
其余项固定首项后关于 c 是分式线性的，取两端即可，仍会损失
首项和 c 之间的相关性。合成共同偏移 ±0.068 加交替残差后，
共同模型覆盖 192 个矩阵和 384 个留出，排零 128 项。独立模型
有 64 个矩阵未决，排零 64 项。原独立扰动的负结果仍保留。

### Common gain in a known-state prediction / 已知态的共同增益

Call `jones_probe.gain_predictions(inputs=held, **settings)` with
the same settings as gain_intervals and 1+c strictly positive.
Factor the gain gᵢ+c into (1+c) times 1+(gᵢ−1)/(1+c). Bound the
normalized probes for (1+c)M. Combine their signed coefficients for
each known state before dividing by the common scale. The returned
predictions are pairs of exact rational strings. Denominator and
status refer to the normalized system. Broad normalized intervals
can remain unresolved. The result is for command states with fixed
amplitudes and phases.

Run `python benchmarks/jones_gain.py --query <shutter.jsonl`.
With the shared gain offset, zero exclusions increase from 128 to
331 of 384 covered queries. With independent intervals they increase
from 64 to 150 of 256 covered queries, with 128 unresolved. No wrong
signs occurred in either comparison. The changes include the benefit
of using known states instead of a uniform operator bound.

把共同正倍率 1+c 提出，先在归一化区间上组合各已知态的探针
权重，最后再除回共同倍率。结果是有理数字符串对。共同模型
384 项均覆盖，排零从 128 增至 331。独立模型 256 项覆盖，排零
从 64 增至 150，另 128 项未决。均未见错误判号。改善也包含
从统一算子界改为已知态预算的贡献。

### Gain and query uncertainty together / 增益与查询不确定度联合传播

The same `coherence`, `coherence_radius` and `arm_amplitudes`
options as segmented() are accepted by gain_predictions(). The
quadratic bounds use normalized gain intervals and the final scalar
interval is divided by the common scale once. Probe gain errors and
query arm variations may occur together.

Run `python benchmarks/jones_gain_query.py <shutter.jsonl`.
At field half-width 1/32 and mean coherence radius 1/1024,
384/384 intervals cover the nine sampled amplitude pairs and their
phase extrema. Of these, 316 exclude zero. Locking the query at its
nominal amplitude and disk center misses all 288 force, torque and
net power cases and loses a possible opposite force sign 16 times.
These budgets require independent justification for any instrument.

将相干圆盘和场幅区间参数传给 gain_predictions()。在归一化的
探针增益区间上求二次式范围，最后只除一次共同倍率。九对幅值
采样及其相位极值全部覆盖，384 项中 316 项排零。锁死查询态后
前三量 288 项全漏，16 项可能反号的轴力被漏掉。预算均为假定。

### Unequal reference powers / 不同参考功率

For gain_intervals() and gain_predictions(), `power_ratio` may
also be a list or tuple of one known value in [0, 1) per anchor.
Interpolate the products of power and gain. At zero power the
optical term vanishes while the additive drift remains.

Run `python benchmarks/jones_gain_ratio.py <shutter.jsonl` for
the independent ±7% signal gain study. The original ratio 0.875
and switching only the last anchor to zero each leave 32 matrices
unresolved under local interpolation. Changing only the first ratio
to 0.5, only the first to zero, or all to zero covers 32/32 matrices
and 64/64 queries each. The known-state calculation excludes zero
16, 24 and 55 times respectively. This assumes unchanged drift
and noise budgets even in the dark.

各锚点可指定不同的已知功率比，按功率比乘增益后插值。
独立增益 ±7% 时，全用 0.875 或只将最后一个锚点置零，局部插值
各有 32 个矩阵未决。仅首项降至 0.5、仅首项置零、全置零各覆盖
全部矩阵及 64 项留出，已知态分别排零 16、24、55 项。暗态仍用
同一漂移及读数预算，这是假设。

### Nonlocal anchors / 非局部参考

Pass `all_pairs=True` to gain_intervals() or gain_predictions().
Every pair of anchor times bracketing a probe supplies a necessary
interval with its own curvature allowance. Intersect these intervals.
The first probe uses only pairs with nonsingular denominators.
The returned denominator still describes the local pair. If no pair
resolves the first reading, the result is unresolved. A disjoint
intersection is incompatible. Overlap cannot prove joint feasibility.
Pair enumeration costs quadratically in the anchor count.

Run `python benchmarks/jones_gain_ratio.py --all <shutter.jsonl`.
With only the final anchor dark, all 32 previously unresolved
matrices are now covered, including both queries per matrix.
Known-state zero exclusions are 16 for last dark, 24 for first
half, 42 for first dark and 55 for all dark. There are no conflicts
or incorrect signs in these synthetic rows. All 32 original equal
power schedules remain unresolved.

取全部跨越探针时刻的参考对，各按对应跨度计曲率误差，逐项
求交。首项只用可除的参考对，输出分母仍为局部对。空交集可
报冲突，有交集不能保证联合可行。只把末次参考置暗时，原先
未决的 32 个矩阵及各自两个查询均得到覆盖。末次置暗、首次
半功率、首次置暗、全部置暗分别排零 16、24、42、55 项。原先
全部同功率的 32 个矩阵仍未决。

### What the unresolved denominator can hide / 分母未决的反例

For a single Hermitian response with an unrestricted additive
baseline, use `gain_witness` in jones_probe. Let y, z be primary and
anchor readings, r the reference power ratio, F a proposed first
signal and q a dimensionless product. Use constant offset −qF,
primary gain q + y₀/F and anchor gains (q + zⱼ/F)/r. The required
ideal signals are (yᵢ + qF)/(q + y₀/F). All sixteen signals can
be represented by a Hermitian matrix. The returned signed_lower
bounds its smallest eigenvalue after multiplication by sign(F)
using diagonal dominance. Inputs are treated as exact rational
values. A failed construction is unresolved.

For gain half-width δ the strict common product interval
1−δ < q < r(1+δ) is nonempty if δ > (1−r)/(1+r). For r=7/8 this
threshold is 1/15. Inside it the construction works for sufficiently
large |F|. It uses zero noise and zero curvature. An independent
absolute baseline limit could rule it out.

Run `python benchmarks/jones_gain_witness.py <shutter.jsonl`.
At δ=0.07 and q=0.933 the 32 equal-power unresolved cases admit
48 checked constructions. Force and torque each have both signs on
both held states. Power uses only the positive branch. These separate
witnesses impose neither a common gain across quantities nor optical
realizability, energy constraints or any material model.

单量 Hermitian 反演若允许任意常偏，将首信号设为 F，常偏取
−qF，主增益与各锚点增益按上式即可复现读数。功率比 7/8、
增益半宽大于 1/15 时存在严格内部的 q。原 32 个未决案例构造
48 个解，轴力和转矩在两留出态均可反号，功率只取正分支。
各量分开构造，未施加共同增益、能量约束或材料模型，不能据此
声称存在对应的真实光学器件。

### Shared gains across observables / 四量共用增益

Run `python benchmarks/jones_shared_gain.py <shutter.jsonl`.
Starting from the synthetic schedule, multiply each first ideal
signal by λ and subtract q(λ−1) times its original value from that
channel's additive baseline. Replace the first main gain g by
(g + q(λ−1))/λ and every anchor gain h by (h + q(λ−1)/r)/λ.
Adjust the other fifteen signals to keep the measured values fixed.
The gains are shared across all four channels. Their additive
baselines may differ. This preserves the curvature and noise bounds.

At λ = 1, 2, 100 and 10000 all eight schedules fit the observed
readings with both power matrices positive semidefinite. Use
`nonnegative_response(signals=ideal)` for an exact rational
Schur-complement check on sixteen ideal signals. Against λ = 1,
each other factor reverses 8 of 16 held axial signs and none of
the torque signs. No sign is indeterminate at these sampled factors.
The absence of a torque reversal here does not prove identification.
Positivity alone does not enforce energy conservation or Maxwell's
equations. No absolute bound on the additive offsets is imposed.

四量共用增益，各自允许常偏。将首信号乘 λ，按上式同时改变
首探针和锚点增益，保持曲率和噪声预算。四个 λ 下八组读数均
相容，两个功率矩阵经有理数 Schur 补检验均半正定。相对 λ=1，
其余三档各有 8/16 个留出轴力反号，转矩未见反号。未证明转矩
可辨识，未施加绝对偏移上界、能量守恒或 Maxwell 可实现性。

### Independent background interval / 独立背景区间

Pass `first_background=(low, high)` to either gain calculation to
bound the additive drift at the center of the first full-power probe
(index zero, regardless of time order). The first reading then bounds
its ideal signal directly after subtraction and division by its
positive gain interval. A disjoint intersection with the anchor
bounds gives an incompatibility. The original reading error still
needs the finite exposure allowance.

Run `python benchmarks/jones_gain_ratio.py --background <shutter.jsonl`
and repeat with `--all`. On the 32 previously unresolved equal-ratio
cases, assume a separate background interval centered at 37e, with
e the nominal reading error before exposure adjustment. At half-widths
of 1, 100, 10000 and 1000000 times e each method covers every matrix
and all 64 held values. Known-state zero exclusions are 34, 32, 32, 6
locally and 42, 40, 40, 16 across all pairs. No false signs occur.
These assumed intervals do not follow from the measurements.

在首个主探针的门中心给出独立背景区间，可直接用该项约束信号。
若与参考界不相交则报冲突。假定背景半宽为基础误差的 1、100、
10000、1000000 倍，原先未决的 32 个矩阵和 64 个留出各档均覆盖。
局部插值各排零 34、32、32、6 项，全部参考对各为 42、40、40、
16 项。没有反号。该背景界不能由原读数直接推出。

### Background derivative / 背景变化率

A separate `first_slope=(low, high)` bound in reading units per
second propagates first_background to all main and anchor times.
Allow for curvature K by adding K Δt²/2 in both directions at each
center. A zero-power anchor can now reject the background directly.
Bounds on each average exposure still require the shutter allowance.

Run `python benchmarks/jones_gain_ratio.py --slope <shutter.jsonl`.
With local interpolation, adding a slope bound centered at 6e per
second and half-width e per second gives 48, 44, 44 and 20 known-state
zero exclusions for the preceding four background widths. At 100e per
second the counts are 46, 44, 44 and 20. All eight variants cover 32/32
matrices and 64/64 held values each, without a sign reversal. Both
the slope and the absolute reading are independent assumptions.

另给首时刻背景变化率区间，以曲率余量 K Δt²/2 推到每一门中心，
暗参考可直接排除矛盾。沿用四档绝对背景区间，斜率半宽每秒 e
时已知态各排零 48、44、44、20 项，每秒 100e 时各排零 46、44、
44、20 项。各档矩阵和留出全部覆盖。两类硬界均是假设。

### Lower bounds from nonnegative power / 非负功率的下界

When the response is nonnegative for every polarization, use
`positive_lower(intervals=out["intervals"], squared_norm=2, vector=v)`
on a bounded gain_intervals result. Do not assume this for signed
force or torque. For any vector w and nonnegative t the response at
v is at least its value minus t times the response at w. Minimize
this difference over the sixteen ideal reading intervals. Along a
fixed direction, the lower bound is piecewise linear in t. Check the
positive breakpoints using rational arithmetic. A numerical eigenvector
only proposes w. The cuts record each represented direction and weight.
A strictly negative upper bound for any w proves incompatibility.
Otherwise the lower bound is conditional on feasibility.

Run `python benchmarks/jones_positive.py <shutter.jsonl`. Initially
6/128 sideband powers exclude zero. After one cut the count is 8
using lower endpoints at zero weight, 12 using midpoints. After four
steps both give 14. Net power stays at 112/128. All lower bounds are
consistent with the held values and tolerance. The search may stall
on a face of tied optima. In the analytic test a zero diagonal forces
its whole row to vanish. Lower endpoints still give zero for an exact
unit response, while the midpoint selection gives a positive bound.

只对任意偏振下均非负的功率使用。减去任意方向功率的非负倍数，
再求读数区间上的最小值。特征向量只建议方向，有理数复核折点。
不能据搜索停滞断言可行。侧带排零由 6/128 增至 14/128，净功率
仍为 112/128。零权项若固定取下端，解析例中真量为 1 而算法
停在 0。取中点可改善该例，未保证一般最优。

### Joint nonnegative directions / 多方向联合约束

With SciPy installed, pass `joint=True, steps=12` to positive_lower().
Each iteration proposes a direction from the smallest eigenvalue of
a trial matrix. A linear program chooses weights for all directions
seen so far. The code clips the weights to nonnegative values and
evaluates the resulting lower bound using rational arithmetic on
the original intervals. Neither an LP failure nor finding no negative
eigenvalue numerically proves feasibility or optimality.

Run `python benchmarks/jones_positive.py --joint <shutter.jsonl`.
The sideband count rises from 6 to 14 after four steps and 19 after
twelve, out of 128. Net power stays at 112/128. Across all 256 queries
147 runs reached the step limit and 109 stopped at a numerically
nonnegative trial spectrum. All returned bounds cover the reference
within tolerance. Different LP tie choices can change the cut sequence.

用线性规划为已有方向联合选权，截去负权重，再用原始区间和有理数
复算。侧带排零由 6/128 增至四轮 14/128、十二轮 19/128。净功率
仍为 112/128。147 项触及轮数上限，109 项数值上未见负特征值。
求解器对并列解的选择可影响路径，未证明可行性或最优性。

### Replaying a lower bound / 独立复核下界

```sh
python benchmarks/jones_positive.py --joint >bounds.jsonl <shutter.jsonl
python -I benchmarks/jones_certificate.py <bounds.jsonl
python -I tests/jones_certificate.py
```

Only the first command needs numerical packages. The remainder
uses `os_photonics.jones_certificate.verify(**row["certificate"])`.
Inputs include the sixteen rational signal intervals, squared probe
norm, query and cut directions as four [real, imaginary] pairs each,
nonnegative weights and the claimed lower bound. Preserve floating
directions on JSON round trips. The verifier builds the signed sum
of outer products and evaluates its trace against each reading basis
matrix. It checks the bound conditional on PSD and the supplied
intervals. It cannot verify their origin or physical feasibility.

All 256 joint certificates replay. Increasing each claimed lower bound
by its observable's numerical tolerance gives 256 insufficient proofs.
A stronger bound might still exist with other supporting directions.

复核只需标准库。先合成外积矩阵，再对每个单位读数重建响应求迹。
保留 JSON 浮点方向的原精度。256 个证书全部复核，逐项把声明下界
抬高原数值容差后，原证书均不足。结果只在给定区间与功率半正定
假设下成立，不能证明数据来源、物理可行性或下界最优。
