# Band-average transmission / 宽带平均透射

```python
from os_photonics import solve
request = solve({"task": "examples"})["bandbound"]
result = solve(request)["result"]
print(result["status"], result["mean_T"], result["midpoint_T"])
```

At one angle and polarization, bound the integral of T over vacuum
wavelength divided by the interval width. Use transparent constants
or linear tables, no extrapolation. Split at every material knot.
Between knots each index lies between its endpoints. Bound the
longitudinal wavenumber, admittance and round-trip phase independently,
then apply the [reflection disk](anglebound.md) recursion. A segment
whose index ranges cannot establish propagation gets [0,1]. Exact
sampled cutoffs can still raise a film error. The widest weighted
contributions are bisected until the width of mean_T meets tolerance
or max_intervals is reached. Both mean_T and midpoint_T refer to the
uniform wavelength measure. Midpoint_T is a quadrature estimate,
not a bound on spectral ripple. No directed floating-point rounding.

仅适用于固定角度和偏振，按真空波长等权连续积分。所有材料折点均为
子区间边界。通过各折射率的端点范围保守传播纵向波数、导纳与相位，
再用复圆盘包络反射。误差指标为平均透射率上下界之差。预算不足时
保留未解决状态和区间。不能代替实际光源和探测器的光谱权重。

运行 `python examples/recipe_challenge.py`。重新设计的二向色镜在
标称厚度、45° 和 550–900 nm 下，s 平均透射约为 0.642–0.661，
p 约为 0.866–0.883。等功率非偏振平均可超过 0.70，单独 s 不能满足
同一目标。这一比较固定角度与膜厚，不覆盖整个工艺包络。

## Receiver weighting / 光电子计数

Optional receiver.power_W_nm and receiver.quantum_efficiency each
require a source and rows of [vacuum nm, value]. Give W per nm in
this polarization and electrons per photon (0–1) respectively. Both
curves must cover the band. The union of their knots splits the grid.
Integrate Pλ QE λ/(hc) in each panel with a two-point Gauss rule,
exact for the resulting cubic with linear input tables. Multiply
by transmission extrema to bracket transmitted_e_s. mean_T now
uses this electron weight. An identically dark baseline is rejected.
For different polarizations or directions sum the rates before
dividing by the sum of the unfiltered rates. No noise or saturation.

可选光源谱密度按当前偏振给定，单位 W/nm。量子效率为每个入射光子
产生的平均电子数，限 0–1。两者均需来源和完整波段，不外推。分段
线性插值后，按光电子数积分。脚本中的合成短波偏重光源每偏振
325 pW，两偏振合计约 8.42–8.68 亿电子每秒。相对无膜系的探测率
约 63.4%–65.4%，低于等波长平均所得的 70% 目标。未含噪声与饱和。

## Finite plate / 有限基底

Both anglebound and bandbound accept a [backside](backside.md) stack
including substrate_thickness_nm, coherence μ and optional back_layers
and exit_n. All media must be transparent and matched attenuation zero.
The common coating thickness scale affects both coatings but leaves
substrate thickness unchanged. Omit rear fields for a semi-infinite exit.

Let F and B be front and rear power reflectances for propagating ports.
Reciprocity and losslessness give the same F seen from either side.
At μ = 0 the transmission (1−F)(1−B)/(1−FB) decreases in each argument.
For the wrapped-Cauchy phase law the ratio to this incoherent value is
a Poisson kernel at radius g = μ√(FB), between (1−g)/(1+g) and its
reciprocal. We use the largest enclosed g and allow **every** phase
in each interval. Direct evaluations still use the actual thickness.
Enclosures may therefore stay unresolved at arbitrarily small steps
for a coherent plate. Expect conservative bounds near high finesse.

前后膜均须透明。基底厚度不随工艺比例改变。给出相干度时，直接样点
使用实际基底相位，包络则允许任意往返相位。即使无限细分也可能无法
判定相干条纹。不能把无法判定当作不合格。

`python examples/detector_redesign.py` 复查 32 层候选。合成厚档前膜、
固定 45°、1 mm 基底、完全非相干往返时，裸背面相对探测率约
0.716–0.735，另加假设的 n=1.25、145 nm 后膜约 0.743–0.759。
后膜是独立的假设材料，不在前膜的制造约束内。脚本另对两种背面处理
复查激发光上限，此时前后膜同比例变动，仍按完全非相干返回计算。

## Process and angular ranges / 工艺和角度范围

Reflection disks also enclose angle_range_deg (signed, including angle_deg),
scale_range (positive common thickness multiplier) and layer_radius_nm
(independent additive half widths in front then rear order). These intervals
may be degenerate. The substrate thickness stays fixed. midpoint_T samples
the given angle, central scale and zero additive errors. Use mean_T for
decisions. Each spectral interval permits different process extremes, so
a shared physical batch may vary less. Refining wavelength alone cannot
eliminate this relaxation. status describes the requested interval width,
not whether a particular threshold has been passed.

示例见 [multiangle.py](../examples/multiangle.py)。在 1.0099–1.01 倍厚度、
每层另有独立 ±0.05 nm 偏差、完全非相干基底、等权 s/p 条件下，
45–45.01° 的探测器加权透射下界高于 0.70。40–40.01° 的区间跨越
0.70，不能判定。两个小区间均不能代表完整光锥或全工艺范围。

## Shared physical layer offsets / 同一片膜的厚度误差

Use method `affine` for a single plate or front stack with the transparent
reflection assumptions. The returned lower mean includes shared_gain.
The default reflection method lets each wavelength choose every offset
afresh. Here the same signed additive errors act across the spectrum.

For phase 4π(d f+r u) q/λ, with common scale f, offset variable |u|≤1
and radius r, extract two terms whose coefficients are certain:

* 4π r q_min u/λ_max, shared over the band through u.
* 4π (d−r/f_min) q_min f/λ, shared across layers at one wavelength.

The remaining phase increases with u, f, q and inverse wavelength, so
subtract the two extracted half widths from the total half width. Propagate
first variations of the complex reflection and a disk for nonlinear terms.
For a rotation perturbation h use |exp(ih)−1−ih|≤h²/2. For an interface
F(z)=(z+t)/(1+tz) use the exact increment F′(z)e/(1+t e/(1+t z)).
Uncertain log admittance adds a bounded real hyperbolic shift. Accumulate
power sensitivities backwards, combining the common f/λ coefficient before
taking its absolute value. Fall back to the ordinary disk near a pole.

If the affine upper reflectance survives clipping, the lower transmission
can be improved by Σ(|c_i|−c_i u_i). For an incoherent substrate use
−∂T/∂F ≥ (1−B_max)² and exchange F,B for the rear. For coherent returns
omit that correction. Integrate the signed coefficients first, then minimize
over u. Independent s,p solves still permit separate worst offsets.
Roundoff cushions use floating point, not directed interval arithmetic.

合成示例在 40–40.001°、1.00999–1.01 倍、37 层各自 ±0.05 nm
时检查下限；不代表全角域和全部工艺范围。shared_gain 是保留各层跨波长关联
后下限的提高量，不能把它再次加到 mean_T。若各波长来自不同片或不同沉积区域，
这种关联假设可能不成立，应使用默认方法。

## Common specimen under mixed illumination / 同片混合照明

```python
from os_photonics import solve
case = dict(task="bandbound", method="affine", range_nm=[599.99, 600.01],
            stack=dict(substrate_n=1, layers=[dict(n=1.6, thickness_nm=415)]),
            layer_radius_nm=[.5], max_intervals=3,
            channels=[dict(angle_deg=a, polarization="s", weight=1) for a in (0, 60)])
print(solve(case)["result"]["mean_T"])
```

Use channels instead of a top-level angle and polarization. Each has
a positive weight normalized over the list and can have angle_range_deg.
At most 32 channels and 32768 total allocated intervals. Powers and
electron rates on each row already include its fraction. This requires
incoherent summation with identical spectral density shapes and the same
layer errors at every angle. Separate illuminated patches may violate
this assumption.

For channel j, let Cji be the integrated signed coefficient of layer i
and fj its power fraction. Add Σi(Σj fj |Cji| − |Σj fj Cji|) to the
independent lower bound after a numerical cushion. Each channel can use
its own adaptive wavelength mesh. This tightens only the lower bound.
The reported channel_gain is already included in mean_T.

合成例中两束光穿过同一位置的 415 nm 膜层。两束各自选择最不利厚度
得到下界 0.857868，保留共同厚度后提高至 0.859495，足以越过 0.859。
tests/bandbound.cjs 用空气两侧的 Airy 公式独立核对厚度网格。
不同区域的膜厚若可独立变化，请分别计算。角度和偏振混合只适用于
非相干功率相加，不计焦斑干涉。

## Distinct footprints / 不同光斑

```python
case["channels"] = [dict(c, xy_mm=[j,0], radius_mm=.125)
                    for j,c in enumerate(case["channels"])]
for slope in (.2, .4, .8):
    print(solve(dict(case, layer_slope_nm_per_mm=[slope]))["result"]["mean_T"])
```

Use a common coating plane in mm. Each disk encloses that channel on
every layer, including lateral walkoff. Its radius defaults to zero.
Require an independent gradient magnitude limit per residual layer
departure, in coating order without the substrate, plus layer_radius_nm.
The scale multiplier must be common across the part. Each illuminated
point must receive the same normalized spectrum, with no wavelength
dependent footprint. Use separate single-channel bounds if this fails.

For opposite layer coefficients of equal weighted magnitude m, their
combined worst-case loss of 2m reduces to at most m min(2,gD/r).
Here D is center distance plus both spot radii, g is the layer slope
limit and r its thickness tolerance. Match fractional coefficients once
each, nearest first. This gives a valid improvement without promising
an optimal matching. A zero tolerance needs no correction.

两个半径 0.125 mm 的光斑中心相距 1 mm，最远相隔 1.25 mm。
厚度残差相对同一全片尺度定义。梯度限 0.2、0.4、0.8 nm/mm 时，
透射下界分别为 0.859088、0.858682、0.857868。最后一种允许两个
光斑处的误差达到相反端点。梯度限需独立证据，不能由光斑位置推断。

## Unknown spectral allocation / 只知全带偏振占比

```python
from os_photonics import solve
case = dict(task="bandbound", method="affine", angle_deg=60,
            stack=dict(substrate_n=1, layers=[dict(n=2, thickness_nm=200)]),
            range_nm=[500,800], p_measure_fraction=[.5,.5],
            tolerance=.001, max_intervals=128)
r = solve(case)["result"]
print(r["mean_T"], r["constant_split_T"])
```

In place of polarization or channels specify p_measure_fraction=[lo,hi].
It bounds the p fraction **before the coating** in uniform nm measure
or, with a receiver, unfiltered electron-rate measure. The latter needs
the same QE weighting as the reference. A broadband power ratio alone
does not generally supply this number. The total incident spectrum stays
fixed while its polarization may change arbitrarily with wavelength.

Overlay independently refined meshes in cumulative spectral weight.
For the lower envelope, start with s everywhere. Allocate p to the
smallest differences of p minus s lower bounds first, filling at least
lo and adding negative costs up to hi. Reverse the sort on upper
bounds for the upper envelope. Transferring any mass from a more
expensive to a cheaper bin cannot increase cost. Split a bin if needed.
Use raw per-panel bounds, dropping cross-wavelength manufacturing
correlations. The comparison constant_split_T requires a fixed split.
The reported interval can remain wide under refinement.

上例全带均匀光谱。若每一波长都是 s、p 等功率，透射区间约
[0.83812,0.84223]。只知道全带 p 占一半，区间扩大到
[0.72235,0.95810]。独立 Airy 积分将 500–650 nm 分给 s、
650–800 nm 分给 p 得 0.72440，对调后得 0.95605。
误差来自偏振分配信息不足及区间离散。加密网格不能替代分谱测量。
有探测器时占比按无膜参考电子率加权，不能直接代入宽带光功率比例。

### Planning spectral checks / 规划分谱校验

With p_measure_fraction supply up to 255 increasing interior
p_probe_edges_nm. They become mandatory mesh boundaries. The global
mean_T still uses only the global constraint. Each nonzero-weight window
reports its fraction of the original measure, its own split_support
and if_local_fraction_T. The last interval assumes **additional** evidence
that the stated fraction bounds hold within this window. Do not average
these conditional results on the strength of a broadband measurement.
Intervals with zero reference measure contribute nothing.

For example, set edges [575,650,725] in the 500–800 nm case. The
global lower bound remains below 0.73. With p=0.5 independently known
in each window, the weighted lower bound exceeds 0.805. Neither result
requires p to be constant within a window.

以相同光学网格比较补测方案。运行
`python examples/multiangle.py --export envelope.json`，最后一个角区间
以 64 个等宽细窗为基础，依次假设 1、2、4、8、16、32、64 个波段各自
都有 p 参考电子率占比 0.5 或 0.5±0.05 的独立保证。每个波段先以相同
乘子按电子率权重相加，再取最强下界，最后求各波段之和。打印的
dyadic_lower 是假设取得这些证据后的下界，不能由全带读数推出。
权重为零的细窗不参与，仪器带宽和测量串扰仍需独立校验。

### Unequal measurement windows / 非等宽测量方案

After the preceding export run `python examples/window_plan.py envelope.json`
with the Python standard library. At 49.5–50° the exporter retains 64
equal-width cells. The planner checks contiguous, full-coverage partitions.
For each band it sums the dual lines across its cells before maximizing.
For each band count and right endpoint, try all permitted last cuts,
adding the new contribution to the best preceding partition. Compare
against exhaustive enumeration with direct allocation on eight toy cells.

The example permits up to eight analyzer bands. Each must be at least
10 nm wide and cover at least 1% of the unfiltered reference electron
rate. The result maximizes the conditional bound on that grid for the
specified local fraction limits. It does not optimize a physical
spectrometer, simulate filter roll-off or establish the assumed precision.

以合成二向色镜的 49.5–50° 角区间为例，用动态规划选择连续分段。
每段至少 10 nm 且占参考电子率至少 1%。表中 conditional_floor 以各段
分别取得指定精度为条件。若实测比例不落在假设范围，不能沿用该值。
程序验证 8 格小例的所有切分与直接排序积分，并拒绝缺测或不连续的网格。

### Simultaneous count intervals / 同时计数界限

The same window_plan.py example accepts counts in plan() instead of
center and error. Supply source, alpha, model="ideal_split_poisson",
profile_matched=true, fixed_exposure=true, and bins in exact wavelength
order with range_nm, p_e and s_e (nonnegative integers), saturated=false.
Require independent ideal Poisson splitting into two reference ports,
matched electron response, no dark/read noise or leakage, and the same
known total spectral profile as the exported reference. These are
physical assumptions, not properties inferred from the count ratio.

Conditioning on the total K in any fixed interval gives a binomial p
count. Use the two-sided Hoeffding radius
sqrt(log(n(n+1)/alpha)/(2K)), or [0,1] if K=0. Union over all n(n+1)/2
candidate intervals before choosing the cuts. With the optical bounds
and profile taken as given, the confidence_floor values have simultaneous
coverage at least 1−alpha for that single exposure. This does not cover
selection across repeated exposures, adaptive stopping, uncertain
spectral registration or an unknown total spectrum.

先固定曝光，在 n 个原始谱格上同时计数，再允许根据读数选择合并方式。
联合界覆盖所有连续区间，避免只给最终选出的几个波段计算置信度。
脚本用三组彼此独立的假设曝光量演示，输入取理想期望值四舍五入。
不是随机样本或实测，也没有保证增加计数一定让某一次的下界变高。

## Forward prediction through a calibrated slit / 仪器响应与候选膜系

Run `python examples/slit_candidates.py` after installation. The input
response_weight accepts the same nominal source and rows as a
[calibrated slit](slitbound.md). Match range_nm to the whole profile.
The effective weights already include illumination, optics and detector,
so omit receiver. Apply shape allowances separately to observations via
slitbound.calibration.effective. Compare those enlarged intervals to
forward predictions using the **nominal** shape. Do not reapply a shape
allowance to both sides. Use the retained enclosure even when the
requested width has not been reached.

Both air films have exact T=1 at 600 nm (n=2, d=150 or 300 nm).
A narrow triangular reading with half-width 1 nm and absolute error
0.0001 retains both. A calibrated 60 nm half-width at the same center
gives predicted means near 0.991 and 0.967. Adding 0.03 of profile
distance allowance prevents exclusion. The withheld 550 nm reading
with half-width 2 nm probes the retained candidate independently.

在同一中心波长更换标定狭缝，可利用带内曲率区分两个候选。脚本先以
独立 Airy 积分生成配对均值 CSV，再按有效响应权重做连续积分包络。
只用 600 nm 两个响应筛选，550 nm 读数始终留出。150 nm 与 300 nm
膜层留出预测分别约 0.95725 和 0.85879。标定距离扩大后只能说两者
均未排除，不保证每个候选与所有观测联合可行。

## Joint wavelength variation with loss / 有损光谱的共同波长变量

Use method="taylor" at a specified angle, one polarization,
constant transparent half spaces and propagating exit.
No rear return. Inside the stack use constant or piecewise-linear n,k.
Split at all material and weight knots. The intervals keep pointwise
min,max separately from average, the local weighted transmission
enclosure used to compute mean_T.

On a panel set λ=mid+halfwidth·u, −1≤u≤1. Represent a complex value as
a+b u+E, |E|≤e. Keep the same u through all admittances and film phases.
For a second value x+y u+F, |F|≤f, multiplication discards terms of
magnitude at most |a|f+|x|e+(|b|+e)(|y|+f). For division first match
constant and linear coefficients c,d, then divide the residual bound
e+|c|f+|d|(|y|+f) by |x|−|y|−f. Fall back to passive [0,1] when
denominators or square roots cannot be separated from zero.

For the outgoing root the straight path from center to the actual
argument stays in the closed upper half plane. With r=|b|+e<|a|,
the quadratic remainder is at most r²/(8(|a|−r)^(3/2)) in addition
to e/(2√|a|). Forward propagation exp(iφ) has first and second
derivatives bounded by one on the passive segment. Finally take the
modulus squared and real flux factor. A three-point Gauss rule
integrates the linear transmission term against the at-most-cubic
spectral density. Keep the full remainder even on symmetric panels.
Floating-point cushions are empirical, without directed rounding.

安装后运行 `python examples/oxide_refine.py`。固定 16 层、50°、
标称厚度，每偏振最多 256 个区间。相同谱密度与量子效率下，
普通复圆盘法得到非偏振通量比约 [0.64384,0.76198]，保留共同波长
一阶项得到 [0.70060,0.70257]。点值的上下界和区间平均界分开记录。
这只限制指定分段线性材料模型下的光谱积分，不覆盖温度、角度、
制造、消光数据误差或实物表现。详见[输入来源](oxide_transfer.md)。

### Common thickness scale with absorbing layers

Taylor mode also accepts scale_range and layer_radius_nm as defined above.
Each physical thickness is d·(midscale + halfspan·v) + δ, |v|≤1,
|δ|≤radius, in nm. The same v applies to every layer and wavelength.
Carry a second complex coefficient for v and use the sum of the two
coefficient magnitudes in the remainder estimates above. Independent
additive offsets enter the remainder. For each panel save the weighted
center, signed scale coefficient and remainder internally. Sum these
over wavelength before taking the absolute value of the scale term,
then intersect with the sum of passivity-clipped panel averages.
An optional angle_range_deg encloses a signed interval of external
angles per channel including angle_deg. Enclose n_inc² sin²(angle)
using endpoints and zero if crossed. A third normalized variable for
that squared transverse index enters every root, interface, phase
and flux normalization. Include the magnitude of this coefficient
in every linear norm in the remainder rules. Sum the angular term
before taking its absolute value within a channel. Allow independent
angles between channels. A single angle applies throughout each
spectrum. The whole exit range must propagate. Subdivide wide ranges
externally if the enclosures are too broad.

50° p 光的合成算例中，同时允许 ±0.1% 共同厚度偏差及 ±0.1°
角偏差，前四层吸收下界 7.32% 仍超过其余层上界 6.67%。
放宽到 ±0.3° 时两段外界重叠，无法仅凭这些界判断次序反转。

上述 50° 样例中，假设仅有共同厚度比例偏差。±0.01% 时下界约为
0.70011，±0.1% 时区间约为 [0.69454,0.70864]。两次计算都没有达到
指定的 0.0001 区间宽度目标，故保留 unresolved。第二个区间跨越
0.70，需另查具体偏差点才能判失败。此处没有测量或估计生产公差。

### Incoherent angular mixtures with Taylor bounds

Use channels with method="taylor" for discrete angles, each with a
fixed polarization and positive incident weight. Leave out the top-level
angle and polarization. As in affine mode, use a common spectral shape
and receiver. A single thickness scale applies across the entire beam.
Sum the signed scale term over the angular mixture before taking its
absolute value and intersect with [independent_lower,independent_upper].
Only affine mode accepts spatial slopes. Channel weights do not model
coherent interference or wavelength-dependent angular distributions.

0° 与 60° 等功率 s 光，空气中 150 nm 单层 n=2，549–551 nm 平均。
共同厚度偏差 ±0.3% 时两通道的透射斜率相反。解析 Airy 积分抽查
七个偏差点，保留共同偏差后上下界各收紧约 0.00264。

`python examples/oxide_refine.py` 另将 50° 的 s、p 等权合并，固定
厚度比例 1.001，加密到每偏振 384 区间得到 [0.69865,0.69948]
（向外取整）。宽度仍未达到 0.0001，但整个区间低于 0.70，
足以否定该模型在 ±0.1% 范围内处处满足要求的假设。

### Reflection and absorption / 反射与吸收

Taylor mode accepts quantity="R" or "A" with explicit polarizations,
including discrete channels. Read mean_R or mean_A and midpoint_R or
midpoint_A. Interval averages and samples refer to that same quantity.
R can use a receiver and returns reflected_e_s. For A use uniform incident
power per nm or supply response_weight proportional to the incident
spectral power density. Multiply the dimensionless mean_A by incident W.
A rejects receiver weighting. It includes all front layers together.
The transparent substrate has no return path or dissipation.

For A combine 1−R−T at the coefficient level before taking magnitudes.
The two remainder radii add. The separate extrema of R,T,A need not
occur at one wavelength or manufacturing condition.

安装运行 `python examples/oxide_refine.py`。531–533 nm 等功率谱、
50° p 光、共同厚度偏差 ±0.1%，独立特征矩阵积分抽查三组厚度。
反射约 72.0%–73.2%，透射约 12.9%–13.6%，总吸收约 13.9%–14.5%。
若入射为 1 mW，对应约 139–145 µW 被吸收。未透射部分包含反射，
不能直接作为热源。这里未给出吸收的空间分布或热转换效率。

### Absorbing substack / 分段吸收

With quantity="A", pass layer_span=[i,j] for layers i through j−1,
numbered from zero at the illuminated side. Without it the result
still covers the whole coating. At cut k use the forward and reflected
tangential fields F and B just before interface k, and admittance Y
on that side. Compute Re[(F+B) conj(Y(F−B))]/Re(Y_incident).
Subtract the two cut fluxes as correlated expansions. Omitting the
interference term can give an incorrect split inside an absorbing film.
The sum of separate segment intervals can be wider than the total.
Keep the total as a simultaneous constraint on any thermal transfer.

同一 1 mW 入射算例，指定 [0,4] 和 [4,16]，前四层吸收约
76.5–82.0 µW，余下十二层约 60.3–64.6 µW。用出射端逆推的
特征矩阵抽查分界通量。分界面随膜厚移动，切分按层号定义，
没有固定实验室坐标或层内体积功率密度信息。

### Transfer to a homogeneous thermal column / 热深度范围

`os_photonics.depth.depth_bounds(thickness_m, power_W, total_W, scale_range)`
takes nominal segment lengths, per-segment [low,high] absorbed powers
and an independent total power interval, listed from illuminated face
to backing. The positive scale multiplies every thickness. Use full
coverage, mutually disjoint segments, and nonnegative absorbed powers.
Distances z in metres start at the backing. Given only these intervals,
the minimum first moment places power at the shallower z edge of each
segment, chooses the smallest compatible total, and fills the nearest
segments first. Reverse for the maximum. Exchanging any two allocations
against that order cannot improve the extremum. Correlations of power
and geometry are relaxed. The resulting endpoint loads generally do
not represent attainable optical fields.

Install this package alongside [OS Physics c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
and run `python examples/film_depth.py`. Assume all absorbed power
thermalizes, a uniform 100 µm square, constant k=1 W/(m K), fixed
300 K backing at z=0 and insulated remaining faces. In this 1D model
the top rise equals the heat first moment divided by k times area.
Map each extremal load to its containing cell. The last cell's
temperature in this uniform stencil reconstructs the surface rise.
The absolute first moment mapping error cannot exceed total power
times half a cell width. Check 4 and 16 cells separately.

沿用上述合成光谱和工艺范围，入射面朝 +z，光向 −z 传播。
把前四层和其余十二层的功率范围与全膜总吸收同时使用。
核对散到环境的总功率和深度一阶矩，报告网格映射温升偏差。
这里的均质热柱没有界面热阻、横向散热、材料热反馈或真实样品参数。

When additional optical bounds cover overlapping groups, supply
`spans=[(i,j,[low_W,high_W]), ...]` with half-open indices on the
**thermal segment list**, which can be coarser than optical layers.
Use the same specimen, illumination, units and normalization throughout.
For cumulative power P from the illuminated side, each bound is
low ≤ P[j]−P[i] ≤ high. The upper and reversed lower inequalities
are directed difference constraints. Shortest paths from P[0]=0 give
the simultaneous largest feasible prefixes. Reversing all arcs gives
the corresponding bounds for −P. A negative cycle rejects inconsistent
inputs. Path arithmetic uses exact ratios of supplied binary floats,
without correcting input or optical roundoff. The moment is monotone
in every prefix because distances to the backing decrease along the list.
Thus these extremal prefixes suffice even with overlapping spans.

分两段时，连续深度给出的表面温升外界约 7.13–15.92 mK。将下界的
极端载荷投到网格单元中心，4 格时偏高 2.061 mK，16 格时偏高
0.459 mK，总功率均守恒。回放另比较八段划分和附加重叠测段。
各测段作为约束使用，不把重叠功率再次加到热源中。

### Optical-constant error / 光学常数误差

Taylor mode accepts `index_error={"source":"synthetic","radii_nk":[[0.001,0.002]]}`
for a single layer. Supply one dimensionless [dn,dk] per coating layer
in illumination order. Bound the absolute real-index and extinction
errors independently at every wavelength. Require n−dn>0 throughout.
Intersect the allowed extinction interval with k≥0. The propagation
bound includes a disk of radius hypot(dn,dk) around each nominal
interpolant. It only uses passivity for actual indices, even when this
disk extends below the real axis. No change to exterior media, fitted
correlations, or assumptions about error smoothness. midpoint values
use the nominal optical constants. Large errors can give [0,1].

在上述 50° p 光、共同膜厚 ±0.1% 示例中，给每层 n 和 k 各加
合成绝对误差 0.00001，前四层吸收下界约 7.06%，仍高于余层
上界约 6.78%。放宽至 0.00005，区间重叠。这里只检查两组
假想输入，未推断临界误差，也未从文献中取得误差条。

### Repeated sample checks / 重复采样检查

For T with transparent propagating layers and reflection or affine
enclosures, a prepared scalar recurrence can check sampled wavelengths
without building internal fields. At each interface multiply transmitted
power by 4Y₁Y₂/(Y₁+Y₂)² divided by the squared feedback denominator.
Compute reflection independently and check R+T. For incoherent plates
combine the two power responses with the geometric return sum, using
lossless reciprocity. Evanescence, near cutoff, large phase, poor
balance or coherent rear feedback use the full solver. The interval
enclosures are unchanged. The sample shortcut alone gives no evidence
for wavelengths between samples.

透明传播层的样本检查使用功率递推。前后表面非相干时可用无损互易性
省去反向重复求解。区间包络保留原计算，样本本身无法保证连续波段。
