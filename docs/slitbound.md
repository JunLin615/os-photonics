# Calibrated spectral responses / 标定光谱响应

```python
from os_photonics import solve
q = solve({"task": "examples"})["slitbound"]
print(solve(q)["result"])
q["readings"][0]["response"]["rows"] = [[530, 1], [534, 1]]
print(solve(q)["result"]["mean_T"])
```

Use one specimen, signed incidence, instrument setup and polarization.
Each target or reading response has a source and rows of [vacuum nm,
nonnegative relative weight]. Normalize each by trapezoidal area,
interpolate linearly and set zero outside, including possible endpoint
jumps. Use the **effective** kernel after source spectrum, throughput
and detector weighting. No assumed smoothness of the passive transmission
T. Use hard absolute error bounds on the normalized readings, allowing
for calibration. Unmodeled wings, wavelength errors and stray light
are omitted. Up to 32 readings, 512 points per curve, 1–20 sweeps
(default 5), with knots × readings × sweeps ≤ 100000.

For any real coefficients c and sign σ=±1 an upper bound on the
signed target integral is

    Σ(cᵢ yᵢ + |cᵢ| eᵢ) + ∫ max(0, σ target − Σ cᵢ responseᵢ) dλ.

The first term follows from each observation interval. The second
uses 0≤T≤1 pointwise. Integrate positive linear segments exactly
including interior roots. Coordinate bisection on [−10000,10000]
looks for a smaller certificate. Return coefficients in ids order
in upper and negative. Floating-point cushions are not directed rounding.
An outer_only result can overstate the range and does not establish
joint feasibility. Crossed bounds detect inconsistency. For rectangular
windows prefer [bandwindows](bandwindows.md) for tight extrema.

The synthetic triangular reading is 0.01 across 530–534 nm. In the
first 0.4 nm the normalized weight is x/4 with x in nm from 530.
Putting T=1 up to x=√0.08 and zero elsewhere realizes the maximum:
x²/8=0.01, target mean x/0.4≈0.707107. Treating the same reading
as uniform would incorrectly limit it to 0.10. An intensity measurement
does not supply phase.

每条读数和目标都需给出带来源的有效响应，按真空波长 nm 分段线性
插值、以积分归一化，区间外取零。相对响应应包含光源谱和探测效率。
仅假设功率透射率在 0 至 1 之间。以读数的线性组合逼近目标，剩余权重
的正部面积给出最坏附加量。返回正负目标的系数，便于独立复核。
有限次坐标搜索不保证最优，未发现矛盾不能证明存在可行谱。

三角响应中心 532 nm、底宽 4 nm 时，带边 530–530.4 nm 的平均透射
上界约 0.707107，且上面的阶跃谱可达到。若误用同宽矩形窗只得 0.10。
误差输入为归一化读数的硬界，未覆盖的拖尾、杂散光和波长漂移须另计。

## Calibration uncertainty / 响应标定误差

```python
q = solve({"task":"examples"})["slitbound"]
q["readings"][0]["response"]["calibration"] = dict(
    source="synthetic", offset_radius_nm=.004, unknown_fraction=.1)
print(solve(q)["result"])
```

Optional calibration on any response or target requires source. For
a nominal unit-area kernel K, a translation of magnitude ≤d nm changes
any passive average by at most d Var(K)/2. Include both endpoint jumps
to zero in the total variation of the function. Add tv, a supplied
total variation **distance** between the translated and actual main
profiles (half the L¹ distance). Clip this padding at one.

Allow up to unknown_fraction h of normalized response in any other
nonnegative kernel. For y in [l,u], the main average lies between
(l−h)/(1−h) and u/(1−h) before padding and clipping. At h=1 it carries
no information. On the target apply the converse mixture bounds.
The reported coefficients act on calibration.effective with the
nominal profiles. Treat uncertainties independently even when the
same spectrometer is used. Do not double-count errors already in
abs_error_T. Additive electronic offsets are not normalized wings.

合成三角响应允许 ±4 pm 平移和 10% 未知响应面积。平移引入的
读数误差界为 0.002，目标上界从 0.707107 增至 0.809664。令未知
部分全落在零透射区，主响应右移 4 pm，阶跃谱截止位置取
530+0.004+√(8×0.01/0.9) nm，读数仍为 0.01，但目标平均值约
0.75536，已经超出未校正范围。tv 表示归一化主响应之间的半 L¹
距离。不能用未知响应面积代替电子零偏。

## Rejecting a satellite lobe / 旁瓣分离

A regularized least-squares fit to the normalized kernel endpoints
supplies an additional starting combination. Keep the better continuum
certificate after coordinate search from both this seed and zero.
The fit itself cannot certify a range.

For disjoint unit-area triangular lobes L and S, let A=(L+3S)/4 and
B=S. Then L=4A−3B. Readings 0.20 and 0.25, each ±0.001, give
[0.043,0.057] for L. Piecewise constant transmissions on the two
supports attain both ends. With a 0.02 response distance allowance
on B the outer range is [0,0.117].

运行 examples/multiangle.py 导出 envelope.json，再执行
`python examples/window_probe.py envelope.json`。合成 36 层器件
50° p，分别对中心 532、532.2 nm、半宽 0.01 nm 的三角响应积分。
目标 0.95L+0.05S 可写为 3.8A−2.8B。两次读数误差各 0.0001，
最坏误差 0.00066。若 B 的响应距离允许 0.003，额外误差可达
0.0084，读数相同也不能据此保证低于 3%。限制只针对这个合成光谱。

## Paired rates and calibrated profiles / 配对计数率与响应曲线

```sh
python -m os_photonics.slits examples/paired_rates.csv examples/slit_weights.csv --kind synthetic --specimen plate --source synthetic --instrument slit --wavelength-unit um --matched | python -m os_photonics
```

Use the exact headers in those two UTF-8 CSV files. The first contains
sample S, open-beam reference R and common dark D mean rates and
absolute error bounds in electrons/s. A pair must be unsaturated,
linear, gain matched, and stationary in source spectrum and intensity.
The --matched declaration asserts those assumptions. The importer
cannot infer them. For each pair independently bound (S−D)/(R−D) by
enumerating the eight corners of the rate box. Require all denominators
positive. The fractional-linear function is monotone or constant along
each coordinate for fixed others, so some corner attains each extreme.
Do not substitute a standard deviation for a hard bound.

The second file supplies the normalized-shape inputs before area
normalization. Provide one id per reading plus target. Use nonnegative
relative weights including the source and detector. All wavelengths
use nm or all use µm. Include known calibration allowances separately
in the prepared JSON when needed. The returned request records the
two file digests and raw paired values with line numbers.

命令可直接从安装入口运行。每一对样品与空光束参考使用相同暗场，
跨对不假设同一暗场。要求暗场扣除后参考下界严格为正，拒绝饱和、
混合入射条件和不匹配的曲线标识。示例中暗场为 1000±100 电子/秒，
按同一暗场取八个端点后，双峰分离的目标区间约为
[0.043849,0.056149]。表中为合成均值和绝对界，未处理计数随机性。

## Common scale ambiguity / 波长与沉积标度的混淆

Run `python examples/slit_candidates.py`. Optional scale_cover specifies
a sourced front stack of constant positive real indices, semi-infinite
substrate, one polarization s or p and fixed angle. Give positive ordered
thickness_scale and wavelength_scale intervals. Every deposited thickness
is multiplied by D. Each indicated vacuum wavelength is multiplied by W.
Normalized line profiles and any local calibration errors are given on
the indicated axis. A linear change of variable absorbs the Jacobian.

Interface admittances are independent of both factors. All layer phases
depend only on D/W, even for oblique incidence. Divide the admissible
ratio into cells (default 32, maximum 512). For each closed cell and
reading enclose mean transmission with [bandbound](bandbound.md), affine
method, max_intervals default 16. Use even a coarse enclosure if the
integration tolerance was missed. A gap greater than 1e−9 beyond the
effective reading excludes the entire cell. Keep the first excluding
reading and its bounds. Merge adjacent survivors and project each back
to both coordinates subject to the original limits. The projections are
correlated through ratio. Overlap cannot demonstrate a feasible specimen.
The passive target result remains separate. No dispersion, rear return,
independent thickness drift or additive wavelength offset in this reduction.

合成例在 150 nm 基础上允许厚度倍率 [0.95,2.05]，波长倍率 [0.99,1.01]。
128 格时窄带保留两段，加入宽带后只剩比值约 [0.99357,1.01123]。
宽带响应允许 0.03 总变差时第二段又无法排除。550 nm 留出未用于筛选。
即使无限细分，D=W 的整条允许线也产生相同响应。需另有波长或厚度标定
才能消除这种退化。本例只使用合成平均计数率。

### Held-out axis / 留出通道的波长轴

Supply a separate scale_cover.probe with source, rows, optional
calibration and axis. For indicated use the same wavelength scale W
and evaluate each retained D/W region. For absolute use a separately
calibrated physical wavelength axis and each projected D interval.
The probe only predicts. It never shrinks the fit. Each region retains
its own probe_T. The ordinary passive target still uses indicated
wavelengths. Use the probe's calibration only for residual uncertainty
on its declared axis.

另设合成工艺先验 D∈[0.98,1.03]，48 格。550 nm 留出与拟合共用
波长标尺时预测约 [0.95172,0.96215]，独立绝对接收通道约
[0.94009,0.97115]。D=W=1.01 的另一片样品能通过原拟合，
其绝对通道读数落在第一段外。若独立证据把拟合波长倍率限制为
1±0.0001，绝对通道区间缩至约 [0.95199,0.96179]。这些是外界，
不保证每个中间值可实现。

### Dispersive calibration boxes / 色散膜系的独立波长标定

Set scale_cover.wavelength_cells to a positive integer to split W
independently of D (cells). This selects bandbound Taylor transmission
for a front stack with constant transparent exterior media. Layers may
use passive constant or piecewise linear complex indices. The tables
must cover each modeled wavelength support. Each retained or rejected
rectangle reports both axes. No ratio reduction applies. A varying W
requires profiles with zero endpoints. For a known scale use [W,W]
and one wavelength cell. The budget counts both axes.

An indicated wavelength x maps to physical wavelength Wx. The effective
weight g(x) dx includes the instrument and source. Its normalized shape
is fixed in indicated coordinates. For a cell [l,h] integrate at
m=(l+h)/2 and extend the zero tails to cover all shifted supports.
In log wavelength the normalized density is x g(x)/area and changes
by translation. The TV distance from the central response is bounded by

    max(log(m/l), log(h/m)) (1 + integral x |g'(x)| dx / area) / 2

by integrating the absolute derivative in log wavelength. Multiply by
the pointwise transmission span across the extended support, then add
the resulting allowance on both sides. Profile calibration describes
residual errors on its own axis. An absolute probe uses W=1.

安装后运行 `python examples/slit_candidates.py`。独立单层多次反射公式
复算合成吸收边，600 nm 三角响应半宽 4 nm。D=W=1 与 D=W=1.0054
的透射比分别约为 0.78113、0.68680。用后者 ±0.0001 筛选 4×16 格，
留下 9 格，覆盖生成点及其 550 nm 独立留出读数 0.91202。
这些格只代表未被排除。材料表和谱线形状是假定已知的合成输入，
不能据此推断实际仪器波长误差或真实薄膜厚度。

## Construct a compatible spectrum / 构造读数相容谱

```python
q = solve({"task":"examples"})["slitbound"]
r = solve(dict(q,witness=True))["result"]
print(r["mean_T"], r["spectra"])
```

For one reading with a fixed response and fixed target, no coating prior
and no profile uncertainty, request two inner witnesses. For each part
set transmission to one on the union of intervals_nm, zero elsewhere.
Take the weighted sum, then subtract from one if complement is true.
Compare reading_T with the input interval. error reports any numerical
excess. gap is the distance from target_T to its corresponding outer
bound. The outer certificate remains separate. In particular at zero
reading the finite dual search cap can leave an appreciable gap.

At fixed measured integral, prefer wavelengths with largest ratio of
target weight to measured weight. Threshold (1−z) target − z reading
on every linear segment. Bisect z between zero and one and mix the two
bracketing masks to handle ties. For a lower witness maximize the
complement. A weighted threshold selects an optimum because swapping
equal amounts of measured integral toward higher ratios never decreases
the target. Finite bisection and rounded endpoints need not attain it.

合成三角响应 530–534 nm 在 532 nm 达峰。令 530 nm 起连续宽度
d 全透，其余全黑，读数为 d²/8。取 d=√0.08 nm 时读数 0.01，
在 530–530.4 nm 内平均透射率为 1/√2。把透射移出目标带也可以
得到相同读数。安装测试按两种响应的原函数积分复核两个构造谱。
不假定可制造性、膜层平滑性或额外校准信息。

### Several fixed readings / 多条读数共同构造谱

With witness enabled and two or more fixed readings, inspect
spectra.low and spectra.high. Each non-null result uses transmission
one on intervals_nm and zero elsewhere. Every response uses this same
spectrum. reading_T follows ids. Inspect the largest absolute excess
error (accepted at most 10⁻¹⁰), and gap to the continuous outer bound.
Limit (readings + 1) × segments to 256.

On each normalized cell x∈[0,1] keep p=∫T and u=∫(2x−1)T.
Linear profiles only need these moments. Moving all mass to either
edge gives |u|≤p(1−p). Conversely any such pair is realized by an
interval of length p centered at (1+u/p)/2 for p>0. Alternate
projections onto these curved regions and the reading slabs, testing
progressively tighter target levels. Integrate the actual output
endpoints before reporting any witness. Limited iterations may leave a
gap or return unresolved. Failure to construct a spectrum never excludes it.

合成相反三角响应覆盖 500–502 nm，权重从 1 到 0 及 0 到 1，
各读到 0.5。将波长归一到 [0,1] 后，总质量 0.5、一阶矩 0.25。
若左半区质量为 m，两半分别靠右摆放所得最大一阶矩为
0.375−m²。因此左半带平均透射率 2m 至多 1/√2，取补谱即可
得到下限 1−1/√2。安装测试对构造谱的两条读数逐段积分，
两个目标值与解析极限相差均小于 3×10⁻⁶。

### Choose a follow-up response / 选择补测响应

```python
import json
from os_photonics import solve
q = json.loads('{"task":"slitbound","source":"synthetic slit","kind":"synthetic","instrument":"ideal","specimen":"plate","angle_deg":45,"polarization":"s","target":{"source":"left","rows":[[500,1],[501,1]]},"readings":[{"id":"r0","T":0.5,"abs_error_T":0,"response":{"source":"tri","rows":[[500,1],[502,0]]}},{"id":"r1","T":0.5,"abs_error_T":0,"response":{"source":"tri","rows":[[500,0],[502,1]]}}],"witness":true,"probes":[{"id":"center","abs_error_T":0.001,"response":{"source":"synthetic","rows":[[500,0],[501,1],[502,0]]}},{"id":"left","abs_error_T":0.001,"response":{"source":"left","rows":[[500,1],[501,1]]}},{"id":"half","abs_error_T":0.001,"response":{"source":"synthetic","rows":[[500,1],[500.5,1]]}}]}')
print(solve(q)["result"]["prospective"])
```

Supply up to eight alternative probes with distinct ids, fixed response
and hard abs_error_T, without a future value. One at a time, bound the
largest difference in target means that could survive a common new
reading. For two candidates A,B the passive spectrum U=(1+A−B)/2
has each existing mean within half the clipped reading interval width
of 0.5. For a prospective error e the new mean of U must lie within e
of 0.5. Apply the same outer solver to U in both directions. Intersect
with the original range width. The resulting upper bound allows all
future outcomes. The centered constraints can relax the original data.

With witnesses, predicted_T gives the two original predictions.
Mix the high spectrum with the low one using high_weight until both
this mixture and the low spectrum accept common_T. Their target
separation provides an example, subject to reading_excess and numerical
precision. Other pairs can be much harder to separate.

相反三角响应算例中，误差 ±0.001 的中心对称三角补测对原两构造谱
均读到 0.5，仍允许约 0.41421 的目标差。直接测目标带可将差限制到
约 0.002。只测 500–500.5 nm 时，两示例读数相差超过 0.17，
但另有目标值为 0.35 和 0.65 的谱给出相同新读数 0.5。
从 500 nm 起取三个全透区间，宽度 0.25、0.10、0.65 nm，
中心偏移 0.25、0.75、0.8625/0.65 nm，再取补谱。两谱相对
500 nm 的零阶和一阶矩都为 1，旧读数均相容。
这里只比较理想固定响应，不保证实际仪器能实现所选补测。
