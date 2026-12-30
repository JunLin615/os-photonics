# Offline complex port observations / 离线复端口观测

Save the synthetic example as `spec.json` and `waves.csv`. Use one file
per vacuum wavelength, calibration and channel basis. Keep the original files.
下例为合成数据。单一真空波长、校准和通道基共用一份 CSV，请同时保留原始文件。

```json
{
  "channels": [
    "L",
    "R"
  ],
  "source": "synthetic through",
  "kind": "synthetic",
  "instrument": "simulation",
  "calibration": "identity",
  "length_unit": "um",
  "wave_unit": "sqrt(mW/m)",
  "phase": "exp(+iwt)"
}
```

```csv
id,split,channel,wavelength,reference_plane,in_re,in_im,out_re,out_im,sigma
a,fit,R,1,1,0,0,1,0,0.1
a,fit,L,1,0,1,0,0,0,0.1
b,fit,L,1,0,0,0,1,0,0.2
b,fit,R,1,1,1,0,0,0,0.2
c,holdout,L,1,0,1,0,0,-1,0.3
c,holdout,R,1,1,0,-1,1,0,0.3
```

```sh
python -m os_photonics.port_measurements spec.json waves.csv > request.json
```

```python
import json
from pathlib import Path
from os_photonics import solve
from os_photonics.port_measurements import import_portfit

spec = json.loads(Path("spec.json").read_text(encoding="utf-8"))
request = import_portfit(spec, "waves.csv")
fit = solve(request)["result"]
print(fit["rank"], fit["heldout_rms"], fit["validation"][0]["comparison_sigma"])
```

The converter uses the Python standard library. Fitting via [portfit](portfit.md)
also needs Node. This through connection gives rank 2, zero holdout RMS and
comparison uncertainty √0.00014 ≈ 0.0118322 √(W/m). After installation run
`python tests/port_measurements.py` in the checkout.

转换仅依赖 Python 标准库，拟合还需要 Node。合成直通器件的拟合秩为 2，
留出均方根误差为零，比较不确定度约为 0.0118322 √(W/m)。

## Acquisition contract / 采集约定

- Specify `kind` as `synthetic` or `measured`. Give dataset, instrument and
  calibration identifiers. The ordered channel names include the mode and
  polarization when needed. The calibration must define the common phase
  origin, plane coordinate axes and modal phases. No de-embedding is performed.
  标明合成或实测、数据集、仪器与校准标识。通道按指定次序排列，必要时注明
  模式和偏振。校准应记录共同相位基准、参考面坐标轴和模相位。此处不反嵌。
- One UTF-8 row per trial id and channel, in any order. Repeat the wavelength
  and each channel's signed reference plane consistently, both in `nm` or
  `um`. Incident waves travel inward and outgoing waves outward. Use real
  and imaginary amplitudes in `sqrt(W/m)` or `sqrt(mW/m)`. Conversion to
  √(W/m) multiplies the latter by √0.001. Under `exp(+iwt)` conjugate both
  vectors to `exp(-iwt)`. Power-only traces and total watts cannot substitute.
  每次激励每通道一行，入射向内，出射向外。波长和有符号参考面坐标共用长度
  单位。复功率波按单位长度归一，毫瓦制振幅乘 √0.001，正时间指数约定下
  入射和出射均取共轭。仅功率或总瓦数数据不适用。
- Omit the entire `sigma` column for unweighted fitting or give the same
  positive complex output RMS uncertainty per channel within each trial,
  in the raw amplitude units. This assumes independent errors and known inputs.
  非加权时删去整列 sigma。否则每次激励各通道给出相同的正复振幅均方根
  不确定度，单位与输入文件振幅相同。假定误差独立且激励已知。
- Both `fit` and `holdout` are required. Duplicate id/channel pairs and
  exactly equal incident vectors across splits are rejected. Within-split
  replicates with different ids are retained. Split related acquisitions
  before import. Scaled, rephased or noisy copies may evade equality checks.
  拟合与留出均须非空。拒绝重复的激励编号与通道组合及两组间相同的激励。
  组内不同编号的重复试验保留。请预先按实验分组，避免缩放、变相位或含噪
  的同源数据泄漏。
- Keep the request or full solve envelope. Its `provenance` stores the original
  spec, SHA-256 of raw CSV bytes, trial counts and distinct excitation counts.
  Each `csv_lines` lists record end lines in channel order.
  请保存请求或完整求解返回值以保留原始采集说明、CSV 原始字节摘要、试验及
  互异激励计数。csv_lines 按通道次序记录每条数据的结束行号。

## Incomplete coherent drives / 激励欠秩时的无源补全

For **exact** observations at one wavelength, call
`os_photonics.passive_ports.solve(request=request, analyzers=analyzers)`
with the imported portfit request. The module also reads those two
keys from JSON on stdin. NumPy is needed. Use orthogonal power waves
at fixed reference planes in √(W/m), exp(−iωt). Each dimensionless
analyzer is a channel vector of [real, imaginary] pairs, one vector
per holdout in order. The scalar statistic is the sum of real parts
of conjugate analyzer times outgoing wave, in √(W/m). Choose the
analyzers before inspecting held outputs. Entries with sigma are
rejected. Omitting sigma alone cannot make a measurement exact.

Put training inputs and outputs in columns X and Y. A contraction
can map X to Y exactly when X*X−Y*Y is positive semidefinite. This
ensures a well-defined contraction on the input span, extended by
zero on its orthogonal complement. Apply the same Gram check to
training and holdout together for a separate consistency diagnostic.
Only training enters the bounds.

Write A=YX⁺, let Z span the orthogonal input complement with
orthonormal columns, and set D=(I−AA*)¹ᐟ². Every passive completion
has form A+D U Z* with U contractive, since the extra output block
B satisfies BB* ≤ D² and U=D⁺B suffices. With held drives Q and
analyzers W, add and subtract the sum of singular values of
D W (Z*Q)* around Re trace(W* A Q). The polar factor and its
negative attain these bounds. endpoints includes both scattering
matrices, with outgoing channels in rows and incident in columns.
No reciprocity, causality across wavelengths or fabrication constraints
are imposed. Numerical rank uses tolerance relative to the largest
singular value. Near rank loss and passivity boundaries these are
floating-point diagnostics only. Save the request and tolerance.

输入按列组成矩阵，训练仅约束已有激励张成的子空间。假设线性无源且
端口功率正交，给出多个留出激励共用同一散射矩阵时的相干投影和范围。
另用训练与留出的联合 Gram 矩阵检查相容性。仅适用于精确波幅，
不把测量噪声当硬约束。秩亏边缘需核对数值容差。未限制互易性。

Run `python -I tests/passive_ports.py` for a two-channel case.
Each held analyzer can separately reach 0.8, yet their sum must
vanish for any single completion. The two observed outputs fail
the joint Gram test. Run `python -I benchmarks/passive_ports.py`
for 48 synthetic contractions including 16 held eight-channel cases.
All true sums lie in range and both endpoint matrices replay within
10⁻¹⁰. Small negative Gram eigenvalues down to about −3.6×10⁻¹⁵ W/m
were treated as numerical noise.

两通道例中各留出单独可达 0.8，但共用矩阵时两项之和恒为零。
48 个合成收缩矩阵均通过真值覆盖和端点回放，包含 16 个八通道留出。

### Port errors and common calibration / 端口误差与共用标定

Use `os_photonics.port_exclusion.exclude` with complex NumPy arrays.
Columns are trials in the same power-wave convention as above. Each
column can move within a Euclidean input_radius and output_radius
in √(W/m). Additionally, each of up to 12 modes supplies two complex
matrices of incident and outgoing changes sharing one real coefficient
in [−1,1] over all columns. Use hard bounds from calibration. An RMS
estimate alone is insufficient. margin is a numerical allowance in
√(W/m) for a unit trial combination. Analyze training separately
before stacking held columns for a joint test.

For a trial combination z and unit output analyzer v, passivity needs
Re(v*Yz) ≤ ‖Xz‖. The difference is concave in the shared coefficients,
so its minimum over their box occurs at a corner. Subtract the sum
of the independent radii times |z| and compare to margin. The search
tries Gram eigenvectors and incident right singular vectors. A positive
gap beyond margin excludes every joint contraction under these
assumptions. An unsuccessful search returns unresolved. Diagnostics
are numerical. Only the selected witness direction is retained.

每列是一组复振幅，独立硬界按每列二范数给出。每个标定模式的
同一实系数作用于所有列的入射与出射。先单独核对训练，再把留出
加入联合检查。只在见证超过数值余量时排除无源解释。无见证仍未决。

Run `python -I tests/port_exclusion.py` and
`python benchmarks/passive_errors.py`. For the 48 synthetic devices
neither the shared nor independent model excludes a compatible
control. Both exclude all 48 reversed holdouts. These large
inconsistencies do not distinguish the error models.

两种误差模型对 48 个相容对照均无误排，也均排除全部 48 个
反向留出。如此大的偏离尚不足以区分两种标定模型。

### Imported hard bounds / 导入硬误差界

Run `python -I -m os_photonics.port_report` with a JSON object or
call its solve function with these keys.

* request holds the complete import_portfit result.
* calibration identifies the source of the hard error bounds.
* radii maps every trial ID to [input radius, output radius].
* modes lists common calibration modes. Each maps every ID to
  incident and outgoing channel vectors of real/imaginary pairs.
  Use an empty list for independent errors alone.
* margin is the numerical exclusion margin.

Supply every error in the **converted** exp(−iωt), √(W/m) convention.
Recorded sigma is not used as a hard bound. Preserve the request
for wavelength, reference planes and channel order. Read training,
single (one holdout added at a time) and joint separately. A witness
uses drive coefficients in its listed ID order and analyzer entries
in channel order. A positive exclusion gap includes all specified
hard errors but has no statistical confidence interpretation.

误差统一使用转换后的复振幅单位和相位约定。以采集编号对应每组输入和
输出的误差半径，以及每项共用标定的复向量。保留原输入与校准来源。
依次查看训练、逐项加入和全部联合结果。不会把 sigma 当硬界。

Run `python -I tests/port_report.py` and
`python -I benchmarks/port_report.py`. All 128 single checks remain
unresolved. At amplitudes 0.1 and 0.25 the common model excludes
16/16 joint records. Independent relaxation excludes none. For all
48 unresolved joint records a diagonal scattering matrix (0,0,1)
works by adding half each held output to the third input and
halving its observed output. Both changes fit the independent radii.
These synthetic results use two wavelengths, signs and unit scales.

逐项检查均未排除。在 0.1 与 0.25 两档共用模式下 16 项联合均排除。
另外 48 项有显式对角矩阵见证，与算法本身返回未决分列。

Use `python -I -m os_photonics --python-example port_report` for two
unit inputs sent to the same unit output. 单列均守恒，合并后违反无源性。

### Frequency-dependent contractions / 随频率变化的无源端口

Pass one frequency_Hz per column and a nonnegative slope_per_Hz to
`os_photonics.port_exclusion.exclude`. This assumes identical ordered
power bases and reference planes, exact frequencies, and operator norm
distance between two scattering matrices at most slope times frequency
difference. Use ordinary frequency, not angular frequency. No assumption
of reciprocity or causal realizability enters the exclusion.

For each candidate drive z and anchor frequency, decompose the calibrated
output into the anchor response and a difference per column. Charge
each column its calibrated input norm times |z_j| times the smaller of
two and the allowed distance. Independent input errors pass through the
actual contraction, so their original radius already covers them.
Subtracting the new sum preserves concavity. Minimize over common
calibration corners before selecting the strongest anchor. A failed
search leaves the question open.

Run `python benchmarks/spectral_exclusion.py`. Each of 48 synthetic
contractions of norm .95 acquires a common phase ramp of .4 rad/THz
across 193–194 THz. Input and output errors include a common mode and
independent radii. Assuming a constant matrix excludes 29 genuine
records. At .4 and 4 per THz neither excludes any genuine record.
Reversing the last output gives 48, 48 and 12 exclusions respectively.

传入普通频率 Hz 和每 Hz 的算子范数变化上限，需固定通道顺序、
功率归一化和参考面。共同标定误差先在各角取最差值，再选择锚点。
假定频率无误差。合成对照中锁死频率变化误排 29/48，允许每 THz
变化 .4 时误排为零，反向 48 项均排除。未排除不保证物理可实现。

For sparse repeats, set `local_pairs=True` to also try the weakest
input singular direction of every column pair. This adds a quadratic
number of directions. Run `python benchmarks/spectral_exclusion.py --pairs`.
At 4 per THz the reversed exclusions rise from 12 to 31. Of 17 left,
15 have explicit completions. At each frequency map the actual drive
x to y by y x* / ‖x‖². Connect adjacent matrices linearly if their
operator distances meet the slope limit. Convexity preserves passivity.
Two remain unresolved. Genuine records still have zero exclusions at
.4 and 4, but 30 if incorrectly locked constant.

逐对补充入射列最小奇异值方向，4/THz 反向排除增至 31/48。另有 15 项
可用秩一矩阵分段线性连接，余 2 项未决。此见证只核对无源和变化上限。

### Checking a completion / 核对延拓见证

`port_completion.check` takes calibrated complex columns, one square
matrix per strictly increasing frequency in Hz, slope_per_Hz and an
absolute wave residual tolerance. Check the calibration shifts against
their own radii separately. A witness meets the sampled tolerance and
both operator bounds numerically. A failed candidate is unresolved.
`radial` tries a rank-one map after spending a fraction of independent
radii along each wave, increasing input and decreasing output amplitudes.

Run `python benchmarks/port_completion.py`. On the 4/THz study, testing
101 common coefficients and radial fractions 0 and .99 gives witnesses
for all 17 remaining reversals. For (5,12) and (8,14) coefficient −1
alone gives maxima 3.96241 and 3.93519 per THz or less. Of 48 original
controls, 36 have radial witnesses and the other 12 use the generating
phase ramp. The script checks both wave corrections, operator norms,
adjacent slopes and action residuals (1e−10 in √(W/m)).

原未决的两项允许共同误差系数取 −1 后均有无源见证。4/THz 下反向
共 31 项排除，17 项有数值见证。输入和输出独立误差需另核对，矩阵
按频率递增逐点给出。结论只限规定的波幅误差与无源变化模型。

### Installed spectral report / 安装后多频复算

```sh
python -I -m os_photonics --python-example port_scan | python -I -m os_photonics.port_scan
```

Use the port_report fields with request set to a list of import_portfit
results and supply slope_per_Hz. Use vacuum wavelengths in nm. Frequencies
are 299792458 × 10⁹ divided by wavelength_nm. Keep identifiers unique
across files. Channel order and reference planes must match. Supply one
joint calibration across files, including shared modes in canonical
units. The caller must ensure compatible modal phase conventions and
the same physical device. Set local_pairs to true for additional tests.

The synthetic 500 and 501 nm example uses output amplitudes +.3 and −.3
on the second drive. Each holdout alone remains unresolved. Together
they exclude slopes of 0 and .4 per THz. At 1 per THz no exclusion
is found. Equal signs yield no exclusion at any of these slopes.

每个真空波长导入一份文件，所有编号跨文件唯一，标定模式覆盖全部编号。
核对相同器件、模式相位、通道和参考面。示例两条留出分别检查均未决，
共同检查时每 THz 变化 .4 仍能排除反向组合。未排除不代表已通过。

### Unseen incident power / 未监测的入射通道

In port_exclusion.exclude, optionally pass hidden_input as one
nonnegative amplitude norm bound per drive, in the wave units of the
incident columns. Use a common unseen subspace orthogonal to every
observed input and incident calibration mode. Pad the missing input rows
and their shifts with zero in the arrays. Keep all outputs. The bounds
must cover the actual hidden inputs, including any calibration error
there. No phase is supplied. Keep independent observed errors separate.

For drive coefficients z the hidden sum has norm at most
H=Σ hⱼ |zⱼ|. Replace the observed input norm U by hypot(U,H), including
at every calibration corner. Use the same construction for individual
columns in the spectral slope cost. Joint concavity of the gap in
calibration coefficients still holds because these subtracted terms
are norms of affine maps. This is an exclusion test only.

Run `python benchmarks/port_missing.py` for the
[synthetic study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237006640).
At 0.4/THz, forcing the last incident component to zero falsely excludes
19/48 genuine records. Both valid bounds retain all genuine records.
At exact magnitude caps, additive radii exclude 32/48 reversals and
orthogonal bounds 33/48. With caps enlarged by 25% these counts fall
to 21 and 26. At 4/THz both approaches exclude just 5/48 reversals in
either case. The remaining records have no feasibility guarantee.

仅在未测子空间与观测输入及其标定模式正交时使用 hidden_input。
逐列给出实际未测振幅范数上限，输入和输入标定的缺失行填零。禁止将
未测振幅本身假定为零。每 THz 变化上限 0.4 时，错误置零误排 19/48，
两种有效处理均未误排。上限放大 25% 后，正交处理排除 26/48 反向记录，
直接相加仅排除 21/48。未排除仍未决。

For installed port_report and port_scan JSON, supply hidden_channels
as a nonempty list of distinct input channel names shared by all records,
and hidden_norms as an object keyed by every trial ID. Each value bounds
the combined hidden input norm for that ID in √(W/m). Use [0,0] as the
placeholder in incident and all incident calibration modes. Supply the
outputs on these channels as usual. Retain a separate record of which
measurements were unavailable. The report echoes both fields. Omitting
both keeps the complete-input model.

Run `python -I tests/port_hidden.py` for the installed
[three-channel extension](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237048215).
Adding an unseen input C with per-drive cap 0 or 0.01 preserves the
joint exclusion at 0.4/THz. At cap 1 the result is unresolved. Separate
holdouts remain unresolved throughout. The minimal install without NumPy
returns missing_dependency.

安装版 JSON 使用 hidden_channels 指定各次试验共同未测的输入通道名，
hidden_norms 按每个试验 ID 给出未测输入合计范数上限。对应的入射波和
入射标定模式用 [0,0] 占位，出射波仍须完整提供。例中上限增至 1 后
联合排除转为未决，不能当作无源性已验证。

### Correlated hidden inputs / 未测输入相位关系

With hidden channels and caps, port_scan and port_report also accept
a list hidden_links. For example, add
`[{"parent":"b500","child":"b501","transfer":[1,0],"radius":0.05}]`
for an independent calibration of the change between two trial IDs.
The child hidden vector equals the parent times the complex transfer
[real,imaginary] plus an error of norm at most radius in √(W/m).
Use at most one earlier parent per child in joint.ids order (all
training then all held, in record order). A subset uses only links with
both endpoints present. In Python port_exclusion.exclude use tuples
(parent index, child index, complex scalar, radius) starting at zero.

For each complex drive combination, substitute from the last child
backwards, accumulating absolute coefficient times error radius.
Charge the remaining roots their individual caps. Use the smaller of
this bound and the original independent sum. Per-frequency operator
differences still use the original caps. A nominal unit-modulus transfer
with phase error at most δ radians allows radius cap × δ for unchanged
amplitude. This requires a calibrated phase reference across records.

Run `python benchmarks/port_links.py` for the
[synthetic split drive](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8237864318).
With a common cap 5 and phase rate up to 0.2 rad/THz around the final
quarter-turn, the linked test excludes 48/48 reversals at 0.4/THz and
10/48 at 4/THz for each of three phase rates. Independent caps exclude
none. No forward record is excluded. Fixing the nominal phase yields
the same counts here, but `python -I tests/port_exclusion.py` shows
a passive unit map falsely excluded under an ignored 0.2 rad shift.

未测向量可由较早试验的未测向量乘复倍率再加有界误差表示，按联合
试验序号逆向代入。仅使用两端均在当前子集内的关系。相位差上限必须
有独立依据，不能由缺失输入推断。统一振幅上限 5 时，单靠各列上限
未排除反向记录；加相位变化界后，两档各排除 48 和 10 项，分母均为
48。此为合成必要条件检查，未排除仍属未决。
