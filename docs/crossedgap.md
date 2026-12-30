# Periodic grating gap / 周期光栅间距

Run `node tests/crossedgap.cjs`. From the checkout:

```js
const gap = require('./os_photonics/crossedgap.cjs')
const input = {source:'synthetic',gap_nm:1200,gap_n:1,atol:0.001,
  device:{wavelength_nm:600,period_nm:480,layers:[
    {indices:[[2,1],[1,1]],thickness_nm:70},
    {indices:[[1,2],[1,1]],thickness_nm:70}]},
  incident:[{side:'front',m:0,n:0,polarization:'p',amplitude_sqrt_W:[1e-5,0]}]}
const r = gap(input)
console.log(r.status,r.error_frobenius,r.slowest,r.condition_inf)
```

Supply a [crossedports](crossedports.md) device with exactly two patterned
slabs, a positive gap_nm and real positive gap_n (default 1). The carrier
must propagate in the gap and both exterior media. Use a common x,y
origin, periods and material shifts. The output reference planes are at
the first entrance and final exit. Supply any coherent exterior incident
list as in crossedports, or omit for the matrix-only comparison.

采用 crossedports 的双侧切向功率波约定。device 中按顺序给两层，层间
另加厚度 gap_nm、实折射率 gap_n（默认 1）的均匀介质，均须为正。
载波须在两外介质和间隙内传播。两层共用横向原点、周期，各自平移
均相对此原点。外参考面位于首层入口和末层出口。可省略相干入射列表，
只比较矩阵。

## Two calculations / 两种计算

reference_S comes from one three-layer solve, keeping the gap's propagating
and evanescent harmonics. S connects separate component solves through
[circuit](circuit.md). Match each gap order and polarization, preserve
tangential momentum across index changes and apply exp(i 2π q gap_nm/λ)
in both directions, including any basis sign. All propagating round trips
are included. The circuit allows up to 64 total and 32 exposed channels.
A failed internal elimination gives status unresolved and S null.

reference_S 来自未切分的三层解，保留截断内的传播级和倏逝级。S 由
circuit 分别连接两块器件，折射率改变时保持横向动量不变。按级次及
偏振配对，双向施加各自的间隙传播相位和基符号，计入全部传播级
往返。最多 64 个总通道、32 个外通道。内部消元失败时 S 为 null。

circuit_input is replayable in circuit. Incoming and outgoing amplitudes
there use √(W/m) along the y width. Multiply by √(period_y_nm × 10⁻⁹)
and the corresponding circuit_to_ports_sign to obtain the reported
per-cell √W amplitudes. Apply the signs on both matrix axes, without
width scaling the dimensionless S. At nonzero transverse momentum,
testing S against its own transpose is generally inappropriate. Use
the opposite-carrier check described in crossedports.

可独立复算 circuit_input。circuit 按 y 宽度采用 √(W/m)，乘 y 周期
米数的平方根与对应 circuit_to_ports_sign 得到本模块每周期的 √W。
无量纲矩阵两轴只需变换符号。非零横向动量时不能直接以原矩阵转置
检验互易，须与反号载波解比较。

## Acceptance / 适用判断

error_frobenius = ‖S − reference_S‖F bounds the Euclidean output amplitude
difference for any unit input at this cutoff. column_errors lists the
individual basis errors. For the supplied input, compare output_error_sqrt_W
to incident_bound_sqrt_W = error_frobenius √incident_W. within_tolerance
requires error_frobenius ≤ atol and both matrices passing numerical
passivity checks. This compares two truncated models. It cannot bound
physical errors due to missing higher harmonics. Inspect condition_inf,
repeat at a larger cutoff where feasible and test the actual device gap.

slowest lists the longest retained evanescent amplitude decay length
λ/(2π √(|K|²−gap_n²)) and its single-pass attenuation, or null if no
closed modes are retained. Attenuation alone ignores coupling strength,
multiple reflections and resonances.

error_frobenius 是两矩阵差的 Frobenius 范数，给出当前截断下任意单位
输入的出射振幅向量误差上界。column_errors 逐列给出误差。实际激励
的上界另乘入射功率平方根。within_tolerance 要求该矩阵范数不超过
atol，且两解均通过数值被动性检查。这里只比较两种截断模型，不能
界定未保留高阶的物理误差。检查内部条件数并在预算内提高截断复算。
slowest 给出保留的最慢倏逝级、振幅衰减长度及单程衰减，无此级则为
null。单程衰减未考虑耦合、往返与共振。

| Period nm / 周期 | Gap nm / 间距 | Decay length nm / 衰减长度 | error_frobenius |
|---:|---:|---:|---:|
| 480 | 50 | 127.32 | 0.16807 |
| 480 | 600 | 127.32 | 0.001879 |
| 480 | 1200 | 127.32 | 0.0000169 |
| 595 | 1200 | 735.05 | 0.83972 |

These synthetic H=1 cases use the device above. Both calculations conserve
power in the lossless examples even when their output amplitudes differ
substantially. A 1200 nm gap passes at 480 nm period and fails near the
595 nm period cutoff. Tests also check a uniform glass path analytically
at an 8 nm gap and replay a six-link tilted example with two incident waves.

合成 H=1 例中，两种无损解均守恒，但振幅可能显著不同。同样 1200 nm
间距在 480 nm 周期下通过，在接近截止的 595 nm 周期下失败。另用
8 nm 间隙的均匀玻璃光程核验相位，并独立重放六条内部连接与两路
相干入射的斜入射算例。

## Retaining decaying fields / 保留有限倏逝级

Reuse the previous example input with a 595 nm period.

```js
const nearCutoff = {...input,device:{...input.device,period_nm:595}}
for (const evanescent_min of [1,0.1,0]) {
  const r = gap({...nearCutoff,evanescent_min})
  console.log(r.error_frobenius,r.evanescent.retained,
    r.evanescent.error_frobenius,r.evanescent.status)
}
```

The original S, status and circuit_input still describe propagating
links only. The optional evanescent result recomputes the gap using a
homogeneous analytic propagation block in the auxiliary field basis of
[crossed](crossed.md). Its S acts on exactly the same external power
ports. It keeps both polarizations of each decaying order whose single
pass **amplitude** reaches evanescent_min, allowing a relative margin
of 10⁻¹² at the threshold. Zero includes all retained Fourier orders,
one suppresses all decaying connections. Propagating modes always pass.
For a three-layer Fourier calculation with a transparent one-pixel middle
slab the corresponding low-level option is gap_min_amplitude. It excludes
local fields and staggered grids.

原 S、status 和 circuit_input 保持传播级级联含义。可选 evanescent
使用 crossed 的辅助场基，在均匀间隙中解析传播，外部功率端口不变。
按单程振幅与 evanescent_min 比较，满足阈值的倏逝级保留两个偏振。
边界相对容差为 10⁻¹²。零保留本次谐波截断内全部级，一去掉所有
倏逝连接。传播级始终保留。底层三层傅里叶计算的对应参数为
gap_min_amplitude，要求中层为透明单像素均匀层，不支持局域场或交错网格。

For transverse wavevector K in vacuum units, q = √(g²−|K|²) uses
the outgoing branch. In the auxiliary channels f,b = (E ± h)/2 with
h = Z₀(Hy,−Hx), use Yp = g²/q and Ys = q. For each polarization let
R = (1−Y)/(1+Y) and P = exp(i 2π q d/λ). Then

    reflection   = R (1−P²)/(1−R²P²)
    transmission = P (1−R²)/(1−R²P²).

Setting P to zero terminates a suppressed mode in its outgoing
admittance at each face. The remaining block is cascaded with the
patterned slabs using the original load recursion. Individual evanescent
waves carry no independent real normal power. Opposite decaying waves
can exchange energy through interference. They stay internal to the
field solve. The calculation keeps the original dense matrix size.

q 取出射支。上式中 g 是间隙折射率，P 为单程传播因子。被抑制级取
P=0，两个端面分别接出射导纳，随后沿用原有负载递推与两层图案级联。
单支倏逝波没有独立的法向有功通量，两支相向衰减波可通过干涉传能。
它们只作为内部场处理。矩阵维数仍由原谐波截断决定。

| Gap nm / 间距 | Threshold / 阈值 | Retained / 保留 | Matrix error / 矩阵差 |
|---:|---:|---:|---:|
| 1200 | 1 | 0/8 | 0.83972 |
| 1200 | 0.1 | 4/8 | 4.48×10⁻⁷ |
| 1200 | 0 | 8/8 | 7.07×10⁻¹⁰ |
| 50 | 0.8 | 4/8 | 0.01417 |
| 50 | 0 | 8/8 | 7.32×10⁻¹² |

At 1200 nm, the four slowest modes recover the H=1 reference to within
the chosen tolerance. The same set fails at 50 nm. The small all-mode
residual compares the analytic block to axial Padé doubling. Tests
also reproduce the independent propagating circuit at threshold one
and check tilted, lossy reciprocity with only two decaying orders.
No amplitude threshold alone guarantees accuracy or harmonic convergence.

间距 1200 nm 时最慢四级满足本例容差，间距 50 nm 时同样四级仍失败。
全部保留后的微小差异反映解析传播与轴向帕德倍增的差别。测试还在阈值
一时复现独立传播级电路，斜入射有损例只保留两个倏逝级检查互易。
振幅阈值本身无法保证精度或谐波收敛。

## Select by received error / 依据接收误差选级

```js
const x = {...input,device:{...input.device,period_nm:595},gap_nm:50}
const outputs = [{side:'rear',m:0,n:0,polarization:'s'}]
const result = gap({...x,select:{metric:'power',tolerance:0.005,outputs}})
console.log(result.selection.status,result.selection.trials)
```

Choose either select or evanescent_min. Omit outputs to include every
external channel. Let C be the candidate matrix, F the unfiltered
reference_S and P the row selector. The worst absolute errors over
unit-power coherent drives from either or both sides are

- amplitude (default), ‖P(C−F)‖₂, in √W per incident √W
- power, ‖C†P†PC−F†P†PF‖₂, in W per incident W summed over selected outputs.

These are spectral norms. For power, the Hermitian operator gives the
largest absolute Rayleigh quotient. A singular vector mixing eigenvalues
of opposite signs is projected onto one sign. Each trial returns the
unit drive witness in ports order as [real, imaginary] pairs, its
achieved error and the computed worst. The supplied incident controls
outgoing values only. Power errors can cancel between outputs.

select 与 evanescent_min 二选一。省略 outputs 时计入所有外部通道。
C、F 分别为待测与完整散射矩阵，P 选取接收行。上式为任意两侧相干
单位功率输入下的最大绝对误差。默认 amplitude 衡量复振幅向量误差，
power 衡量所选端口功率之和的误差，占入射功率的比例。不同输出误差
可相消。功率算子为厄米矩阵，若奇异向量混合正负等模特征值，则投影到
其中一种符号。各次试验返回依 ports 排序的单位复输入 witness、
实得误差 achieved 和最大误差 worst。incident 仅决定具体激励的响应。

| Observable / 接收量 | 0 orders / 级 | 4 orders / 级 | First passing / 首次通过 |
|---|---:|---:|---:|
| All power / 总出射功率 | 6.2×10⁻¹³ | — | 0 |
| Rear s power / 后侧零级 s 功率 | 0.47476 | 0.004118 | 4 |
| Rear s amplitude / 后侧零级 s 复振幅 | 0.80891 | 0.005598 | 8 |

In this synthetic lossless case total power misses strong redistribution.
Trials start without evanescent coupling, then add groups of decreasing
one-way amplitude (relative ties within 10⁻¹²), stopping at the first
passive pair meeting tolerance. No monotonicity or optimality over arbitrary
subsets is assumed. max_trials defaults to 4 (1–8), with a separate
work cap of 220000 in units of 3 × reference evaluations × (2H+1)⁶ per
trial. An unresolved selection has chosen=null and a reason. Read
selection.status for the chosen metric. Top-level status and chosen.status
still apply atol to the full Frobenius error of the propagating circuit
and selected model respectively. Selection requires the full reference at
the same H and gives no bound on missing harmonics or material errors.

此无损合成例中，总功率几乎不变却有明显级间功率转移。从不保留倏逝级
开始，按单程振幅递减成组加入（相对差 10⁻¹² 内合组），首次满足容差
且两矩阵均通过无源检查即停。无需假定误差单调，也不保证任意子集最优。
max_trials 默认 4，可选 1 至 8，另有上式工作量限制。未通过时 chosen
为空并返回原因。按所选指标判定请读 selection.status。顶层 status 和
chosen.status 仍分别用 atol 判断纯传播电路和所选模型的全矩阵 Frobenius
误差。须先计算同一谐波截断的完整参照，无法据此约束缺失谐波或材料误差。

## Two partially coherent inputs / 两路部分相干输入

```python
from os_photonics import solve

def channel(side):
    return dict(side=side, m=0, n=0, polarization="s")

pair = dict(inputs=[dict(channel(side), power_W=5e-4) for side in ("front", "rear")],
            coherence=[0, 0], radius=1)
request = dict(task="crossedgap", source="synthetic", gap_nm=50, atol=0.001,
               device=dict(wavelength_nm=600, period_nm=595, layers=[
                   dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
                   dict(indices=[[1, 2], [1, 1]], thickness_nm=70)]),
               select=dict(metric="pair_power", outputs=[channel("rear")],
                           pair=pair, tolerance=0.005))
s = solve(request)["result"]["selection"]
print(s["status"], s["pair"]["reference"]["nominal_W"])
for trial in s["trials"]:
    print(trial["retained_count"], trial["worst_W"], trial["worst_coherence"])
```

Specify two distinct open inputs in the same frequency and Bloch sector,
with positive powers A,B in W per period cell. Use the incoming polarization
bases and outer reference planes reported by crossedports. For complex
amplitudes a,b in that order, coherence is the [real, imaginary] center
of μ = ⟨a* b⟩/√(AB). A positive imaginary μ corresponds to b leading
in complex argument. The closed disk of uncertainty around the center
must fit inside |μ| ≤ 1. Default radius zero fixes μ. Use independently
specified statistics. No bandwidth-to-coherence relation is assumed.

同频、同布洛赫波矢下指定两个不同的开放输入通道，每周期单元入射功率
分别为 A、B（W），沿用 crossedports 的入射偏振基和外部参考面。按输入顺序
以 a、b 表示复振幅，互相干度 μ = ⟨a* b⟩/√(AB)，虚部为正表示 b 相对 a
的复相角为正（主值）。coherence 为圆心的实部和虚部，radius 默认零。
不确定圆盘必须完全位于单位圆内。须给出相干统计，本模型不从带宽推断。

For projected columns x,y of each matrix the mean collected power divided
by total input is base + Re(μ fringe), where
base = (A‖x‖²+B‖y‖²)/(A+B) and fringe = 2√(AB) x†y/(A+B).
By default the detector sums orthogonal outputs. An optional Jones
analyzer is described below. Subtract these coefficients between
candidate and reference at **the same μ**. The maximum absolute error is
the absolute center error plus radius × |Δfringe|. The maximizing μ is
returned as worst_coherence in place of a pure-state witness. Compare
worst to tolerance in units of incident power fraction. worst_W and signed
nominal_error_W use W. Read selection.pair.reference and each trial's
candidate for nominal_W and range_W. These statistics are independent of
the optional deterministic incident used by top-level and chosen outputs.

用 x、y 表示两入射列在接收行上的投影。上式为接收功率占总入射功率的
比例，默认正交输出按功率求和，也可使用下述检偏器。候选与参照必须共享同一个 μ。对两模型系数
求差，圆心误差绝对值加 radius × |Δfringe| 即最坏误差。worst_coherence
给出达到极值的 μ。worst 和 tolerance 均按入射功率归一。worst_W 与有符号
的 nominal_error_W 单位为 W。selection.pair.reference 和各次 candidate
给出中心值 nominal_W 及范围 range_W。顶层和 chosen 的确定性激励响应仍由
独立的 incident 指定，不能用来读取部分相干统计。

In the example, fixed μ=0 gives 500 µW at the rear s receiver even with
zero retained orders. With the full uncertainty disk the worst error
falls from 474.0 µW to 3.50 µW after retaining four orders, below the
5 µW allowance. Tests reconstruct displaced-disk powers by adding
intensities at two opposite phases and sample 512 boundary points.

本例中固定 μ=0 时即便省略倏逝级也得到 500 µW。若 μ 可取整个单位圆盘，
保留四级使最坏误差从 474.0 µW 降到 3.50 µW，满足 5 µW 预算。测试用两组
相反相位的强度加权复算偏心圆盘的功率，并沿边界采样 512 点复核极值。

## Harmonic sensitivity / 谐波截断敏感性

Extend the Python request above. This option adds a single unfiltered
H=2 stack to the H=1 calculation. It uses the same exterior channel
ordering, directions, polarization bases and reference planes. It is
available for all three selection metrics at normal incidence with
only the zero order propagating in both exteriors, within the existing
crossedports evaluation limit. For tilt or more exterior orders, use
pair_power as described below.

在前述 Python 样例基础上增加一次未经倏逝级筛选的 H=2 全栈求解。
检查两次计算的外部通道顺序、方向、偏振基和参考面一致。三种选级指标
均可使用。受 crossedports 工作量限制，仅支持从 H=1 起算，正入射且
两外侧均只有零级传播的情形可比较完整矩阵。斜入射或更多传播级次时，
使用下述 pair_power 两列对照。

```python
request["select"].update(compare_harmonics=2, tolerance=0.004)
s = solve(request)["result"]["selection"]
r = s["refinement"]
print(s["status"], r["status"])
if s["chosen"] is not None:
    print(s["trials"][-1]["worst_W"], r["harmonic"]["worst_W"],
          r["combined"]["worst_W"])
```

- selection still tests gap omission at H=1. refinement.harmonic compares
  unfiltered H=1 against unfiltered H=2. refinement.combined compares
  the chosen H=1 model directly against unfiltered H=2. The latter is
  null when no prefix passes. Each comparison has its own worst drive
  or coherence. Pair nominal errors subtract the H=2 reference.
- refinement.status requires three passing comparisons at the same
  tolerance and passive matrices. triangle_bound adds the two separate
  worst errors in normalized units. The direct combined value can be
  smaller. No higher-support selection is performed.
- These are two finite model predictions. Agreement does not establish
  continuum convergence. Disagreement can reflect both transverse support
  and axial numerical changes. The check cannot isolate material errors.

selection 仍只检验 H=1 时省略倏逝级的误差。refinement.harmonic 比较
未筛选的 H=1 和 H=2，refinement.combined 直接比较选定的 H=1 模型
与未筛选的 H=2。若未选出模型，后者为空。每个比较分别寻找最坏输入或
相干度。两路输入的中心误差以 H=2 为减数。refinement.status 要求三个
比较均通过相同容差且矩阵无源。triangle_bound 是前两项最坏误差的归一化
和，实际联合差异可更小。不重新为 H=2 选级。两种有限截断吻合不能证明
连续解收敛。差异也可能包括轴向数值变化，无法单独识别材料误差。

At 1 mW, the example gives 3.500 µW omission and 0.932 µW harmonic
difference. Both pass 4 µW separately, yet the combined 4.432 µW fails.
Change the first pixel index to 2.6, front/rear powers to 0.3/0.7 mW
and tolerance to 0.005. Even retaining all eight H=1 closed orders leaves
5.621 µW harmonic difference. Tests check both against direct phase
scans and verify a uniform half-wave stack has zero reflection and −1
transmission amplitude.

此例入射 1 mW，省略误差 3.500 µW，谐波差异 0.932 µW，分别满足
4 µW 预算，联合差异 4.432 µW 超限。若首层首像素改为 2.6，两侧功率
改为 0.3 和 0.7 mW，容差改为 0.005，保留 H=1 全部八个倏逝级后仍有
5.621 µW 谐波差异。测试用相位扫描复核两例，并验证均匀半波厚度结构
反射为零且透射振幅为 −1。

## Tilted and multiple-order receivers / 斜入射与多级次接收

```python
from os_photonics import solve
device = dict(wavelength_nm=600, period_nm=720, period_y_nm=420,
              substrate_n=1.15, angle_deg=4, azimuth_deg=12,
              layers=[dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
                      dict(indices=[[1, 2], [1, 1]], thickness_nm=70)])
front = dict(side="front", m=0, n=0, polarization="p")
rear = dict(side="rear", m=-1, n=0, polarization="s")
pair = dict(inputs=[dict(p, power_W=0.0005) for p in (front, rear)],
            coherence=[0, 0], radius=1)
select = dict(metric="pair_power", outputs=[rear], pair=pair,
              compare_harmonics=2, tolerance=0.005)
s = solve(dict(task="crossedgap", source="synthetic", device=device, select=select,
               gap_nm=1500, gap_n=1.2, atol=0.001))["result"]["selection"]
r = s["refinement"]
print(s["status"], r["status"], r["harmonic"]["worst_W"])
```

For tilted incidence or multiple exterior orders the H=2 reference
uses only the two specified incident columns, with every propagating
output. Each solve uses the same Bloch vector. Back illumination
reverses the stack and adjusts the angle in the substrate. Incoming and
outgoing s axes are aligned to the H=1 ports, including the reflected
p sign for the tangential field convention. The low-support solve must
already cover every open exterior order and fit the existing budget.

For this path refinement.reference_columns replaces reference_S.
Its columns array has shape [output port][input 0 or 1][real, imaginary].
input_indices gives the two port indices in pair order. evaluations
counts one or two H=2 stack solves. max_power_gain is the larger eigenvalue
of the two-column Gram matrix. reference_passive applies only to this
input subspace. No full H=2 reciprocity or passivity assertion follows.

The synthetic example has 12 open exterior channels. Omission of all
evanescent coupling at H=1 changes the received power by at most 6.53 pW.
The unfiltered H=1 and H=2 references differ by 8.42 µW, exceeding
the 5 µW allowance. A separate rear-illumination test checks all output
coefficients against Fresnel amplitudes and propagation through 150 nm
of air, including a nonzero p-polarized order.

斜入射或外部多传播级时，H=2 仅计算指定的两个入射列，保留全部开放输出。
背面照明反转膜序，换算基底内角度，保持布洛赫波矢。对齐 H=1 的输入输出
s 轴，反射 p 分量按切向场约定换号。H=1 须已覆盖全部对外传播级，原有
计算量限制仍生效。

此路径返回 refinement.reference_columns，取代完整 reference_S。columns
依次按输出端口、两路输入、实虚部排列。input_indices 按 pair 顺序给出
端口号。evaluations 为一或两次 H=2 求解。max_power_gain 为两列格拉姆
矩阵的最大特征值。reference_passive 仅对该输入子空间有效，未检验完整
高阶矩阵的互易性或无源性。

合成例有 12 个对外开放通道。H=1 时忽略全部倏逝耦合的接收误差至多
6.53 pW，未筛选的 H=1 与 H=2 却相差 8.42 µW，超过 5 µW 预算。
另用背面照明的单界面菲涅耳振幅及 150 nm 空气传播相位核验全部输出
复系数，包含非零级 p 偏振输入。

## Relative lateral motion / 横向相对错位

```python
from os_photonics import solve
device = dict(wavelength_nm=600, period_nm=595, layers=[
    dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
    dict(indices=[[1, 2], [1, 1]], thickness_nm=70, shift_x_nm=60)])
rear = dict(side="rear", m=0, n=0, polarization="s")
inputs = [dict(rear, side=s, power_W=0.0005) for s in ("front", "rear")]
select = dict(metric="pair_power", outputs=[rear], tolerance=0.005,
              pair=dict(inputs=inputs, coherence=[0, 0.6], radius=0.4),
              drift=dict(half_span_nm=[80, 20], panels=1, atol_W=1e-7))
request = dict(task="crossedgap", source="synthetic", device=device,
               gap_nm=50, atol=0.001, select=select)
s = solve(request)["result"]["selection"]
d = s["drift"]
print(s["status"], d["quadrature_status"], d["frozen_status"])
print(d["mean"]["nominal_W"], d["std_W"], d["frozen"]["worst_W"])
```

For numerical drift use pair_power and H=1. The rear pattern moves by t × half_span_nm
relative to its specified (shift_x_nm, shift_y_nm), with one uniform
random variable t in [−1,1]. The front slab, laboratory axes, reference
planes and illumination statistics stay fixed. This describes quasistatic
time averaging or an ensemble of rigid offsets along one line. It excludes
rotation, independent x and y jitter, Doppler effects and optical phase
changes in the source. The user supplies the displacement law parameters.

数值积分仅用于 pair_power 和 H=1。第二片光栅相对指定的 (shift_x_nm, shift_y_nm)
再移动 t × half_span_nm，两坐标共用同一均匀随机数 t∈[−1,1]。第一片、
实验室坐标、参考面及入射统计不变。适用于准静态时间平均或直线方向
刚性装调误差的样本平均。未包括旋转、独立双轴抖动、多普勒效应或
光源相位变化。位移参数由使用者提供。

At each position the unfiltered stack supplies both input columns.
Average the power coefficients base and fringe, keeping a single
coherence for the ensemble. mean.range_W varies that fixed coherence
over its disk. std_W describes displacement-induced spread at the disk
center. points contains normalized quadrature weights and t values.
Read physical as mean minus centered unfiltered prediction. frozen
compares the **centered selected model** minus the displaced mean.
It is null if selection failed. Both report nominal_error_W and worst_W
over coherence, not over positions. Only the centered stack undergoes
order selection and optional H=2 comparison.

每个位置对未筛选的完整结构求两入射列，再平均功率系数 base 和 fringe。
全程共用一个互相干度。mean.range_W 对应这个相干度在圆盘内变化时的
平均功率范围。std_W 是固定于圆心相干度时由位移产生的标准差。points
列出积分节点 t 和归一化权重。physical 表示位移平均减去中心未筛选预测，
frozen 表示中心选定模型减去位移平均，选级失败则为空。两者分别报告
中心相干度下的有符号偏差和相干圆盘内的最大绝对偏差，并非逐位置最坏值。
选级和可选 H=2 对照仅针对中心结构。

Each of 1–4 equal panels (default 1) spans at most half a period per
axis. Compare three- and five-node Gauss–Legendre estimates, sharing
center nodes. At most 14 additional stack solves per panel.
quadrature_status checks passivity, integration.worst_W for the mean
and std_change_W against the absolute atol_W. frozen_status additionally
requires frozen.worst ≤ selection.tolerance. Refine panels to check for
missed resonances. Rule differences cannot certify convergence.

每轴每段跨度至多半个周期，可分 1 至 4 等段，默认一段。每段比较三点与
五点高斯勒让德积分，共用中心节点，最多增加 14 次全栈计算。
quadrature_status 检查无源性、均值差 integration.worst_W 和标准差变化
std_change_W 是否满足绝对容差 atol_W。frozen_status 另要求 frozen.worst
满足归一化选级容差。应增加分段排查漏采共振，积分规则差异不能保证收敛。

Here the centered approximation passes 5 µW with a 3.55 µW difference.
Motion gives a mean of 377.157 µW, standard deviation 35.28 µW and
worst frozen-model error 25.49 µW. Two panels change the mean by
0.030 nW. The test uses a uniform first layer and two input orders.
The second layer's translation multiplies the interference term by
exp(i 2π Δx / period), giving independent sinc formulas for both moments.

本例中心模型差异 3.55 µW，满足 5 µW 预算。引入位移后均值 377.157 µW，
标准差 35.28 µW，固定模型最坏偏差 25.49 µW。改为两段后均值变化
0.030 nW。测试采用均匀首层和两个入射级。第二层平移给干涉项带来
exp(i 2π Δx / 周期) 因子，可以用 sinc 公式独立核对一阶和二阶矩。

## Exact displacement moments for orthogonal stripes / 正交条纹的解析位移统计

```python
from os_photonics import solve
device = dict(wavelength_nm=600, period_nm=700, period_y_nm=400, layers=[
    dict(indices=[[1.5], [1]], thickness_nm=70),
    dict(indices=[[1, 2]], thickness_nm=70, shift_x_nm=335)])
inputs = [dict(side="front", m=m, n=0, polarization="s", power_W=0.0005)
          for m in (0, 1)]
select = dict(metric="pair_power", tolerance=0.005, compare_harmonics=2,
              outputs=[dict(side="rear", m=0, n=0, polarization="s")],
              pair=dict(inputs=inputs, coherence=[0, 0.6], radius=0.4),
              drift=dict(method="translation", half_span_nm=[350, 30]))
request = dict(task="crossedgap", source="synthetic", device=device,
               gap_nm=50, atol=0.001, select=select)
s = solve(request)["result"]["selection"]
r = s["drift"]["refinement"]
print(s["refinement"]["status"], r["status"])
print(r["mean"]["nominal_W"], r["std_W"], r["combined"]["worst_W"])
```

Use translation when at least one layer has constant index along each
moving axis, verified across the supplied pixel grid. A component along
the rear grooves is immaterial. A component along the front grooves
translates the whole stack equivalently. This gives the effective
half-span D. The incident phases stay fixed in the laboratory.
With inputs a,b the interference coefficient is multiplied by exp(iut),
where u = 2π [(m_b−m_a) D_x/P_x + (n_b−n_a) D_y/P_y]. The outgoing
order phase cancels within each power measurement. For t uniform on
[−1,1], the average factor is sinc(u) = sin(u)/u. The second cosine
and sine moments are (1 ± sinc(2u))/2 and their mixed moment vanishes.
This handles whole periods without quadrature, including the optional
H=2 reference. evaluations counts extra displaced solves, always zero.

在每个有位移的坐标轴上，至少有一层沿该方向的折射率不变才可选
translation，程序逐像素检查。沿后片条纹的位移无影响，沿前片条纹的
位移等价于整体平移，得到有效半跨度 D。实验室入射相位固定。每个输出
通道内部的相位差抵消了出射级次项，入射级差使干涉系数乘以上式的
exp(iut)。t 在 [−1,1] 上均匀分布时，平均因子为 sinc(u)，余弦和正弦
二阶矩分别为 (1 ± sinc(2u))/2，混合矩为零。可直接处理整周期位移，
选配的 H=2 对照也无需额外位移求解。此模式不使用 panels 和 atol_W。

drift.refinement.harmonic compares the two displaced means.
combined compares the centered selected approximation to the H=2
mean. Its parent status checks both errors and the H=1 frozen test
against the fractional tolerance. std_change_W is diagnostic only.
In the example the center passes 5 µW. Over the motion, the H=2
nominal power changes from 473.184 to 417.813 µW with a 98.846 µW
standard deviation. The worst frozen error reaches 149.663 µW.
Three H=2 phases separated by 120° reproduce both moments independently.
The translation identity is exact within each finite basis. Agreement
between bases still cannot certify convergence. When both layers vary
along a moving axis use numerical drift instead.

drift.refinement.harmonic 比较两种截断下的位移均值，combined 比较
固定在中心的选定模型和 H=2 均值。其上层 status 要求两项差异及 H=1
固定模型检查均满足归一化容差。std_change_W 仅作诊断。本例中心位置
满足 5 µW 预算，但 H=2 圆心相干度下的接收功率从中心的 473.184 µW
变为均值 417.813 µW，标准差 98.846 µW。固定模型最坏误差达
149.663 µW。用间隔 120° 的三个 H=2 相位直接复算得到相同的前两阶矩。
解析式在各自截断内成立，无法证明谐波收敛。若两片沿同一运动方向
均有折射率变化，应采用数值积分。

## Polarization analyzer / 单级次检偏接收

```python
from os_photonics import solve

device = dict(wavelength_nm=600, period_nm=595, layers=[
    dict(indices=[[2, 1], [1, 1]], thickness_nm=70),
    dict(indices=[[1, 2], [1, 1]], thickness_nm=70, shift_x_nm=60)])
inputs = [dict(side="front", m=0, n=0, polarization=pol, power_W=0.0005)
          for pol in ("p", "s")]
h = 2**-0.5
analyzer = {"side":"front", "m":0, "n":0, "jones":[[h,0],[0,h]],
            "pass":0.8, "reject":0.008}
select = dict(metric="pair_power", tolerance=0.03, compare_harmonics=2,
              pair=dict(inputs=inputs, coherence=[0, 1]), analyzer=analyzer)
request = dict(task="crossedgap", source="synthetic", device=device, select=select,
               gap_nm=50, atol=0.001)
s = solve(request)["result"]["selection"]
print(s["pair"]["reference"]["nominal_W"], s["analyzer"]["p_axis"])
print([(t["retained_count"], t["worst_W"]) for t in s["trials"]])
print(s["refinement"]["pair"]["reference"]["nominal_W"])
```

With pair_power, choose analyzer in place of outputs to measure one
open order with a polarization-sensitive detector. Specify a unit Jones
vector u as two [real, imaginary] components in the **outgoing** frame
p = s × k, s, k, using exp(−iωt). The s direction is the port s axis.
For the front output this p is opposite to the tangential p port.
The incoming pair still uses the original port axes. The selection
reports both axes and direction as well as the complex projection rows
from the two port amplitudes to the analyzer's transmitted components.

For the outgoing power-wave vector E in this frame the measured power
per cell is pass × |u†E|² + reject × (‖E‖² − |u†E|²). Supply power
fractions 0 ≤ reject ≤ pass ≤ 1 with pass positive. Defaults are 0 and
1 respectively. The two orthogonal projections are computed separately
before power summation. No rejected power feeds back into the device.
Raw S matrices and top-level outgoing fields remain before analysis.
The same analyzer is used for coherence, displacement and support checks.

pair_power 模式下可用 analyzer 代替 outputs，测量一个传播级。单位
琼斯向量 u 由两个 [实部, 虚部] 分量组成，时间约定 exp(−iωt)，
出射右手坐标系取 p = s × k，s 与端口同向，k 为出射单位传播方向。
前侧出射 p 与端口切向 p 反号。输入仍用原端口基。selection.analyzer
记录实际坐标轴、方向以及将两端口振幅变换到检偏器两分量的复投影行。

上式给出每周期单元的检偏功率。pass、reject 分别为通光态和正交态的
功率透过率，默认 1、0，要求 0 ≤ reject ≤ pass ≤ 1 且 pass 为正。
两正交分量分别计算复投影再相加功率。忽略检偏器对器件的反馈。原始 S
矩阵和顶层输出场仍位于检偏器前。相干度、位移和谐波对照共用同一检偏器。

In this synthetic example the H=1 receiver reads 55.057 µW, versus
55.219 µW at H=2. Suppressing evanescent coupling changes total
reflected power by 22.41 µW but the analyzed signal by 54.68 µW.
The 30 µW allowance therefore requires four closed orders after analysis
(0.262 µW difference). To reproduce the total, replace analyzer with
outputs listing front (0,0) p and s. Tests use Fresnel reflection and
transmission at an air/glass interface and the laboratory Stokes I,V
of the patterned device. This ideal single-order detector excludes
angular averaging, inter-order mixing and analyzer back-reflection.

本合成例 H=1 检偏功率为 55.057 µW，H=2 为 55.219 µW。省略倏逝耦合
对总反射功率的影响为 22.41 µW，对检偏信号的影响为 54.68 µW。要满足
30 µW 预算，检偏后需保留四个倏逝级，此时差异为 0.262 µW。要复算
总反射，请用包含前侧零级 p 和 s 的 outputs 替换 analyzer。测试用
空气与玻璃单界面菲涅耳反射和透射，以及图案器件实验室坐标系的斯托克斯
I、V 核验。此单级次模型不含角度平均、不同级次间的混合或检偏器反射。

## Fixed laboratory axis and angular aperture / 实验室固定轴与角孔径

Save this request as `aperture.json` or use the opt-in replay below.
将下列输入保存为 `aperture.json`，也可直接运行下方的可选回放。

<!-- installed-aperture -->
```json
{
  "task": "crossedgap", "source": "synthetic", "gap_nm": 50, "atol": 0.001,
  "device": {
    "wavelength_nm": 600, "period_nm": 720, "period_y_nm": 420,
    "angle_deg": 4, "azimuth_deg": 12, "substrate_n": 1.15,
    "layers": [
      {"indices": [[2,1],[1,1]], "thickness_nm": 70},
      {"indices": [[1,2],[1,1]], "thickness_nm": 70}
    ]
  },
  "select": {
    "metric": "pair_power", "tolerance": 0.005, "compare_harmonics": 2,
    "pair": {
      "inputs": [
        {"side":"rear","m":0,"n":0,"polarization":"s","power_W":0.0005},
        {"side":"rear","m":-1,"n":0,"polarization":"p","power_W":0.0005}
      ],
      "coherence": [0,0], "radius": 1
    },
    "analyzer": {
      "axis": [0,0,-1], "na": 0.8,
      "lab_axis": [0.7071067811865476,0.7071067811865476,0],
      "pass": 0.9, "reject": 0.03
    }
  }
}
```

```python
import json
from os_photonics import solve
with open("aperture.json") as f:
    s = solve(json.load(f))["result"]["selection"]
print(s["analyzer"]["orders"], s["pair"]["reference"]["by_order"])
print(s["pair"]["reference"]["range_W"], s["refinement"]["combined"]["worst_W"])
```

After installing into a virtual environment, run
`node tests/crossedgap.cjs --installed-aperture` from the checkout.
It runs the tests and replays the JSON above with python3 in isolated
mode. Set PYTHON to the interpreter path if necessary. The default test
does not start Python.

Use this analyzer instead of a single-order Jones analyzer. The unit
axis points outwards with nonzero z. Its z sign selects front (−) or rear
(+). In that exterior of index n, 0 ≤ na ≤ n defines the half angle
asin(na/n). orders reports signed margin_rad for every open order on
that side. Margins ≥ −10⁻¹⁴ rad pass, including the boundary. An empty
aperture returns zero with empty=true.

For each admitted direction k, project the real unit laboratory vector
a = lab_axis onto its transverse plane and normalize. The transmitted
axis is (a − k(k·a))/‖a − k(k·a)‖. The implementation evaluates it in
orthogonal electric port axes. It rejects projection_norm ≤ 10⁻⁸ on
accepted rays, where no reliable axis remains. No fallback polarization
is inferred. A rejected ray imposes no such requirement.

pass and reject are power transmissions on this unit axis and its
orthogonal complement. This ideal model has no extra projection loss.
Power waves already measure flux across a z plane in W per period cell.
Do not apply another obliquity factor. Project complex p,s amplitudes
coherently within each order, then sum **powers** over orders. The
input coherence is shared. Summing separate by_order range endpoints
can overstate the range. This models resolved angular channels, excluding
coherent refocusing, finite footprint diffraction, angular variation of
the material transmission and back-reflection.

安装到虚拟环境后在仓库运行 `node tests/crossedgap.cjs --installed-aperture`。
测试会从本文读取 JSON，在临时目录以隔离模式调用 python3。可用 PYTHON
指定解释器路径。默认测试不启动 Python。

此检偏器替代单级次琼斯检偏器。出射单位轴 axis 的 z 分量须非零，负值
选前侧，正值选后侧。半角为 asin(na/n)，n 为所选外侧介质折射率。
orders 按传播级列出角裕量 margin_rad，≥ −10⁻¹⁴ rad 的级进入孔径。
空孔径返回零并标明 empty=true。

把实验室实单位向量 lab_axis 投影到每条获选光线的横向平面并归一化。
计算用端口正交电场基，当投影长度 projection_norm ≤ 10⁻⁸ 时拒绝求解，
防止近乎平行的方向产生不可靠检偏轴。孔径外的级不参与此判定。
pass 和 reject 是沿所得单位轴及其正交轴的功率透过率，无额外投影损耗。
功率波已按每周期单元穿过 z 平面的功率归一，单位 W，无需另乘倾斜因子。
同级内先相干投影复振幅，跨级相加功率。各级共享同一输入互相干度，
直接相加各级范围端点可能高估总范围。不含相干再聚焦、有限光斑衍射、
材料透过率的角度变化或反射反馈。

The example collects (−1,0) and (0,0), excluding (+1,0). H=1 gives
123.185 and 132.698 µW at zero coherence, with combined range
251.849–259.916 µW. One retained gap order brings the worst difference
against H=2 to 2.444 µW. The test uses an independent tilted Fresnel
interface and Malus law for the two accepted orders.

本例收集 (−1,0) 与 (0,0)，排除 (+1,0)。H=1、零互相干度下分别为
123.185 和 132.698 µW，总功率在整个相干圆盘内为 251.849 至
259.916 µW。保留一个倏逝级后，相对 H=2 的最坏差异为 2.444 µW。
测试对两个入选级独立核对斜入射菲涅耳界面和马吕斯定律。

## Coherent receiver mode / 多级次相干接收

Save this as `mode.json`, reusing `aperture.json` above. Alternatively
run `node tests/crossedgap.cjs --installed-mode` after installation.
将本段保存为 `mode.json` 并使用上节的 `aperture.json`。也可在安装后
运行 `node tests/crossedgap.cjs --installed-mode`。

<!-- installed-mode -->
```json
{
  "center_nm": [111,37], "outward_nm": 170,
  "coefficients": [
    {"m":0, "n":0, "jones":[[0.7071067811865476,0],[0,0]]},
    {"m":-1,"n":0, "jones":[[0,0.5],[0.5,0]]}
  ]
}
```

```python
import json
from os_photonics import solve
with open("aperture.json") as f:
    q = json.load(f)
with open("mode.json") as f:
    mode = json.load(f)
q["select"]["pair"].update(coherence=[0,1], radius=0)
q["select"]["analyzer"]["mode"] = mode
for x in (111, 471, 831):
    mode["center_nm"][0] = x
    if x != 111:
        q["select"].pop("compare_harmonics", None)
    s = solve(q)["result"]["selection"]
    r = s["pair"]["reference"]
    print(x, r["nominal_W"], r["resolved"]["nominal_W"])
    if "refinement" in s:
        print(s["refinement"]["combined"]["worst_W"])
```

With an aperture analyzer, supply a sparse unit-power detector mode at
an exterior plane. Each admitted order may occur once. The two complex
[real, imaginary] entries are coefficients along the normalized transverse
analyzer vector t and k × t after the analyzer. k here is the outgoing
unit direction. Unlisted entries are zero. The sum of squared moduli
across all entries must equal one. The modeled analyzer adds no phase
delay. Include any calibrated collection phase in the prescribed mode.

For exp(−iωt), an outgoing amplitude E at the appropriate stack face
contributes conj(u) E exp(iφ) to the overlap, with mode coefficient u and
φ = (2π n/λ)(k_x x + k_y y + |k_z| d). The center (x,y) translates the
receiver in the common laboratory frame. The nonnegative outward distance
d places it at z = −d on the front or z = stack thickness + d on the rear.
Lengths are in nm. The reported projection follows the admitted order
list with both polarizations per order. coupling gives the two complex
overlaps for unit input amplitudes. Apply input coherence after combining
all orders. resolved records the mutually exclusive power sum at the same
analyzer. The modal power cannot exceed this for any input coherence.

为孔径检偏器指定外侧参考面上的单位功率接收模式。每个入选级至多出现
一次，未列项为零。两个复数分别对应检偏后的单位横向轴 t 与 k × t，
k 表示出射单位方向。所有级和偏振的模方和必须为一。此检偏器不附加
相移。已知的收集相位可写入模式系数。

时间约定 exp(−iωt)。每个器件表面出射振幅 E 对重叠振幅的贡献为上式
conj(u) E exp(iφ)。接收模式在实验室坐标中横移 (x,y)，沿器件外法向
移动 d≥0。前侧参考面 z = −d，后侧 z = 总厚度 + d，单位 nm。输出
projection 依获选级排列，每级两个偏振。coupling 给出两路单位输入的
复重叠振幅。各级相干合成后再加入输入互相干度。resolved 是相同检偏器
下按级次分开接收的总功率。程序核对任意输入相干度下模式功率均不超过它。

| Center x (nm) / 中心 | H=1 mode (µW) / 模式 | Resolved (µW) / 分级求和 |
|---:|---:|---:|
| 111 | 65.072 | 253.585 |
| 471 | 110.580 | 253.585 |
| 831 | 65.072 | 253.585 |

At x=111 nm the centered gap model passes the 5 µW budget at H=1 but
differs from unfiltered H=2 by 6.913 µW. A half-period translation flips
the relative order phase. Tests compare two signed phase offsets against
Fresnel propagation and laboratory vector projections. This is a discrete
Bloch-mode overlap per period cell. It does not predict a finite spot or
model the focusing optics. Use numerical drift for moving gratings since
the translation shortcut cancels outgoing phases only within each order.

x=111 nm 时，H=1 选级满足 5 µW 预算，但相对 H=2 未筛选参照的差异
达 6.913 µW。横移半周期翻转两级相对相位。测试用菲涅耳传播和实验室
矢量投影对照两种相反的输入相位。结果是每周期单元的离散布洛赫模式
重叠，不提供有限焦斑或聚焦光学系统模型。光栅位移应采用数值积分，
因为解析平移方法仅能在同一级内部消去出射相位。

## Scanning the receiver during exposure / 接收模式横扫曝光

Use the same aperture.json and mode.json from the preceding sections.
Run `node tests/crossedgap.cjs --installed-exposure` for the 1.5-period
case or use the installed Python interface. 沿用前两节的两个输入文件，
可选择上述命令复算 1.5 周期样例，或使用以下 Python 入口。

```python
import json
from os_photonics import solve
with open("aperture.json") as f:
    q = json.load(f)
with open("mode.json") as f:
    mode = json.load(f)
q["select"]["pair"].update(coherence=[0,1], radius=0)
q["select"]["analyzer"]["mode"] = mode
for speed in (1080000, 720000, 0):
    mode["exposure"] = dict(duration_s=0.001, velocity_nm_s=[speed,0])
    if speed != 1080000:
        q["select"].pop("compare_harmonics", None)
    s = solve(q)["result"]["selection"]
    r = s["pair"]["reference"]
    print(speed, r["nominal_W"], r["exposure"]["interference_W"],
          r["exposure"]["energy_J"])
    if "refinement" in s:
        print(s["refinement"]["combined"]["worst_W"])
```

A rectangular exposure of positive duration T is centered at the specified
center_nm. The receiver moves laterally with constant velocity v in nm/s.
The device, mode polarization and shape, axial plane, monochromatic source
and input coherence remain fixed. This is a quasistatic power average.
Do not combine it with grating drift. The model omits detector dynamics,
frequency conversion, read noise and finite footprint effects.

在 center_nm 位置对称开启时长 T 的矩形曝光，接收模式沿横向以恒定速度
v（nm/s）移动。器件、模式偏振与形状、轴向平面、单色光源和输入相干度
保持固定。采用准静态功率平均，不可同时指定光栅漂移。不包括探测器动态
响应、频率转换、读出噪声和有限光斑效应。

First sum the two polarization contributions to the mode amplitude
within each order. For distinct orders i,j the shared Bloch carrier
cancels. Multiply their power cross term by

    cycles = (m_j−m_i) v_x T / P_x + (n_j−n_i) v_y T / P_y
    factor = sin(π cycles) / (π cycles)

Use factor=1 at zero, including motion perpendicular to the order
difference. Its sign matters. The result in selection.analyzer.mode.exposure
lists beat pairs by zero-based position in the admitted order list.
No displaced scattering solves are required.

先在各级内部相干合成两个偏振分量对模式的贡献。不同级之间的公共布洛赫
载波抵消，功率交叉项乘以上式的有符号因子。零周期时取 1，包括运动方向
垂直于级次波矢差的情况。selection.analyzer.mode.exposure 按入选级列表
从零编号，列出级对与拍频周期数，无需额外位移全波求解。

nominal_W and range_W now refer to exposure-averaged powers. The same
averaging enters order selection and H=2 comparisons. The exposure
record contains midpoint with the instantaneous coupling coefficients,
diagonal for the sum of individual mode contributions without cross-order
interference, signed interference_W at nominal coherence and energy_J
per cell over T. The diagonal retains the mode weights. The separate
resolved sum measures all aperture power after analysis.

nominal_W 与 range_W 报告曝光平均功率，选级和 H=2 对照也使用该平均量。
exposure 内的 midpoint 含曝光中点瞬时耦合振幅。diagonal 仅去掉级间干涉，
保留模式权重。interference_W 为名义相干度下的有符号干涉功率，energy_J
为每个周期单元在曝光时间内的接收能量。resolved 另给出检偏后全部孔径功率。

| Travel in periods / 扫过周期数 | Mean µW / 均值 | Interference µW / 干涉项 |
|---:|---:|---:|
| 0 | 65.072 | −22.754 |
| 1 | 87.826 | 0 |
| 1.5 | 92.654 | +4.829 |

In this synthetic example H=1 at 1.5 periods gives 92.654 nJ. The chosen
approximation differs from the H=2 mean by 0.575 µW. The test reuses the
Fresnel fields and directly samples 2048 times at two incident phases,
including transverse motion that contributes only common phase.

合成样例在 1.5 周期位移、H=1 下得到 92.654 nJ。所选近似与 H=2 平均值
相差 0.575 µW。测试复用菲涅耳场，在两种入射相位下直接采样 2048 个
时刻，并包含仅产生公共相位的横向运动。

## Joint wavelength and angle coverage / 波长与入射角联合覆盖

Use aperture.json above and the installed Python interface. An optional
`node tests/crossedgap.cjs --installed-domain` checks the first point.
沿用前述 aperture.json 和安装版 Python 接口，也可用上方命令复算首点。

```python
import json
from os_photonics import solve
with open("aperture.json") as f:
    q = json.load(f)
select = q["select"]
select.pop("compare_harmonics", None)
select["analyzer"].update(na=0.005, axis=[
    -0.7651012059048665, 0.014503186401625725, -0.6437466911038213])
select["domain"] = dict(wavelength_nm=[580, 620], angle_deg=[2, 6])
for wavelength, angle in [(590, 5), (600, 4)]:
    q["device"].update(wavelength_nm=wavelength, angle_deg=angle)
    s = solve(q)["result"]["selection"]
    report = s["domain"]
    print(report["status"], s["pair"]["reference"]["nominal_W"])
    print(next(o for o in report["orders"] if (o["m"], o["n"]) == (-1, 0)))
```

Use pair_power with a lab_axis aperture. Supply closed intervals containing
the solved point, keeping the azimuth, periods, exterior and gap indices
fixed. Degenerate intervals are allowed. For each order, u = n_in sin θ
and vacuum wavelength λ give transverse momentum in units of k₀

    K = u (cos φ, sin φ) + λ (m/Px, n/Py).

The rectangle in u and λ maps to a parallelogram. Its largest |K| occurs
at a corner. Since λ is positive, its smallest |K| lies on an edge,
including a possible collapsed segment. Compare |K|² with each of the
three squared indices. Include potentially open orders outside the
current H square using component bounds. The search box is limited to
625 orders. A cutoff, near-grazing order or missing open order gives
unresolved, even if the nominal receiver is empty.

适用于 pair_power 和实验室固定轴孔径。给出包含当前求解点的闭区间，
允许单点区间。方位角、周期、两侧外介质和间隙折射率固定。上式给出
归一化横向动量。入射动量与波长构成的矩形映射为平行四边形。模长最大值
在角点，波长为正时最小值可在边上取得，也包括退化为线段的情形。
分别与前侧、间隙、后侧的折射率比较。按分量界限搜索截断外可能传播的
级次，搜索框最多 625 级。即使当前孔径为空，掠射、跨截止或缺失的传播级
也会给出 unresolved。

For orders open across the whole receiver-side patch, the direction
dot product with the cone axis is concave. Check the four corners for
the minimum. For the maximum test each edge's semicircle extremum and
the cone axis itself when attainable. best and worst give angular
margins and their operating points. Positive margins are inside.
Margins within 10⁻¹⁰ rad of the boundary and axial squared momenta
within 10⁻¹¹ × max(1,n²) of cutoff are conservatively flagged.

stable_order_mask concerns propagating labels and cone membership only.
It gives no license to reuse complex amplitudes, analyzer projections,
polarization frames, material values or the evanescent selection across
the rectangle. Check those at actual operating points. This geometry
audit adds no scattering solves and leaves the nominal status unchanged.

对接收侧全域传播级，方向与孔径轴的点积是凹函数。最小值只需比较四角，
最大值还需检查各边半圆弧上的极值及可达的孔径轴方向。best 和 worst
报告角裕量和对应工况，正值在孔径内。距边界 10⁻¹⁰ rad 内，或归一化
轴向动量平方距零不超过 10⁻¹¹ × max(1,n²) 时，保守标记为未解决。
stable_order_mask 仅表示传播级标签和孔径归属稳定。复振幅、检偏投影、
偏振基、材料参数和倏逝选级仍须在实际工况复核。几何检查无需额外散射
求解，独立于当前点的选级状态。

In this synthetic case all corners and 590 nm at 5° miss order (−1,0).
At 600 nm and 4° it hits the axis and the H=1 receiver collects
123.185 µW at zero input coherence. The narrower 599–601 nm and
3.96–4.04° box around that point has a stable order mask.

合成例中四角和 590 nm、5° 均漏收 (−1,0) 级。600 nm、4° 时该级
对准孔径轴，零互相干度下 H=1 接收功率为 123.185 µW。围绕该点缩窄到
599–601 nm、3.96–4.04° 后，传播级及孔径归属稳定。
