# Joint spectral power balance / 不同谱响应下的功率平衡

```python
from os_photonics import solve
q = solve({"task":"examples"})["spectralbalance"]
print(solve(q)["result"])
```

Specify one specimen, channel geometry, angle from normal, polarization
and fixed instrument setup. Each reading supplies quantity, normalized
value, hard abs_error and its own effective spectral response. The
target quantity has its own response. Use [slitbound](slitbound.md)
rows of vacuum nm and nonnegative relative weight including source
and detector sensitivity. Use fixed piecewise linear profiles, zero
outside, normalized by area. Apart from the optional wing below, no profile uncertainty, gain error,
luminescence, wavelength conversion or active media are modeled.

For collection complete, R and T include **all** reflected and transmitted
power. A is total absorption. For partial collection, R and T are the
two disjoint collected channels and U is the uncollected outgoing
power. The quantity missing always means 1−R−T, equal to A+U for
partial collection. Do not label a finite-aperture measurement complete
without independent evidence. Neither A nor missing provides a heat map.

For each wavelength let the channel power fractions be nonnegative and
sum to one. For target sign ±1, subtract a real coefficient times each
reading functional from the signed target. This gives one residual
weight per channel. Their pointwise maximum bounds the residual sum
and can be negative. Integrate the upper envelope exactly on each
linear segment by clipping each line against the others. Add the sum
of coefficient × reading plus absolute coefficient × error. Both
upper and negative carry the certificate coefficients in ids order.
A bounded search along coordinate and common directions seeks tighter
bounds. Use 1–10 sweeps (default 4), at most 16 readings, and knots
× (readings+1)² × sweeps ≤ 50000. The floating cushion does not give
directed rounding. Crossing bounds signal inconsistency or numerical
failure. Outer bounds alone establish neither feasibility nor attainment.

### Independent controls / 独立对照

Let x=(λ−500 nm)/(2 nm). The synthetic R channel has normalized weight
2(1−x), the T channel 2x on [0,1]. Both report 2/3. Subtracting
both from one would give negative absorption. R=1−x and T=x fit
both readings with zero absorption. To minimize total reflected power
put R=1 at the highest weights first, covering [0,1−1/√3]. Likewise
put T=1 on [1/√3,1]. These intervals are disjoint, so the intervening
absorbing band realizes the maximum uniform mean A of 2/√3−1.

合成反射与透射通道采用不同三角谱响应，各自读到 2/3，仍允许
平均吸收率从 0 到约 15.47%。换成相同均匀谱响应，读数 0.30
和 0.50，完全收集时吸收率为 0.20，有限收集时只能限制在
0 到 0.20。此时未检出的 0.20 包含吸收与未收集的出射光，
缺少独立证据时不能全部作为热源。

## Two-site calorimetry / 两位置量热与留出照明

Use [Photonics 8dde1f2](https://github.com/JunLin615/os-photonics/tree/8dde1f2096958b571d2e5cdd46bbe07065550b19)
and [Physics c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2).
With these checkouts in sibling directories os-photonics and os-physics,
start in os-photonics with Node.js 18+ on PATH and Python 3.10+.

```sh
python -m venv /tmp/os-cal-example
. /tmp/os-cal-example/bin/activate
python -m pip install . ../os-physics
python examples/calorimetry.py
```

Use a fresh environment path. Installation needs the dependencies
or a local wheel cache. The calculation itself runs offline.
The final study reuses the independent [two-site](calorimetry.md)
calibrations. Each 100 µW shot lasts 10 s and starts in equilibrium.
The prescribed fractions are R=0.9(1−x), T=0.9x, specimen absorption
0.04(1+x), mount heating 0.02 and escape 0.04(1−x). Here U includes
light leaving the specimen that later heats the mount. Each shot has
its own synthetic matched missing-power observation of 0.1000±0.0001
as a fraction. The thermal detector supplies readings at 1 and 10 s.
Check cooling at 15 s separately. Assume complete local thermalization,
a linear invariant fixture and no temperature feedback into the spectrum.

The falling and rising optical profiles each report 0.60 for R and T
respectively. Normalize only specimen watts by known incident watts.
Feed the flat and falling absorption intervals back into spectralbalance.
The rising response is exactly twice the flat minus the falling response.
To find such identities the solver orthogonalizes the channel differences
at the response knots, then evaluates the resulting certificate on the
whole axis. Poor conditioning can lose tightness. No dependence on a
linear absorption law is needed for the identity.

同一合成夹具下分别使用平坦、偏蓝、偏红照明。只把前两次的样品吸收
区间用于偏红预测，支架发热及逸出光分开记账。偏红照明真值为 1/15，
另以第三次量热回放核对。每次缺失功率都按该次照明独立给出，
不能从异谱反射和透射直接相减得到。无真实测量与硬件性能推断。

Read the **last line** headed `Red-weighted specimen absorption`.
Earlier lines refer to a separate 0.1 W example. Red-weighted refers to the rising weight 2x within 500–502 nm.
The three pairs are dimensionless specimen fractions. With constant
100 µW illumination and complete local thermalization, multiply by
100 to get specimen heat in µW. The 10 s exposure is part of the thermal calibration. Do not multiply
by duration when comparing powers.

| Last-line pair | Specimen heat in µW, rounded outwards | Can the 7 µW limit be confirmed? |
|---|---:|---|
| Optical readings alone | [0, 26.406] | No |
| Add flat and falling-profile two-site calorimetry | [6.554, 6.779] | Yes |
| Independent rising-profile calorimetry | [6.626, 6.707] | Held out of the prediction |

The first pair is an outer bound, not a claim of attainability.
The optical fit uses the falling R, rising T and **flat** missing
reading. The matched missing reading for each thermal shot enters
only its own thermal inversion. Even if all three missing readings
were supplied, assigning the entire 0.10 missing fraction to specimen
absorption or entirely to uncollected light would preserve those
optical data while giving 10 or 0 µW of specimen heating.

末行三组依次为仅凭光学数据的保守范围、加入平坦与偏蓝两次量热后的预测、偏红留出量热。
按上端值与 7 µW 比较。仅光学数据无法判定是否超限，加入量热后可在
上述合成假设内确认不超过 7 µW。支架发热和逸出光均不计入试样热功率。
此判断不适用于热化不完全、夹具漂移或未标定的真实样品。

### Shared spectral wings / 共用未知谱翼

```python
q = solve({"task":"examples"})["spectralbalance"]
wing = dict(group="shared", source="synthetic satellite", fraction=.1)
q["readings"] = [dict(r, response=q["target"]["response"], value=v, wing=wing)
                 for r,v in zip(q["readings"], [.30,.50])]
print(solve(q)["result"]["range"])
```

An optional wing on each reading or target specifies a known fraction
f of the normalized effective illumination in an unknown nonnegative
spectral distribution. The nominal response carries 1−f. Equal group
names require identical provenance and the same normalized wing shape,
including any instrument weighting. Reuse a group only when supported
by calibration. This models light interacting with the specimen in
the same geometry. Additive detector counts, stray paths bypassing
the specimen and uncertainty in f are outside the model.

Each group contributes one unknown vector of averaged channel fractions
summing to one. Add one constant cell per group to the envelope integral,
with weights f for the affected functionals. This relaxes any further
constraint from overlap of the unknown and nominal supports.

完全收集合成算例中，主谱相同的反射与透射读到 0.30 和 0.50，
两者各含 10% 同形未知谱翼。主谱吸收率为 (0.20−0.10 A翼)/0.90，
范围 [1/9,2/9]。若谱翼独立，两个谱翼可分别全反和全透，
上限变为 1/3。若目标本身包含同一个 10% 谱翼，吸收率为 0.20。

### Aperture control on a dichroic / 二向色镜漏收对照

```sh
python examples/multiangle.py --export envelope.json
python examples/window_probe.py envelope.json
```

Use the synthetic lossless 36-layer front stack and rear coating of
[window_probe](bandwindows.md), 50° p, incoherent internal returns.
Combine triangular lobes at 532 and 532.2 nm in ratio 95:5. Measure
collected reflection with this profile and transmission with 25:75
and 0:100 profiles. Set independent absolute limits of 0.0001.
Subtract 2.8 times the latter transmission from 3.8 times the former
to recover the desired transmission. Including reflection, the
missing-power half width is 0.00076.

Deliberately leave 0.3% of reflected power outside the receiver.
A positive missing fraction then coexists with zero absorption.
When the readings cannot distinguish two channels, a certificate
for their sum also suggests an upper bound on either component.
The solver tests this pooled direction against the original target
envelope. Do not add the two individual upper limits.

若错误声称收全出射光，反演的吸收率下界超过 0.002，与无损膜系
矛盾。按有限孔径建模，吸收可为零。这里漏收比例是人为设置，
反演只使用三条读数及其响应和误差，未使用已知配方或漏收比例。
两组积分节点之差仅用于数值检查。
