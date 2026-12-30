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
outside, normalized by area. No profile uncertainty, gain error,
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

Install [OS Physics at c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
alongside this package, then run `python examples/calorimetry.py`.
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
