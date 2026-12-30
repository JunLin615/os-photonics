# Overlapping spectral windows / 重叠光谱测量窗

```python
from os_photonics import solve
q = solve({"task":"examples"})["bandwindows"]
for n in [1, 2, 3]:
    print(solve(dict(q, readings=q["readings"][:n]))["result"]["mean_T"])
```

Every reading is a mean transmitted power fraction under a **uniform
vacuum-wavelength** response within range_nm. Use the same specimen,
instrument configuration, angle_deg and polarization for all readings and
the target. Supply provenance (kind, source, specimen, instrument), unique
ids, T and absolute error limits abs_error_T. Standard uncertainties from
[spectra](spectra.md) do not automatically define bounds. Use a positive
target width. No interpolation, assumed spectral smoothness, coating design
or phase information is needed. Only passivity 0 ≤ T ≤ 1 is imposed.

At all window endpoints define F(x) as the integral of T up to x in nm.
Each pair of adjacent knots constrains the increment between zero and
the spacing. A reading supplies lower and upper limits on another increment.
Encode each F(j)−F(i) ≤ c as a directed edge i to j of length c.
Shortest paths from the target start give upper limits on all differences
from that start. These distances themselves satisfy every edge, hence
attain the upper endpoint. Swap ends to attain the lower endpoint.
Negative cycles indicate inconsistent data or numerical failure.
The two segment_T lists give piecewise constant witnesses between
knots_nm. active_ids lists tight readings at each witness. A tight reading
need not be essential. guard_nm pads integral limits for floating point.
Roundoff can still affect narrow windows. No smooth physical film is
claimed to realize either mathematical witness.

合成例均为 45° p 偏振。531–533 nm 的平均透射率为 0.0100±0.0001。
仅此记录，531.99–532.01 nm 内的平均透射率可以是 0 到 1。
增加 531–532.01 nm 的同值记录，上限降为 0.51005。再增加
531.99–533 nm 的同值记录，上限降为 0.0301。独立复核可将两个
1.01 nm 窗的积分上限相加，减去 2 nm 窗的积分下限，再除以 0.02 nm。
`node tests/bandwindows.cjs` 逐窗回代两个极端响应，并检查矛盾记录。

带宽、波长轴、偏振、角度或线形误差需另行处理。对无穷窄谱线，
有限宽平均值本身不能限制单点泄漏。未覆盖波段仍保留无源范围。

## Common wavelength offset / 公共波长轴偏移

Set offset_radius_nm to a nonnegative half-width. The offset is shared
by every reading. A positive offset moves measurement windows to longer
physical wavelengths, leaving the requested band fixed. mean_T retains
the nominal calculation. registration.mean_T includes all offsets, with
low_offset_nm and high_offset_nm giving separate extremizers. Reconstruct
a witness by adding the indicated offset to each measured window and
running the nominal calculation. Limit 132 distinct nominal knots for
this option. Independent offsets and changes of linewidth are excluded.

Keep the measurement graph fixed and shift target endpoints s,t by −x.
For the upper integral bound, the shortest path either stays on the
passive baseline or enters the fixed graph at i and exits at j. Its cost
is max(0,i−s+x) + dist(i,j) + max(0,t−x−j) with i,j in nm. Reverse
s,t to bound the negative integral. Between endpoint crossings these
costs are affine with slopes −1, 0 and +1. Keep the smallest intercept
of each slope. The minimum of these three lines attains its maximum
at an endpoint or where the rising and falling lines meet. This covers
the entire offset range without selecting a calibration grid.

上述例子加上 ±0.001 nm 共用波长误差，中心窗口上限从 3.01% 增至
8.01%。±0.005 nm 时上限为 28.01%。这是已知窗宽和精确矩形线形
下的结果。只看两个偏移端点可能漏掉极端值。测试中相邻两窗
500–501、501–502 nm 的精确均值为 0.75、0.25，目标 500.5–501.5 nm。
偏移允许 ±0.4 nm 时，极值 1 与 0 分别出现在 +0.25 和 −0.25 nm。

## Shared spectral response under multiple bins / 多段光源共享响应

```python
q.update(target_nm=[530,531], readings=[
    dict(id="broad", range_nm=[530,534], T=.25, abs_error_T=0)])
q["illumination"] = dict(source="synthetic", bins=[
    dict(range_nm=[530,531], power_W=1), dict(range_nm=[533,534], power_W=2)])
print(solve(q)["result"]["mixture"])
```

Optional illumination supplies rectangular spectral power bins in the
same channel. Each power_W is integrated power. Densities add over
overlaps. The nominal calculation uses a fixed wavelength axis, at most 128 bins
and 128 readings, and at most 260 distinct knots. The separate target_nm
calculation is retained. Inspect mixture.transmitted_W for the range in
watts. The low and high segment_T lists are independent extremizers for
the **whole** illumination.

Each bin adds its density times F(end)−F(start) to the transmitted power.
For maximization route a nonnegative flow on the wavelength constraint
graph with net inflows equal to these coefficients of F. Multiplying edge
inequalities by flows and summing gives an upper bound. The kernel sends
flow along shortest paths, including reverse arcs for cancellation, until
the specified balances are reached. The final potentials give the
response witness. Negate the objective for minimization. Compare bound_W
with witness_W and inspect violation_nm. Ill-conditioned inputs can lose
precision. No directed rounding is used. Tests also enumerate binary
spectra on unit bins with integer integral constraints.

上例 530–534 nm 测得平均透射率 0.25，透射率总积分为 1 nm。
两个发光区间分别都可透过全部入射功率，但不能同时达到。联合上界
2 W 可由最后 1 nm 全透取得。下界 0 W 可将透射集中于未照明的中间
2 nm。若把两个独立上界直接相加，将多算 1 W。

## Synthetic dichroic instrument / 二向色镜测量窗设计

```sh
python examples/multiangle.py --export envelope.json
python examples/window_probe.py envelope.json
```

Use the nominal 36 front layers and one rear layer at 50°, p polarization,
with incoherent substrate returns. Hold out the 0.02 nm wide source
intervals centered at 532 and 532.2 nm, carrying 0.95 and 0.05 mW.
A direct integration gives about 23.98 µW total transmitted power.
Only the broader window averages enter the inference. Transmission is
integrated over wavelength with 32 and 64 midpoints per interval.
The maximum observed change is below 3×10⁻⁷, not a quadrature guarantee.
The same forward model generates both sets. There is no independent
measurement. The earlier receiver envelope does not apply to this source.

| Synthetic rectangular windows in nm | Upper µW at ±0.00001 | Upper µW at ±0.0001 |
|---|---:|---:|
| 531–533 | 1000 | 1000 |
| Add 531–532.01 and 531.99–533 | 74.64 | 91.82 |
| Add 531–532.21 and 532.19–533 | 25.99 | 44.08 |

按合成上限 30 µW 判定，仅在五窗且误差较小时才足以通过。
留出值低于阈值，其他方案证据不足，不能据此说器件超标。
假设波长轴准确、透射测量的绝对误差分别受限，未考虑源谱形、
膜层批次、后级成像或杂散光误差。所有端点对应同一器件同一照明角度。

## Common wavelength offset with multiple source bins / 多段光源联合漂移界

Combining illumination and a positive offset_radius_nm adds
mixture.registration. All measured windows move together. Keep the
source fixed in physical coordinates. Equivalently, shift every source
bin by the negative offset on the nominal measurement axis. Recompute
the common spectral response bounds at each setting. This calculation
allows at most 48 knots, 32 readings, 24 bins and illumination.offset_steps
from 2 to 256 (default 32). For a single target band the separate
registration.mean_T still uses continuous affine optimization.

The total transmitted power for any fixed feasible curve changes by
at most |δ| times the sum of bin densities in W/nm. Each moving interval
loses and gains equal widths, each transmitting between zero and one.
The same Lipschitz bound holds for the best and worst powers. Widen
the sampled bounds by pad_W equal to that sum times half a step.
Inspect low_W and high_W for sampled witnesses and the associated offsets.
A witness above a limit and a padded bound above that limit have different
meanings. Floating-point and model errors remain separate.

五窗、绝对误差 10⁻⁵ 的合成复算中，允许公共偏移 ±0.05 pm 时，
32 段的连续覆盖上界约 28.573 µW，仍小于 30 µW。放宽到 ±0.10 pm，
实际构造的极端响应可达约 30.995 µW，不能保证通过。此处只用
无源性，不要求极端响应可由指定膜系制造。并未推断仪器可达到这种标定精度。

## Scale and offset with calibration lines / 带校准线的波长轴伸缩与偏移

```python
q = solve({"task":"examples"})["bandwindows"]
axis = dict(source="synthetic", pivot_nm=500, gain=[.999,1.001],
            offset_nm=[-.001,.001])
line = dict(indicated_nm=532, physical_nm=[531.9999,532.0001])
for anchors in ([],[line]):
    r = solve(dict(q, affine=dict(axis,anchors=anchors)))["result"]
    print(r["mean_T"], r["affine"])
```

The physical wavelength at indication w is p + gain (w−p) + offset,
with pivot p and offset in nm. All windows share this map. The physical
target stays fixed. Each optional line supplies an exact indicated position
and a hard interval on its physical wavelength. Use at most 16 lines and
20 distinct nominal window and target endpoints. Use this option alone,
without illumination or offset_radius_nm. The top-level result stays nominal.

Clip the gain-offset rectangle with each line constraint. Split the
remaining polygon whenever a mapped knot crosses a physical target endpoint.
For either ordered pair of endpoints s,t, a path via nominal knots i,j
costs max(0,map(i)−s) + gain dist(i,j) + max(0,t−map(j)).
Also include the direct passive path. All costs are affine in each cell.
A proposed lower limit on the shortest path requires **every** cost to
exceed or equal it. Clip by those half planes and bisect the level 44 times.
Report outer limits and a feasible map at the inner level for each extremum.
The bisection gap is at most 2⁻⁴⁴ in transmission in exact arithmetic.
The original integral guard and floating-point clipping error remain.
Replay each extremum by mapping all reading endpoints and omitting affine.

合成三窗原上限 3.01%。仅公共偏移 ±0.001 nm 时上限 8.01%。
以 500 nm 为轴心再允许 ±0.1% 伸缩时，上限约 51.056%。
加一条 532 nm 校准线，物理波长限定在 ±0.0001 nm 内，上限约
3.512%。校准线只限制波长映射，不提供透射读数。不能将独立极端
伸缩与偏移任意拼合。未包含非线性波长误差、谱线形变或测量漂移。

Each line interval is widened outwards for numerical clipping.
anchor_guard_nm gives the largest padding, 128 machine epsilons
times the largest displacement term or 1 nm, whichever is larger.
This helps retain exact-line intersections. It is separate from
physical calibration uncertainty and does not guarantee roundoff safety.

独立对照依次取 500–504 nm 每 1 nm 交替全黑、全透。
501.5 nm 校准线固定，伸缩 g 在 0.95–1.05，目标为 500.25–503.75 nm。
透过宽度为 g + (2.25−1.5g) nm，两端得到平均透射率
0.492857 和 0.507143。两条不同位置的无偏精确线则固定恒等映射。
