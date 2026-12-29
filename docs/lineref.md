# Two-line reference channels / 双谱线参考通道

Run `python examples/reference_channels.py` after installation. The script
compares installed Python and JSON CLI outputs for ten synthetic requests.
Retrieve the input with `solve({"task":"examples"})["lineref"]`.

All channels report **dark-subtracted calibrated equivalent powers in mW**
averaged over identical window_s on one clock. error_mW is an absolute
bound including residual dark error. response gives two nominal dimensionless
power coefficients in lines_nm order. Equivalent powers need not be
physical splitter fractions. Supply a positive reference_floor_mW and
explicit saturation flags from raw exposures. Dark levels must be supplied independently. Saturation is never repaired.

Let A be total power, x the first-line fraction, and q a flat relative
sample throughput in the science path. With flat reference coefficient r,
monitor coefficients a,b and science coefficients c,d,

- R = r A
- M = A [a x + b (1 − x)]
- S = q A [c x + d (1 − x)]

Bound A from R, x from (M/A − b)/(a − b) intersected with [0,1], then q
from S divided by the interval product of A and science response.
Reusing A loses correlations. These conservative boxes assume exact
coefficients unless response_error is provided and ordinary floating point, without directed rounding.
They are neither confidence levels nor guaranteed tight. Relative q can
exceed one. Always compare the intervals before distinguishing cases.

合成例的 R、M、S 系数分别为 (0.1,0.1)、(0.05,0.15)、(0.2,0.8)。
x=0.5、q=1 时 A 从 1 降至 0.8 mW，S/R 均为 5。
以下两例的 R=0.10、S=0.44 mW 完全相同。每个读数误差 ±0.001 mW。

| x, q | M (mW) | x 区间（约） | q 区间（约） |
|---|---|---|---|
| 0.60, 1 | 0.09 | 0.581–0.619 | 0.963–1.039 |
| 0.50, 0.88 | 0.10 | 0.480–0.520 | 0.849–0.913 |

仅有宽带参考时，保留功率和比值，无法分辨谱线配比变化与样品损耗。
参考响应成比例、饱和、错时、低参考、已知额外谱线或样品响应不平坦
均不返回 q。调用者需独立确认 only_two_lines 和 flat_sample。
隐藏的额外谱线、通道漂移和未报告的饱和无法靠三读数自动识别。
若用 [rayleighband](rayleighband.md) 估计逐线收集率，应另检验积分误差、
光谱支撑与通道标定。这里采用独立给定的合成响应。

## Reference filter calibration / 参考滤片标定

Each channel can supply response_error as two absolute dimensionless
coefficient bounds, default zero. Bound a nominally flat R by its largest
coefficient error. Widen M/A by the maximum M coefficient error before
inversion. Overlapping M coefficients permit proportionality and suppress
the estimate. Bound S at both x endpoints with both response extrema.
The resulting outer intervals may overlap even when a joint fit could
separate the cases. Overlap alone cannot establish indistinguishability.

复算脚本另以 rayleighband 的 by_line.collected 乘 0.2 模拟参考通道。
折射率 2.5 的均匀层置于空气中，500 和 630 nm，4° 发散半角，接收 NA 0.2。
100 nm 膜给出的两个 q 区间重叠。改为 200 nm，系数约为 0.2000 和 0.0989，
对应 q 区间约 [0.955,1.050] 与 [0.845,0.918]。假设各系数误差 ±0.005，
区间再度重叠。该误差为人为设定，不代表实测或积分误差界。

## Shared line powers / 共同谱线功率约束

The original x and q fields retain the simple outer boxes. The joint
result clips a triangle around nonnegative line powers (u,v) in mW.
For each reference, the minimum response dot (u,v) must not exceed
the maximum reading. The maximum response must reach the minimum reading.
These linear half-planes describe simultaneous feasibility for independent
bounded errors. Evaluate u/(u+v) and both science response extrema at
vertices_mW. A positive denominator makes the ratio monotone or constant
along each edge. joint.x and joint.q are separate projections. Mixing
their endpoints need not give a realizable pair. Shared calibration drift
across multiple exposures is outside this one-exposure model. Very thin
polygons are sensitive to floating-point rounding.

在最初的合成系数下，未乘样品因子的科学功率恰好等于 6M−R。
因此每个读数误差 ±e 时可用 (S±e)/(6M−R∓7e) 独立复核。
增大 e 至 0.002 mW，简单区间重叠，联合约束仍给出约
[0.965,1.038] 和 [0.852,0.909]。两种结果使用相同读数。
前者放宽了同一源功率在不同公式中的关联。

## Matched dark exposures / 配对暗场扣除

Instead of net_mW and error_mW, a channel may supply counts with raw_e,
dark_e, raw_error_e, dark_error_e, limit_e and gain_e_per_mJ.
The raw and dark frames must have the same duration, settings and offset.
The instrument must be linear up to the stated limit. The net power is
(raw_e − dark_e)/(duration_s × gain_e_per_mJ), since mW s = mJ.
Error bounds add before division. Either upper electron count reaching
limit_e marks saturation, even if the difference is small. Explicit
saturated=false is still required to rule out clipping of individual
frames before averaging. Inspect calibrated for converted channel powers.

合成回放取 10 ms 窗和 10⁶ 电子/mJ 等效增益。科学通道平均原始读数
4520 电子，配对暗场 120 电子，差值对应 0.44 mW。人为指定均值误差界
8 和 2 电子，不代表单帧散粒噪声或置信区间。增益按已知常量处理。
响应的谱线差异仍须计入 response。时间戳相同无法证明硬件实际同步。

## Held-out source monitor / 留出源监测通道

Optional witness uses the channel format of M. It observes the source
before the sample. Its response and reading never tighten the fit.
Project joint.vertices_mW onto this channel including coefficient bounds.
Disjoint prediction and reading return witness_mismatch with gap_mW and
suppress q. An overlap means only that this monitor did not falsify the
assumed support. Treat gaps near arithmetic precision as inconclusive.

留出反例故意给出错误的双线声明。三条线功率为 0.45、0.45、0.10 mW，
第三线在 R、M、S 的响应等于前两条的平均值，q=1 时三路读数完全不变。
留出通道对前两条的响应为 0.2、0.1，预测 [0.1465,0.1535] mW。
若第三线响应 0.4，观测 [0.174,0.176] mW，两区间间隔 0.0205 mW，
只能说明假设或数据有问题。若第三线响应 0.15，四路都无法揭示额外谱线。
已知额外谱线时须声明 only_two_lines=false，不能用留出通过替代支撑检查。
