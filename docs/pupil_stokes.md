# Shared polarization and obscuration / 共用偏振态与瞳面遮挡

```python
from math import sqrt
from os_photonics.pupil_stokes import SharedMonitor
layers = [dict(n=n, thickness_nm=500/(4*sqrt(n*n-.5))) for n in [2.15,1.45]*8]
a, b = [.73,.75], [-.01,.01]
design = dict(source="synthetic two lobes", target_nm=532, pilot_nm=600,
              stack=dict(layers=layers, substrate_n=1.52), limit=.04,
              target=[dict(u=a,v=b,incident_W=.5),dict(u=b,v=a,incident_W=.5)],
              tiles=[4,4], angle_panels=16)
monitor = SharedMonitor(**design)
print(monitor.recipe())
reading = dict(reading=[.947,.953], gain=[.995,1.005], offset=[-.002,.002])
assessment = dict(readings=dict(negative=reading), calibration_source="synthetic",
                  weight_error=1/510, chromatic_error=.005,
                  shift_u=[-.0001,.0001], shift_v=[-.0001,.0001])
print(monitor.assess(**assessment))
print(monitor.known_mask(Q=1,U=0,keep=[1]*16+[0]*16))
```

For the CLI send design and optionally assessment as fields of a JSON
object to `python -m os_photonics.pupil_stokes`. See
`python benchmarks/pupil_stokes.py` for the synthetic checks.

## Source and observation

Use the [weighted monitor](pupil_weighted.md) with its pre-coating
scalar survival, simultaneous calibration errors, registration and
power residual conventions. Here omit polarization on the target
rectangles. One normalized source Stokes vector applies across the
entire target. Q is laboratory x minus y power and U is +45° minus
−45° power, each divided by total power. Optional closed intervals Q
and U default to [−1,1]. Include analyzer and normalization errors
and record their origin in calibration_source. degree_max in [0,1]
bounds the degree of polarization. The circular component is
unobserved and drops out for the specified transport, isotropic
coating and power detection without an output analyzer.

Assume uniform power per projected area within each target rectangle,
incoherent directions, state-independent pupil weights and a scalar
mask. Use air incidence from +z through the listed layers. Rotate
the source basis from +z to each forward direction by the shortest
rotation. For azimuth φ, pulling local p back through this rotation
gives (cos φ,sin φ). Thus the local p fraction is

    f = (1 + Q cos 2φ + U sin 2φ)/2
    T = (1−f) Ts + f Tp.

A relay with retardance, polarization-dependent losses or effective
basis rotation needs its own transport. The pilot monitors the stop
alone. A shared polarization across wavelengths is unnecessary.
Design duty codes using the unpolarized average of the s and p
envelopes. Use the full allowed source set for assessment.

## Correlation across a continuous pupil

For any fixed mask, registration and film, the transmitted power
residual is affine in the **same** Q and U. Maximizing over masks
therefore gives a convex function of the source state. Bound all
states by testing vertices of an outer polygon in the Q,U plane.
Intersect the calibration rectangle with tangent half-planes of
the degree disk. In the first quadrant the normal is
(1−t²,2t)/(1+t²) for t=i/N, i=0,…,N−1, with the other three
quadrants obtained by rotations. Use rational clipping. N is
tangents, default 4. Empty physical intersections give incompatible.

Some outer vertices are unphysical. Evaluate the affine extension
there **without clipping f**. Its extrema over each tile occur at
azimuth endpoints or stationary angles. Use the whole azimuth range
if the tile contains the origin. Combine both f extrema with all
corners of the continuous [s and p power bounds](anglebound.md),
then optimize shading and translation as for the weighted monitor.
Only after that take the worst vertex. independent_W relaxes the
common state by combining all vertices locally first. Intersect
the two valid outer bounds to get residual_W. Neither the vertices
nor the reported extremes are necessarily feasible. Optical and
azimuth estimates use ordinary floating point with padding.

known_mask takes a single physical Q,U pair and one known area
survival mean per tile in recipe order, in **target** coordinates.
Its residual interval permits arbitrary within-tile shading. Use
it to replay explicit alternatives. It does not condition on or
check pilot readings.

## Two lobes, different decisions / 两瓣照明对照

Each lobe has 0.5 W. The one active duty pattern has equal integrated
weight on both lobes. The table gives upper bounds on transmitted
minus 4% of surviving power in mW. Use independent normalized gain,
offset and reading allowances as above. These are hypothetical.

| Weighted reading | Q range | Shift radii (u,v) | Common | Independent |
|---|---|---|---:|---:|
| 0.95 | [−1,1] | 0.0001, 0.0001 | −5.628 | +19.271 |
| 0.95 | [−1,1] | 0.003, 0.001 | +0.301 | +19.398 |
| 0.50 | [−0.1,0.1] | 0.003, 0.001 | −0.859 | −0.792 |

The wider registration at 0.95 remains unresolved. Doubling N to
eight moves its upper endpoint to +0.268 mW. At 0.50 the separate
Q interval illustrates useful extra information from a calibrated
source monitor. It is not inferred from the stop reading.

Even exact knowledge of a different input, pure x, leaves the
0.50 case undecided. At perfect registration either lobe alone
gives this reading. Keeping only the first gives a residual interval
[6.891,9.643] mW, only the second [−19.542,−19.116] mW. A separate
Rodrigues rotation of a three-component field followed by 16-layer
characteristic matrices gives +8.61734 and −19.12129 mW at 16 × 16
midpoints per lobe, then +8.61771 and −19.12128 mW at 32 × 32.
The benchmark also checks an elliptic Jones vector across the azimuth
seam. This is a separate synthetic geometry. The previous 0/3
registered shading study is unchanged.

采用[加权监测](pupil_weighted.md)的校准与配准模型，目标区不再指定
逐区偏振。实验室归一化 Q 是 x、y 功率差，U 是正负 45° 功率差。各区
共用同一个源状态，给出同时有效的校准区间与偏振度上限。将正 z 方向
的基底沿最短旋转输运到各入射方向，在局部 p 上的功率占比如上式。
在各向同性膜系和不检偏的功率收集下，圆偏振分量不影响结果。这里不含
额外相位延迟、偏振相关渐晕或方向间相干性。

图案按非偏振均值设计。评估时用偏振度圆盘的外切多边形与校准框相交。
每个顶点都先求全瞳的遮挡和配准外界，再合并各顶点。外接顶点可在物理
圆盘外，必须保留仿射延拓。independent_W 是允许各处独立变化的放松界。
known_mask 用目标坐标中的逐块保留均值及给定 Q、U 复核具体假设，不验证
辅助读数。普通浮点计算不能替代严格舍入证明。

在 95% 读数和窄配准范围下，共用未知偏振态即可排除高泄漏，放宽配准后
仍未决。50% 读数时，理想纯 x 入射下分别只放行两个瓣中的一个，读数相同
而结论相反。若另有独立校准支持 Q 在 ±0.1 以内，则是不同的入射条件。
所有对照均为合成，未改变原预登记 0/3 的结果。
