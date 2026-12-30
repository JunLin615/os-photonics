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

## Moving a fixed monitor to another spectral condition / 固定曝光的光谱迁移

Reuse monitor and assessment from the first example.

```python
transfer = dict(source="synthetic power per nm and common coating variation",
                center_nm=[531.8,532.2], fwhm_nm=[.4,.5],
                scale_range=[.999,1.001], spectral_panels=4, cutoff_sigma=4)
changed = monitor.transfer(**transfer)
assert changed.recipe()["codes"] == monitor.recipe()["codes"]
print(changed.assess(**assessment))
```

For the CLI add transfer alongside design and assessment. The returned
object keeps target_nm as the **design** wavelength. The transfer fields
describe the active target line. The original object and fixed pilot
patterns are unchanged. Each call starts from the original stack.
Use `python benchmarks/pupil_spectrum.py` for a separate dispersive
example. Its synthetic n at wavelength λ in nm is 2.15−0.0002(λ−532)
and 1.45−0.00008(λ−532), tabulated at 510, 532 and 555 nm. The first
snippet on this page uses constant indices.

Supply closed intervals for the center and full width at half maximum
of a Gaussian **power density in vacuum wavelength** restricted to
positive wavelengths, with the given total incident watts. A zero
width represents a line. The common positive coating thickness
multiplier scale_range defaults to [1,1]. It excludes substrate
thickness. Use [anglebound](anglebound.md) transparent constants or
piecewise linear tables covering the spectral core including its numerical
padding. It includes interior material knots. The remaining wavelengths
are assumed passive. Do not infer a Gaussian in wavelength from a
Gaussian in frequency without converting the spectral density.

The incident power pattern, source Stokes state, angular transport
and target stop are the same across the spectrum. Use the same fixed
pilot settings only if the stop and relevant illumination have remained
stable and the registration and chromatic mean error assumptions
still apply. A chromatic pupil shift within the line, depolarization,
spectrometer response or wavelength-dependent detector weighting
would require extra modeling.

In standard deviation coordinates x, the wavelength is
center + x FWHM / √(8 ln 2). Split ±cutoff_sigma (default 4)
into spectral_panels (default 8) equal intervals. Compute the full
wavelength range in each bin over the center and width box. Require
a positive core. For every direction tile and s or p use continuous
angle, scale and wavelength enclosures. Sum with standard normal
bin probabilities reduced by 10⁻¹⁵ per bin. These are conservative
weights because conditioning on positive wavelengths can only
increase core probabilities. Assign unassigned_fraction, including
tails and probability padding, transmission in [0,1]. The zero-width
case needs no tails. Combine spectral powers before optimizing the
one source polarization and one mask. The bounds permit different
worst coating and wavelength parameters in different bins, so
they may be loose. Ordinary floating-point estimates are used for
the Gaussian integral and film. No rigorous rounding claim is made.

### Retrospective numerical check / 事后数值核对

Use the 0.95 monitor reading, ±0.0001 direction cosine registration,
and unchanged 4% limit of the two-lobe example. The table gives upper
bounds on transmitted watts minus 0.04 times surviving watts. Four
spectral bins cover ±4σ, leaving about 0.00006334 unassigned.

| Center nm | FWHM nm | Coating multiplier | Upper mW | Sign |
|---|---|---|---:|---|
| 532 | 0 | 1 | −5.628 | below |
| 532 | 0.4–0.5 | 1 | −4.943 | below |
| 532 ± 0.2 | 0.4–0.5 | 1 | −4.418 | below |
| 532 ± 0.2 | 0.4–0.5 | 1 ± 0.001 | −3.320 | below |
| 535 ± 0.2 | 0.4–0.5 | 1 ± 0.001 | +1.863 | unresolved |
| 539 ± 0.2 | 0.4–0.5 | 1 ± 0.001 | +10.928 | unresolved |

A separate check fixes uniform 95% survival and pure x polarization.
Use FWHM 0.04–0.05 nm, fixed thickness, two spectral bins and a
fixed center at 532 or 542 nm. The continuous residual enclosures
are [−13.443,−8.769] and [+4.539,+11.517] mW. Independent characteristic
matrices use the direct dispersion law and 0.045 nm FWHM. Swapping
the axes of paired directions exchanges their p and s fractions.
Midpoint sums over each lobe and ±3 FWHM, with 6 × 6 × 24 then
12 × 12 × 48 samples, give −9.98163 to −9.97910 mW and +9.21614
to +9.22156 mW respectively. The same monitor-only assessment at
542 nm remains unresolved. The known-mask result uses additional
information that the pilot reading alone does not provide.

保持原探测器曝光和设计波长记录，另给真空波长上的高斯功率谱中心、
半高全宽和共同膜厚倍率区间。光谱限制在正波长，零宽按单线处理。
假定整条谱线共用入射功率图样、实验室偏振态、输运和目标遮挡。辅助
读数只有在光阑、光照、配准和跨谱误差约束仍有效时才可复用。频率
上的高斯谱不能直接套用。材料为透明常数或覆盖核心区的线性插值表。

将标准正态核心分段，每段取中心和线宽变化下的全部波长范围。各块
先积分连续角度、色散和膜厚界，再优化同一个偏振态和遮挡。核心外及
权重余量只用无源界。不同分段的最坏参数可不一致，故外界可能偏宽。
双瓣算例迁移到 535、539 nm 后只凭监测读数仍未决。另取窄谱、已知
均匀 95% 保留与纯 x 入射，在 532 与 542 nm 的余量确有反号。后者的
未知遮挡监测推断仍未决。均为合成诊断，不是新留出或实测标定。

For common calibration changes, see [registration budgets](pupil_budget.md).
共模变化和额外配准误差分配参见[校准预算](pupil_budget.md)。

## Refine the target without changing exposures / 固定曝光后细分目标

Pass subtiles=[2,2] to SharedMonitor.transfer or the
[calibration budget](pupil_budget.md) in Python or JSON. The two
positive integers split each original rectangle along u and v.
The default is [1,1]. Transfer always starts from the original
recipe, including when called on an already transferred monitor.

Keep each duty code, reading, weight tolerance and active pattern
unchanged. Split area, incident power and weighted area capacity
equally among that cell's children. Bound film power and local p
share on each smaller rectangle. Optimize mask survival on those
rectangles subject to the same total pilot observations, then bound
translation using all fine edges. A known_mask input remains a mean
for each **original** rectangle. For an upper bound sort its children
by decreasing upper residual and fill that mean, taking one last
fractional child if needed. Reverse the ordering for the lower
bound. The mask need not be uniform within any parent.

Run `python benchmarks/pupil_subtiles.py` with NumPy and Node.
This revisits the unresolved [35° synthetic case](pupil_roll.md).
Values are upper residuals in mW. Known fixes the actual Stokes
state and the 95% mean in each tile. Aligned and shifted keep the
full fitted region and monitor uncertainty, first with zero shift,
then ±0.0001 along each axis. The monochromatic control uses nominal
wavelength with zero linewidth. The other rows keep the full shared
effective center and linewidth ranges.

| Subtiles | Spectral bins | Known | Aligned | Shifted |
|---|---:|---:|---:|---:|
| 1×1 | mono | −.378 | +.660 | +.719 |
| 1×1 | 2 | +2.354 | +3.469 | +3.541 |
| 1×1 | 8 | +.878 | +1.951 | +2.014 |
| 2×2 | mono | −1.282 | −.297 | −.232 |
| 2×2 | 2 | +1.347 | +2.401 | +2.475 |
| 2×2 | 8 | −.071 | +.944 | +1.012 |

The shifted spectral decision remains unresolved. The changes in
outer bounds are diagnostic and need not add linearly. Two 50%
survival masks keeping opposite halves of every parent give
−1.324 and −1.037 mW by direct monochromatic integration on a
32×32 grid. The common parent-mean calculation encloses both
in [−1.911,−.415] mW.

subtiles 沿 u,v 等分原图案格子，不改变曝光或重选权值。子格平分
面积、功率和监视容量，分别计算膜系、偏振与边界跳变。known_mask
仍输入原格均值，在格内按余量排序分配可通过的面积。两种半格遮挡
具有同一均值但光学功率不同。对 35° 例的事后复算显示，单色对照
细分后可判，保留原光谱与全部拟合误差仍未决。原 2/3 结论不变。

For bounded tabulated source profiles see [asymmetric spectra](pupil_profile.md).
表列谱密度见[非对称光谱](pupil_profile.md)。
