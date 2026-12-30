# Prism gap optimization / 棱镜间隙优化

Run `python examples/prism.py` with the installed package.
`os_photonics.prism.optimize` takes a film stack without angle or gap,
a source, fixed angles_deg, a positive transparent gap_n and nonnegative
bounds_nm on actual thickness. Optional tolerance_nm is the symmetric
absolute gap error. Maximize the minimum **finite-coating absorption**
across the listed directions and any allowed placement error.
This does not infer useful guided power from dissipated power.

Insert the gap as the first layer. Every chosen ray must be evanescent
in it. Use one polarization, vacuum wavelength and coherent planar
structure. The fields use the [film](film.md) tangential convention.
A zero-thickness gap separates the two traveling amplitudes at the
gap exit. Their backward/forward ratio g is the reflection looking
into the downstream structure. Let f be the entrance Fresnel reflection,
γ = 2 Im(kz) in inverse nm and z = exp(−γ d). Then |f| = 1, and
every field beyond the gap shares the factor √z/(1+f g z) up to a
constant. Absorption scales as z/|1+f g z|². Equivalently,

    d₀ = log|g| / γ
    h = |1 + f g / |g||²
    A(d) = peak / (1 + 4 sinh²(γ(d−d₀)/2)/h).

Normalize peak from the zero-gap integrated loss. d₀ is an unconstrained
center and can be negative. For a trial minimum invert each profile,
shrink the resulting interval by the tolerance on both sides and
intersect with the allowed nominal positions. Bisect in minimum
absorption for 48 steps. worst_bracket describes that arithmetic search,
with no allowance for uncertainty in indices, gap shape or incidence.
The endpoint checks use full field solutions at the selected settings.
Ill-conditioned feedback and unresolved fields require further study.

The synthetic symmetric slab gives TE effective index 1.11491618,
hence prism incidence 48.01136°. With core extinction 0.0001 the
single-angle optimum is 692.64 nm. Add a second direction 0.01° lower,
require ±10 nm placement tolerance and search actual gaps 450–850 nm.
The selected gap is about 633.12 nm, with minimum absorbed fraction
0.76844. At both placement endpoints a withheld intermediate direction
passes 0.93, but a new direction 0.005° above nominal gives less than
0.54. Neither a continuous angular guarantee nor insensitivity to
polarization follows. For a finite coherent beam and a lossless
resonance see [criticalbeam](criticalbeam.md).

对有限组角度，优化透明倏逝间隙到有损膜系的最差吸收率。由零厚度间隙的两支波
求出下游反射，再将每个方向的最低吸收要求反解为间隙区间。先扣除定位误差再求交。
独立无损波导模式给出相位匹配角，不能直接决定有损系统的最优间隙。内部留出角
与外部留出角表现不同。这里计算膜层发热，未计算导波端口输出。

## Checking a continuous angular range / 连续角度复核

Use `verify(joint, range_deg=[angle-.01,angle], minimum=.76)`
from os_photonics.prism. The verifier requires plain real incident
and substrate indices, positive angles and evanescent gap and exit
throughout. For every angle the worst gap lies at a tolerance endpoint
because the profile has only one maximum. At both ends enclose R over
the entire angle interval by [homogeneous reflection disks](anglebound.md).
No power flows normally into the substrate, so A = 1−R here.

The example bounds absorption above 0.76 on the original angular
interval including the placement error. Extending its upper end by
0.005° yields an actual violation. The sampled optimum is still
conditional on its training angles. This test only checks a stated
floor for that chosen setting. It does not certify continuous optimality.
The enclosures assume exact arithmetic with a small numerical margin.

出射介质与间隙中均为倏逝波，法向透射功率为零。每个角度的最差间隙都在误差端点。
分别对两端包围连续角度反射率，验证原区间吸收率至少 76%。上端增加 0.005°
后有明确超限样本。此检验没有证明所选间隙在连续角度范围内全局最优。

## Bounding the best continuous setting / 角度连续优化

Use `optimize_band` as in examples/prism.py. It has the same exterior
conditions as verify. Start with the two endpoints of range_deg.
Optimizing only at a subset cannot lower the best attainable minimum.
Use that upper bound minus the requested absolute tolerance atol
(default 0.01) as a verification target for the chosen gap. A verified
target is a lower bound on the optimum. Otherwise add a violating
angle and repeat. A depleted refinement or exchange budget can leave
the design unresolved. A lower bound of zero can always follow from
passivity. Numeric brackets are conditional on the stated model and
arithmetic, including the angular enclosures.

A 5000 nm slab has adjacent TE mode directions about 47.57948° and
50.83033° in the synthetic prism. Give the core extinction 0.001 and
allow actual gaps 50–850 nm with ±5 nm placement uncertainty.
The endpoint-only design picks 227.48 nm and predicts minimum absorption
0.89159 on the two rays. At the midpoint a tolerance endpoint gives only
0.01476. Including that angle drives the nominal gap to 55 nm. Over
the full angle and placement intervals the best achievable minimum
is between 0.11213 and 0.12214. A requirement of 0.15 is therefore
infeasible **for this fixed stack and gap range**.

取两个相邻模式方向作初始样本。子集的最优最差吸收率给出上界，连续角度核验
给出所选间隙的下界。把明确违反目标的方向加入下一轮，不能把未解决的区间
当成失败样本。示例中加入中点后，最优间隙移到容差允许的最小值。即使重新选择
间隙，固定膜系下也不能在整个角度带维持 15% 的最低吸收率。

## Shared gap and p budget / 共用间隙与偏振功率

Use `exposure` with a sampled s design, incoherent ray_W in design
order, [lower,upper] p_fraction of **total** power and a positive
absolute tolerance atol_W. This answers a different question from
the minimum per angle. Sum coating heat in watts across all rays for
one physical gap. For a fixed gap sort by increasing p minus s
absorption. Allocate p watts to the most negative differences first,
up to the budget, using any remaining required minimum on the least
costly rays. The adversarial allocation can change with gap.

For each profile A = peak h/D, D = h + 2(cosh u − 1) with
u = γ(d−d₀), its second derivative is at most
2 peak γ²(1+4/h), since D ≥ h and (D′/γ)² = (D−h)(D−h+4).
Sum the larger s,p curvature per ray weighted by its watts to get M.
Any fixed allocation has a chord no lower than the smaller of the two
optimized endpoint values. Subtract M times squared interval length
over eight for a lower bound on the whole interval. Split the lowest
bound first. The upper witness includes actual p watts per direction
and a full film re-evaluation. The bracket is conditional on the gap
law and optical inputs, without directed rounding.

For the two angles 48.01136° and 48.00136° in that order, use 0.5 mW
each and exactly 20% total p. At the adverse gap 643.119 nm all 0.2 mW
of p can be in the first direction. The minimum is about 630.959 µW.
Spreading the same p power equally at this gap predicts 636.359 µW.
A 635 µW requirement can therefore fail. No phase coherence between
rays or allocation outside those directions is included.

同一个间隙作用于所有方向，仪器只给出总 p 功率比例。每个间隙先按 p 与 s
吸收率之差排序并分配 p 功率，再用曲率限制连续间隙内可能漏掉的低值。
两路各 0.5 mW 时，按方向平均分配 p 会高估示例中的最差吸收约 5.4 µW。
这项计算要求两路非相干，结果只覆盖列出的方向。

### Optimize absorbed power under the same error budget

Pass `max_designs=255` to `exposure` to vary the nominal gap within the
original bounds inset by the placement tolerance. At a trial center c
retain its adverse placement offset and p allocation. Holding these two
quantities fixed while translating the center gives a smooth response F
above the worst power at every other center. The curvature bound M gives
an upper parabola F(c) + F′(c) Δ + M Δ²/2. Its maximum over either side
of a search cell occurs at an endpoint of the cell. Bisect the cell with
highest upper bound and retain the best guaranteed power. The actual
minimum at the returned center is in `minimum_W`, the global optimum
in `optimum_W`. Both searches have finite budgets. Treat unresolved
results as inconclusive.

At 0.75 and 0.25 mW respectively, with the same 20% p monitor, the
original s-only design at 633.119 nm can fall to 617.64 µW. A gap near
653.178 nm secures about 644.48 µW under the ±10 nm placement error.
The example separately checks both polarization vertices using raw
film calls at 21 gaps. These samples check the result independently
of the analytic profiles. The continuous guarantee uses curvature.
The angular guarantee for the earlier s-only criterion does not carry
over to a different objective or to a continuous angular spectrum.

两方向功率改为 3∶1，仍允许总 p 功率在两方向间任意分配。把目标换为最大化
最差总吸收后，标称间隙从 633.119 nm 移至约 653.178 nm。固定一次实际偏差
和偏振分配得到设计上界，结合连续偏差下界判断 640 µW 目标。仅适用于
这两条非相干光线与给定膜系。
