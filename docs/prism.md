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
