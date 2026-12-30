# Spectral polarization and leakage / 颜色相关偏振与泄漏

Run `python benchmarks/pupil_color.py` with NumPy and Node after
installation. Use `python -m os_photonics.pupil_color` with JSON on
stdin or the same arguments from Python.

```python
from os_photonics.pupil_color import solve
# See benchmarks/pupil_color.py for the three complete detector records.
report = solve(design=design, spectrometer=spectrometer, observation=pilot,
               assessment=assessment, alpha=.05, common_geometry=True)
print(report["status"],report.get("residual_W"))
```

Use a [shared pupil](pupil_stokes.md) design, including the same
uniform power per projected area and shortest rotation from +z.
Supply the [pilot pairs](pupil_counts.md) in observation, and use
assessment for calibration_source, weight_error, chromatic_error
and shift_u and shift_v. Use the [photon spectrometer](pupil_spectrometer.md)
in spectrometer, with a fixed photon_anchor_nm and a new entry
basis_stokes containing one normalized laboratory Q,U,V vector per
knot. Omit alpha from both sets of records. Split the total family
error equally. Include real uncertainty in the calibration and pilot
settings. The basis states and analyzer axes themselves are fixed
hypotheses in this model.

Each triangular spectral power component has a constant Stokes vector.
Overlapping components add **incoherently**. Equivalently, interpolate
I,QI,UI,VI linearly at the knots and normalize after summing.
A linear interpolation of normalized components would generally
produce a different source. Assume the same pupil geometry at all
wavelengths, no chromatic shift within the line and a common scalar
stop. The target defaults to the calibration anchor and unit film
scale. Optional center_nm and scale_range are intervals, and subtiles
refines target integration at fixed duty. Transferring to a different
anchor assumes unchanged spectral components and relative offsets.

## Measurements and optimization / 读数和求界

For a spectrometer frame without analyzer_quv keep the original two
detection probabilities. On rows with analyzer_quv supply positive
efficiency_T and efficiency_C values **conditional on arrival at
that port**. These curves can each approach one. The normalized
axis a sends a fraction (1+a·sᵢ)/2 of component i to T and the
remainder to C. Multiply the component's spectral detection integrals
by those factors. Only fit frames constrain the mass polytope.
The held compatibility test still uses a single mass vector for
the whole acquisition.

For every pupil cell enclose local s and p power for each component
and project its Stokes vector separately. At a fixed mask the signed
power margin is linear in the common spectral mass vector. Evaluate
every fit vertex, summing component margins before optimizing the
single stop. Take the outer interval across vertices and pilot gain
alternatives. vertex_residual_W follows spectrum.profile.mass_rays.
On holdout_mismatch the conditional_decision uses a failed hypothesis
and must not be accepted.

## Same integrated Q,U,V and opposite decisions / 总偏振相同却判定相反

[Fixed synthetic cases](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223554415).
Two equal-energy triangles span 525–526 and 538–539 nm. One is
x-polarized and one y-polarized. Both orderings have vanishing
power-integrated Q,U,V and produce identical fit-only spectral
counts. Counts are rounded means. The blue-weighted analyzer
breaks the ambiguity. The target lobe is centered at (.761,0).
Direct characteristic matrices use 12-point Gaussian quadrature
on each illuminated segment and six points on each pupil axis.
Residuals are transmitted minus 4% of surviving power in mW.

| Blue, red | Held fraction | Predicted | Direct mW | Interval mW |
|---|---:|---:|---:|---:|
| x, y | .89772 | .89537–.89867 | −9.718 | −10.609 to −6.324 |
| y, x | .10228 | .10133–.10463 | 14.009 | 10.469 to 17.787 |

Both incorrect orderings fail the holdout with the original
fit polytope unchanged. This separates these two discrete hypotheses
only. The point check shares the characteristic equations with the
enclosure. No device measurements are involved.

每个光谱三角基函数使用独立给定的实验室归一化偏振态，按非相干功率
叠加。应插值未归一化的斯托克斯分量。给出检偏向量时，两路效率分别
指到达该端口后的检出概率。用拟合行限制共同谱权重，留出失败时不得
采纳条件判断。每个顶点先合并各颜色，再求同一光阑的最坏情况。

两例的功率积分偏振和拟合光谱读数完全相同，交换红蓝偏振后，泄漏
相对 4% 的符号相反。蓝端加权检偏可排除各自的错误分配。本例只检验
两个合成假设，不证明能唯一反演任意光谱偏振。

## Continuous mixtures / 连续混合

For two calibrated polarization states, replace basis_stokes in the
spectrometer with mixture_axes, for example [[1,0,0],[-1,0,0]] for
incoherent x and y power. This asks which nonnegative powers in
**both states at each knot** are consistent with the data. For
four knots there are eight component powers summing to one.
These are integrated basis contributions. The inferred state at
a knot with zero weight is undefined. Arbitrary Q,U,V spectra
outside the line between the two states remain unsupported.

Use component_rays for vertex powers in knot order, first and
second axis consecutive. Normalize each row by its sum. The
joint_masses witness uses the same order. profile.mass_rays
sums over polarization at each knot and discards the association.
Use the component rays in the signed power calculation, keeping
one mask across both states and all wavelengths.

Above four component powers, clip the normalized simplex one
half-space at a time using rational arithmetic. Maintain all tight
inequalities at each vertex. An entering and a leaving vertex span
an edge if their smallest common face has no third vertex. Intersect
that edge with the new plane. Keep vertices exactly on a plane
even when the entire feasible set has lower dimension. Computation
can grow quickly with the number of constraints and vertices.
Run `python benchmarks/spectral_polytope.py` with SciPy for 48
independent linear-program comparisons on 4, 6 and 8 powers,
including equality constraints.

Run `python benchmarks/pupil_mixture.py` for the
[fixed synthetic mixture study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223626408).
Use the preceding equal-energy input bands. Fit the three spectral
rows and two color-filtered Q analyzer pairs. Hold out an unfiltered
Q pair. Although the power-integrated Q is zero, the photon
fraction varies slightly because the bands differ in wavelength.

| Blue x share | Red x share | Held prediction | Direct mW | Enclosed mW |
|---:|---:|---:|---:|---:|
| .95 | .05 | .49137–.49735 | −8.532 | −9.581 to −4.745 |
| .05 | .95 | .50265–.50863 | 12.823 | 9.435 to 16.629 |
| .50 | .50 | .49752–.50248 | 2.146 | 1.030 to 5.234 |

Each case retains 40 fit vertices. Increasing held T by 200,000
rejects the joint fit without changing the optical predictions.
With only the three pure spectral fit rows the residual spans
−38.170 to 45.704 mW, containing both earlier pure orderings.
The third sign was exploratory. No measurement is implied.

以两种已知偏振态为端点，直接反演每个谱节点上两种非相干分量的积分
功率。component_rays 按节点依次存放两分量，逐行按总和归一化。
零权重处无法反演偏振。用有理数逐面裁剪单纯形，保留落在边界上的点。
只拟合三组纯谱读数时，外界跨零。增加红蓝检偏读数后两个指定方向
均判对，第三例符号只作附加观察。三组留出份额和扰动负控均通过。

## Equal photon polarization as well / 连光子偏振读数也相同

Run `python benchmarks/pupil_wings.py`. The
[registered measurement design](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223720006)
follows an exploratory nominal-ray sweep. Offsets [−24,−8,8,24] nm
about 532 nm have relative power densities [2,1,1,2]. Endpoint
basis functions have half the area of interior ones. Thus the
normalized basis powers are exactly 1/4 each. Assign Q=+1 at the
two ends and Q=−1 in the middle, or reverse all four signs. Each
component has U=V=0. Both sources have identical spectral power
density. The integrated Q vanishes. So does its first moment about
532 nm by mirror symmetry. Hence even a flat quantum-efficiency
Q analyzer measuring a photon fraction gives 1/2 for both sources.

The target lobe has u=.735±.001 and v=0±.001. It is divided into
2×2 tiles with four angular panels. Set segments=8 in pupil_color
for the wide basis supports. This option subdivides each half-hat
while retaining its original unknown mass. On each subinterval
the heights L,R give area proportional to (L+R)/2 and centroid
at fraction (L+2R)/(3(L+R)). Use the larger distance from centroid
to edge for the Taylor remainder. The number of detector readings
and unknown masses stays fixed. Default segments=1.

Four spectral pairs and one unfiltered Q pair give identical
rounded counts. Their fit admits both signs of the 4% residual,
from −20.094 to +19.327 mW. The
**same** uniform 95% mask admits the
two spectra with opposite signs. Recursive Fresnel integration at
8 and 16 Gauss points per spectral segment with 3 and 5 points
per pupil axis agrees within 10⁻¹⁰ W.

| Outer knots | Direct mW | Wing share | Residual after fitting wings, mW | Held share and prediction |
|---|---:|---:|---:|---|
| x | 5.272 | .73077 | 3.165 to 7.283 | .68130 in .67850–.68310 |
| y | −6.952 | .26923 | −8.425 to −5.194 | .31870 in .31690–.32150 |

The new pair measures Q with the same filter [.9,.1,.1,.9]
in each port. A separate [.95,.1,.25,.7] filter remains held out.
Only the source assignments differ. The inference permits continuous
mixtures at all four knots, with known axes and exact synthetic
filter responses. The design search and held checks are distinct.
This study supplies no experimental validation.

两端三角基面积为中间的一半，取 [2,1,1,2] 高度后四个基分量功率相等。
两端与中间偏振相反。按镜像对称，Q 的积分及其相对中心的一阶矩
均为零，故无滤光的光子计数也无法区分两组。相同 95% 遮挡下，独立
递推积分给出相反泄漏方向。增加一次两端高透的滤光检偏后两组均能
判定，保留另一组检偏份额验证。segments 只细分光学积分，不增加未知
功率或测量数。本例基于先前探索，全部数据为合成。
