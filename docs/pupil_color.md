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
