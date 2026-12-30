# Asymmetric target spectra / 非对称目标光谱

```python
from os_photonics.pupil_profile import enclose
profile = dict(source="synthetic relative spectral density", kind="synthetic",
               missing_fraction=.0002,
               knots=[[-.6,0,0],[-.1,.9,1.1],[.2,.45,.55],[.9,0,0]])
print(enclose(stack=dict(substrate_n=1.5), polarization="p", angle_deg=[47.5,47.6],
              center_nm=[531.95,532.05], profile=profile))
```

Send the same arguments as JSON to `python -m os_photonics.pupil_profile`.
For [pupil assessment](pupil_stokes.md) use
`monitor.profile(source="synthetic", center_nm=[532,532], profile=profile)`.
In a [shared budget](pupil_budget.md), provide profile and
transfer_method="profile" and omit Gaussian fwhm_nm. The existing
pilot settings, illumination tolerances and duty codes stay fixed.

Use a constant transparent stack in air with semi-infinite substrate.
Each knot gives [offset in vacuum nm, lower height, upper height].
Offset zero denotes the input anchor center_nm. It need not be the
mean or mode. Use one relative power per nm scale and strictly
increasing coordinates. Heights are simultaneous hard intervals.
Require positive integrated in-band power. Set kind to measured
only for calibrated measurements. The input assumes linear density
between knots. Point samples alone cannot establish interpolation,
detector response or bounds between knots. missing_fraction limits
the fraction of total source power outside the tabulation. Assign
any passive response to it.

## Enclosure

Express the profile as a sum of triangular basis functions, one
per knot. On a segment from x to y the contribution from the knot
at x has unit-height area |x−y|/2, centroid (2x+y)/3 and maximum
distance 2|x−y|/3 from that centroid. Use the [Taylor calculation](pupil_matrix.md)
at this centroid and radius. Its signed first-order detuning term
integrates to zero by construction even on an asymmetric triangle.
Keep the nonlinear remainder and all angle and center errors.
Combine both adjacent segments using their areas. The standalone
offset_scale range stretches offsets relative to the anchor.
Its positive common factor cancels from normalization. The budget
divides center and offsets by the film thickness factor and relaxes
these two transformed ranges independently.

For knot heights hᵢ, areas Aᵢ and transmission endpoints tᵢ, optimize

    sum(hᵢ Aᵢ tᵢ) / sum(hᵢ Aᵢ)

over the height box. At a maximum, raising a weight with tᵢ above
the optimum can only help, and lowering one with tᵢ below can only
help. Sort and test each such prefix, reversing for minima.
If every lower height vanishes, any active knot can carry the
entire band. Separate polarization and angle enclosures can allow
different knot choices, a conservative relaxation. Preserve common
Stokes state and mask in the final target calculation.

各行给出相对真空波长偏移和两个相对谱功率密度端点，零偏移只是锚点。
假定节点间线性插值并有正的带内积分。孤立采样不证明这些假设，
谱外份额另按无源性包络。用分段三角基函数的质心展开，在每一段积分
后消去一阶偏移，保留非线性余量。按透射率排序逐个切换节点权重端点，
同时处理归一化分母。各角度和偏振可放松为不同权重，但保留共同偏振
态与遮挡。只适用于正实常折射率、空气入射和半无限基底。

## Synthetic replay / 合成复算

Run `python benchmarks/pupil_profile.py` with NumPy and Node.
[Fixed profile study](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8223332686).
At 47.5° the recursive Fresnel calculation integrates every active
height corner with 12 Gauss points per segment. The p averages
.0549743 to .0550858 lie inside .0549317 to .0553063.
The target replay uses 6 then 12 Gauss points per angular axis and
per spectral segment at nominal heights. Residuals in mW agree
within 10⁻⁹ between quadratures.

| Instrument roll | Nominal mW | Fitted interval mW | 4% |
|---|---:|---:|---|
| 7° | −26.119 | −28.386 to −23.228 | below |
| −12° | 9.236 | 5.750 to 12.534 | above |
| 35° | −2.198 | −4.396 to .233 | unresolved |

This reuses previous synthetic analyzer counts. The unresolved
35° case fails the criterion, giving 2/3. No measured spectrum
was used. 沿用既有合成检偏计数，改用非对称谱形。35° 仍未决，
按原定判据仅两例成功，无新实测。

For simultaneous filter counts see [spectrometer calibration](pupil_spectrometer.md).
互补计数见[谱形标定](pupil_spectrometer.md)。
