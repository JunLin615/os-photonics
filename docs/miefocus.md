# Focused spherical multipoles / 聚焦照明下的球谐对照

Run `python benchmarks/focused_sphere.py` after installation. Use
`solve({"task":"examples"})["miefocus"]` for an editable request.
Use [Mie](mie.md) material conventions, vacuum wavelengths and radii in nm,
and [voxfocus](voxfocus.md) power_W, na and uniform amplitude per steradian.
The homogeneous sphere is centered at the focus. Only radial or azimuthal
polarization, no vortex, are supported. Both material and illumination
are synthetic in the examples.

For axisymmetric illumination the unit-normalized tangential basis is

```
f_l(θ) = sqrt((2l+1)/(4πl(l+1))) sin θ P'_l(cos θ)
```

along eθ for electric modes and eφ for magnetic modes. Project the incident
angular amplitude onto f_l by integration with 2π sin θ dθ over the cone.
The scattered angular coefficient is −2 a_l times the projection for
radial polarization and −2 b_l for azimuthal. Each mode scatters four
times its projected power times the squared modulus of the Mie coefficient.
Use the separate Wronskian loss terms for absorption. Retain the incident
top hat exactly when integrating outgoing power, including its interference
with the scattered field. collected_W refers to the illumination cone.
Compare modal_error_W to the independently integrated balance_error_W.
Increase nodes and max_order separately. Too few modes can satisfy both
power checks. The first-mode projection and hemisphere split have closed
form checks in `node tests/miefocus.cjs`.

At 532 nm, NA 0.8 in air, a 60 nm radius sphere of n=1.5+0.01i with
1 mW incident absorbs 522.81 nW radial and 49.85 nW azimuthal. The latter
has zero incident electric field at the origin. The finite particle still
samples nonzero field. [Partial-volume dipoles](voxeliter.md) give 43.12
and 46.89 nW azimuthal for 3 and 5 cells across the diameter. These errors
persist despite a power residual below 1 pW.

轴对称径向偏振只激励电多极，方位偏振只激励磁多极。用归一化的切向
球谐基投影入射角谱，吸收和散射分模式计算，再独立积分整个出射角谱。
球体必须放在焦点。算例中方位偏振的轴心电场相消，但有限球仍吸收约
49.85 nW。对照体素网格的差异反映空间近似，功率闭合不足以验证精度。
