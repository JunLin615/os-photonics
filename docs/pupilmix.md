# Angular and spectral depolarization / 角谱与波长平均

```python
from os_photonics import solve
q = solve({"task":"examples"})["pupilmix"]
for rays in (q["rays"][:1], q["rays"]):
    r = solve(dict(q, rays=rays))["result"]
    print(r["matrix"], r["physics"]["depolarization_index"], r["within_line"])
```

For mutually incoherent plane waves, give source, side R or T,
device (task film or oblique, layers and optional positive constant
incident_n and substrate_n for real ports), and rays. Each ray supplies wavelength_nm,
angle_deg from +z in [0,90), azimuth_deg from +x toward +y and positive
weight including source spectrum and angular integration. Normalize
by the sum of weights. The selected port must propagate. This is an
ideal power collector without a rear surface or mutual interference.
Use [crystalfocus](crystalfocus.md) for a coherent focused field.

The normalized input Stokes vector is identical on every ray in a
transported pupil frame. Rotate x,y into radial and azimuthal components,
tilt the radial component into positive tangential p and apply the power
Jones map. On return undo the tilt and azimuth in the same lab convention,
including a p sign change from the [beam-following](polarchain.md) reflected
frame. Rotate material axes with the plane of incidence. Use Cxy=(U+iV)/2.
The result maps total incident Stokes watts to collected Stokes watts.

For each non-dark ray normalize its Mueller matrix by its own M00 and
weight by its fraction of total unpolarized throughput. The weighted mean
squared Frobenius distance to the normalized overall matrix, divided by
three, equals 1−D² for pure Jones constituents, with D the [Mueller](mueller.md)
depolarization index. within_line groups by exact wavelength and sums
deviations from the line means. between_lines compares those means with
the overall mean. closure checks the variance identity. A zero response
returns dark without this decomposition. Correlated angular and spectral
sampling can put angular changes in the between-line term. Neither term
identifies an intrinsic material mechanism.

合成布儒斯特环形瞳取四个等权方位角，界面从空气到 n=1.5。
反射时仅 s 分量保留，平均矩阵为 (5/13)² diag(1,1/2,1/2,0)/2。
单条光线 D=1，合并 D=1/√6。[测试](../tests/pupilmix.cjs) 另用
四面体检偏功率反演，及 300/600 nm 整波与半波片混合检验光谱项。
改变孔径再复测可检验特定角谱假设，单次未分辨读数不足以判定材料退偏。

### Reflection with an absorbing load

For oblique devices on side R, substrate_n may also be [n,k] with
positive n,k (see [oblique](oblique.md)). Use a source label documenting
the applicable spectral range. A fixed pair applies across all rays. A sourced material model instead resolves each ray at its own wavelength.
For polarchain supply the provenance in device.source. An absorbing
half-space cannot be selected as the outgoing transmitted power port.

Oriented Lorentz terms rotate with the sample into each incidence frame.
At normal incidence changing the arbitrary azimuth cannot change the
returned matrix in lab axes. The [test](../tests/pupilmix.cjs) checks
all entries for crossed oscillator axes and checks the signs of the
U,V submatrix against the complex bare-interface Fresnel amplitudes.
Before using [partial Mueller bounds](res2.md), normalize by the
nonzero M11 and use the same axes for sample and detector. A transported
pupil frame is generally different from individual ray p,s axes.
