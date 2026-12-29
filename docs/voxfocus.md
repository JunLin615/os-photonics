# Focused vector illumination / 三维矢量聚焦照明

```python
from os_photonics import solve
case = solve(dict(task="examples"))["voxfocus"]
for basis in ("x", "radial", "azimuthal"):
    out = solve(dict(case, basis=basis, radial=10))["result"]
    print(out["status"], out.get("absorbed_W"), out.get("reflected_W"))
```

device is an undriven [voxeliter](voxeliter.md) request. Omit direction
and polarization. Choose power_W, provenance source, forward cone na in
the host (0 < na ≤ background_n) and focus_nm in the same Cartesian frame
as the object. Use a uniform amplitude per solid angle, with optional
integer winding charge about +z. This specifies an angular spectrum on
a reference sphere. A uniform planar pupil generally requires a different
apodization. Basis x or y is rotated toward each ray about the local
azimuthal axis. radial and azimuthal use the local eθ and eφ directions.

Write λ for the **host** wavelength. With exp(−iωt), the incident field
is the integral of A(u) exp(ik u·r) over solid angle. A contains
exp(i charge φ−ik u·focus) and is normalized to unit integrated squared
norm. Parseval in transverse momentum gives effective area λ², since
the normal flux cosine cancels the Jacobian from dΩ to dkx dky.
reference_W_m2 is power_W divided by this area, not on-axis irradiance.
The voxel solve uses this coherent field at every dipole. Per-cell watts
refer to the occupied volumes. They do not resolve subvoxel hot spots.

With scattered electric far field F(u) exp(ikr)/r, the outgoing angular
amplitude is A+iF/λ. Integrating its squared norm includes interference.
collected_W covers the illumination cone, transmitted_W the forward
hemisphere and reflected_W the reverse hemisphere. scattered_W uses
the original whole-sphere voxel quadrature without incident light.
source_balance_error_W uses the optical theorem. balance_error_W uses
the outgoing angular integral. scattering_grid_change_W compares the
two scattered integrals. fields=true retains incident and outgoing
angular vectors and exciting fields in dimensionless units.

Vary radial (Gauss nodes in θ per zone), azimuth, voxel pitch and original
voxel polar_nodes and azimuth_nodes separately. incident_norm_error
precedes discrete power normalization. Converged refers to the source
solve and its power check. Widely displaced objects, vortices and narrow
lobes may require finer angular sampling.

Run `node tests/voxfocus.cjs`. For c=cos θmax and Ω=2π(1−c), the centered
x amplitude is √Ω (3+c)/4. Radial illumination yields only longitudinal
field −π(θmax−sin θmax c)/√Ω. Azimuthal illumination cancels on axis.
A single isotropic dipole scatters half its power backward. The synthetic
1 mW example gives 68.56 nW absorbed for x and 26.46 nW for radial.
The dark point limit does not hold throughout a finite particle.

输入为参考球面上的均匀角谱，功率单位 W，焦点坐标与体素坐标一致。
积分叠加所有入射方向的矢量场后一次求解。向前收集功率包含入射和
散射的相干项。径向偏振具有轴向焦场，方位偏振的轴心场相消。应分别
加密角谱、体素和散射积分，不能用线性残差代替焦场采样检查。
