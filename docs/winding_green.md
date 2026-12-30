# A radial Green function for one winding / 单绕数球壳径向格林函数

Use NumPy and SciPy ≥1.15. Run `python -I tests/winding_green.py` after
installation. See [the shell comparison](vector_shell.md) for the
independent boundary collocation calculation.

```python
import numpy as np
from os_photonics.winding_green import solve

result = solve(radius_nm=142.08, wavelength_nm=532, core=1.5+.01j,
               spin=1, counter=1j, winding=-1, order=10,
               radial=24, polar=22, degrees=3, cosines=[-.5, .3],
               delta_index=lambda r, u: .006*(2*r-1)*r*np.sqrt(1-u*u))
print(result["modes"], result["far_nm"][:, 0])
```

Vacuum exterior, exp(−iωt), common lab polarization (x+i spin y)/√2
for both incidence directions along ±z. Unit forward electric amplitude,
complex counter amplitude at the center. In R/2 < radius ≤ R, add
delta_index(r,u) exp(i winding φ) to the constant core index, where
r is radius/R and u is cos θ. Return an array on the broadcast grid.
The solver checks passivity at sampled radii and polar angles for
every azimuth. Check unsampled locations independently.

Term k has signed order spin+k winding. The outgoing θ,φ components
in far_nm[k−1] multiply exp(ik₀ distance)/distance and exp(i m φ).
The internal Cartesian electric_terms[k] includes k=0 and uses the
meridian points_nm. Input size parameter spans 0.5–3, real index
1–2 and imaginary index 0–0.2 as in graded_interior. The code computes
finite coefficients without assessing convergence of their sum.

## Radial integration

For background permittivity ε and index increment g, the source at
order k is 2ng E[k−1]+g² E[k−2] with negative orders zero. Use t=k₀rR.
For each TE or TM pair take a regular solution L and a solution Rₒ
matched to the outgoing vacuum wave at the surface. Decompose the
first-order source vector as L a + Rₒ b using 2 by 2 determinants.
The driven solution is

    −L(t) ∫[t,outer] a(s) ds + Rₒ(t) ∫[inner,t] b(s) ds.

Integrate the interpolating polynomials through radial Gauss nodes.
Restore the local radial term −Pᵣ/ε, including the monopole for m=0.
No azimuthal grid is needed. Large multipole orders can amplify
cancellation in the irregular waves. Check resolution separately.

Run `python benchmarks/winding_green.py` in one BLAS thread. For both
spins, windings ±1, ±2 and index scales .003 and .006, the first three
terms met the 5% complex amplitude and power criteria in all 48 entries.
The largest relative amplitude discrepancy at order 10 was 1.42e−14,
while changing truncations moved a third-order term by 0.13442%.
Sampled internal field relative differences reached 5.76e−11.
The two scales use homogeneity. The numerical paths share spherical
harmonics and physical assumptions.

本算法用均匀球的正则与外向匹配解作变参数积分，独立于边界配点的径向
离散。角向谐波、材料和边界假设相同。48 项仅核对合成有限阶系数。
两法细网接近并不消除截断误差，也没有验证体素、力矩或实测精度。
