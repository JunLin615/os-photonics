# Finite reflection near total internal reflection / 临界角附近的有限光束

```python
from os_photonics import solve
q = solve({"task":"examples"})["criticalbeam"]
for pol in ("s","p"):
    r = solve(dict(q,stack=dict(q["stack"], polarization=pol),
                   distance_nm=100000))["result"]
    print(pol,r["status"],r["R"],r["shift_nm"],r["centroid_nm"])
```

Use a [film](film.md) stack at one vacuum wavelength, signed angle_deg
and one polarization. Transparent incident and exit media require
n_inc > n_sub. Use the incident face as z=0, reflected beam in z<0,
positive distance_nm = −z, and positive x toward positive incident kx.
Use exp(−iωt). All lengths are nm. The source field is invariant in y.
The incident **power wave** at the surface has flat angular phase and
Gaussian envelope exp(−x²/w²), w = waist_nm. For a broad angular spread
this normalization differs from imposing the same Gaussian on Ex or Ey.

The integration variable p = kx/k₀ has power weight W with center
n_inc sin θ and standard deviation 1/(k₀w). Renormalize within ±8
standard deviations. Use the spectral centroid convention, with the
tails assumed negligibly tapered. The incidence support must propagate
and cannot cross a lossless internal cutoff. Split at both possible
substrate critical points. Use a square-root coordinate on each side,
including the exact [critical exit](film.md) at the endpoint.

For complex tangential reflection r, R is the power-weighted mean
of |r|². The reflected normal-flux centroid at the entrance is

    shift_nm = −∫ W Im(conj(r) dr) / (k₀ ∫ W |r|² dp).

This is the first spatial moment for a real incident power-wave
envelope, without dividing by r at Brewster zeros. The derivative of
the real exterior admittance gives no phase contribution. At distance
L add L times the reflected-power weighted mean of p/√(n_inc²−p²).
centroid_nm includes that geometric propagation. above_critical is
the incident weight beyond cutoff, even for absorbing coatings.

Use even panels per segment (8…1024, default 64), then double.
Integrate complex quadratic interpolation and power with Simpson's
rule. status sampled means both centroid changes are within
position_atol_nm (default 0.1) and power changes within power_atol
(default 1e−6). These differences cannot exclude missed narrow fringes
or phase aliasing. A near-dark reflection can make position unreliable.
There is no finite detector, back face or material uncertainty model.

At 600 nm, 1.5 to 1, w=30000 nm and the exact central critical angle,
half the incident power is above critical. The bare s and p
reflectances are 0.897512 and 0.801606. The respective Goos–Hänchen
shifts are 2056.42 and 5130.14 nm. A single central plane wave would
give unit reflectance and a singular phase slope. Run
`node tests/criticalbeam.cjs` for independent Fresnel derivative
integrals, sign reversal and a coated energy check.

按入射面的功率归一化高斯角谱积分，宽度 w 为振幅降至 1/e 的半径。
反射光在负 z 侧，距离取正。shift_nm 是入射面处法向能流质心的横向位移，
centroid_nm 还包括传播几何项。超过临界角的入射功率占比与镀膜反射率应分开。
算例中中心方向恰在临界角，单条光线的相位导数发散，有限光束的位移仍然有限。
采样加密检验无法排除未采到的窄共振。输入只支持半无限透明基底。
