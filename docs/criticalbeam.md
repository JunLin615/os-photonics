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

### Phase alias control / 厚层相位混叠

A leading transparent spacer matching the incident index contributes
a pure round-trip phase. Remove all such layers analytically and
restore 2 × spacer_nm × slope to the remaining interface_shift_nm.
Thus shift_nm refers to the original face. For the remaining layers
phase_step_rad bounds a single bulk round trip variation on one fine
step by summing 2 k₀ d max|p| / min|q| times that step. Above π/2
flag unresolved. This condition cannot rule out sharp resonant feedback.

At 48°, w = 3 mm, 600 nm, n_inc = 1.5, n_sub = 1, use an incident-index
spacer of thickness 8π w / tan(48°). One round trip changes phase by
almost 2π per fine step for 64 initial panels. Both grids can return
about 431 nm without the geometric correction. The full entrance
shift is about 150.797 mm including 430.649 nm at the reflecting
interface. Changing the spacer index to 1.5001 requires resolving the
actual interference again.

入口折射率完全匹配时，先移除均匀段再按反射能流加权的传播斜率恢复往返位移。
两级网格可能同时漏掉整周期。对其余层检查每步单次往返相位变化，超过 π/2
时标为未解决。这项检查仍不能排除高精细度共振。

### Hidden reflection turns / 采样间的相位绕转

On each fine step enclose the complex reflection in a disk. The real
and imaginary parts of the outgoing longitudinal root vary monotonically
in p². Center the root disk at the midpoint in p² and take the larger
endpoint distance. Use s admittance or p impedance for the Fresnel
ratio. Bound a propagation factor using its derivative and the smallest
attenuation on that step. Carry the return through (f+z)/(1+fz)
with denominator margin reduced by both first-order radii and their
product. If the final disk misses zero with angular span below π/2,
no full turn can hide on that step in exact arithmetic.

unresolved_p records intervals without this check, including possible
Brewster zeros and poorly bounded denominators. Any such interval
prevents sampled status. Disk propagation can overestimate uncertainty.
These checks use ordinary floating point and do not bound the centroid
quadrature error.

In tests/criticalbeam.cjs a 2 µm low-index gap couples to a symmetric
328.944 nm guiding film. The isolated-guide phase condition falls
between rays. Coarse and fine centroid estimates agree within 0.001 nm
and the bulk phase step is below 0.05 rad, yet doubling panels again
changes the estimate by over 90 nm. The enclosing disk flags the
interval containing the guide condition.

逐段包围复反射系数，若无法排除两点间绕转则给出对应横向波数区间。
可能的布儒斯特零点也会被保守标记。该检查仅用于防止漏掉相位整圈，
没有给出质心求积的严格误差上界。
