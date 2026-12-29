# Mean temperature rises of a sphere pair / 双球稳态温升

```json
{"task":"pairtemp","host_W_mK":0.6,"spheres_W_mK":[1.5,4],"order":32,"atol_K":1e-8,"device":{"radius_nm":50,"gap_nm":25,"indices":[[1.6,0.01],[1.45,0.02]],"wavelength_nm":532,"heat":{"irradiance_W_m2":1000000,"nodes":6}}}
```

Run `python -m os_photonics < request.json`. The device is a
[dimer](dimer.md) request with heat enabled. The host extends to infinity
with zero excess temperature. Each region has constant, isotropic positive
conductivity in W/(m K), with continuous temperature and normal flux,
no contact resistance and no feedback on absorption. All temperatures
are **rises** in K. Sphere order follows the original centers, increasing z.
Only azimuthal order zero contributes to either average because the
thermal geometry is rotationally symmetric. Integrate the optical rings
directly, with no voxel interpretation.

For radius R in m, separation D between centers, host conductivity k,
and sphere conductivity h, form the source moments
pₙ = ∫ (r/R)ⁿ Pₙ(cos θ) dW / (4πkR) from the local heat increments.
Let yₙ and uₙ be outgoing and regular incident boundary coefficients.
Matching the harmonic interior correction to the source potential gives

    yₙ = [(2n+1) k pₙ + n(k−h) uₙ] / [(n+1)k + n h].

Translate the other sphere's outgoing n into incident degree l by
binomial(l+n,n) (R/D)^(l+n+1), with sign (−1)ⁿ for a source above,
(−1)ˡ for a source below. The surface mean is p₀+u₀. Averaging the
interior Green function adds ∫ [1−(r/R)²] dW/(8πhR) for the volume mean.
isolated_volume_K holds this same optical source fixed and sets u₀ to
zero. other_monopole_K retains only the other sphere's total power.

## Numerical scope

Set ρ=R/(D−R)<1. Absolute translation row sums are ρ^(l+1), and
reflection factors have magnitude below one. The outgoing coefficients
are bounded by M=2 max(p₀)/(1−ρ), since |Pₙ|≤1. For maximum omitted
translation row sum t over retained degrees and maximum fixed-point
defect e, retained coefficient errors are at most (e+tM)/(1−ρ).
This also covers the incident mean error by one more translation.
thermal_bound_K reports this estimate for fixed positive quadrature
sources, in exact arithmetic. The code pads the tail subtraction by
1e−14 but does not enclose floating-point rounding. Optical truncation,
material assumptions and source quadrature errors are excluded.
Check heat_status and repeat with more heat nodes and optical modes.
The result is unresolved if the heat calculation fails its own checks or
the thermal bound exceeds atol_K. Near contact the bound degrades rapidly.

[Tests](../tests/pairtemp.cjs) compare the host-matched solution with
direct inverse-distance integration. For a central point in a host-matched
sphere with unit isolated surface rise next to a perfectly conducting
uncharged sphere, the image and compensating monopole give a correction
−(R/D)⁴/[1−(R/D)²]. Both orientations are checked.

合成算例中两球体平均温升约 0.533 与 0.740 mK。若在相同光学热源下
仅保留自身贡献，则分别为 0.290 与 0.639 mK。前球的相互作用项约
0.243 mK，对方总功率点源近似给出 0.248 mK。32 阶热截断和迭代误差估计
约 2.15×10⁻⁹ K，不含光学热源和材料误差。这里不预测局部热点或瞬态温度。
