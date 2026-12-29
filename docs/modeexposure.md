# Moving pupil and fixed mode / 运动镜面与固定接收模式

```python
from os_photonics import solve
q = solve({"task":"examples"})["modeexposure"]
print(solve(q)["result"])
```

Compare two receivers at the same normal reflection phase screen.
Use equal coherent arms with a common scalar pupil. The reference
is stationary. The moving arm has prescribed positive intensity weights
on disjoint zones. Each zone supplies an id, weight and signed z_nm
samples on one increasing times_s clock. Normalize weights to sum one.
Use [piston](piston.md) conventions for the remaining inputs, including
positive="away", interpolation="linear", window_s, theta_rad, full
rate_e_s, optional calibrated gate and vacuum wavelength_nm.

For a fixed receiver matched to the unperturbed pupil, the instantaneous
signal amplitude is A(t)=Σ wⱼ exp(4πi zⱼ(t)/λ). Project before squaring.
Mean amplitude M is the weighted sum of the zone coherences. Average
coupled power P uses all pairs of histories, including the diagonal.

    P = Σᵢⱼ wᵢ wⱼ Re ⟨exp(4πi (zᵢ−zⱼ)/λ)⟩
    temporal_variance = P − |M|²
    fractions = (1 + P ± 2 Re[exp(iθ) M]) / 4

All averages use the same shutter and gate. Multiply fractions by total
input counts for expected_e. The rejected_e are the orthogonal part of
the moving arm, not absorbed power. For an ideal area detector covering
the full pupil, set P=1 but keep M. See area_expected_e. No detector
noise, polarization change or spatial propagation. Up to 128 zones
and 10⁶ zone-pair time samples. No uncertain clocks or interpolation.
Missing time coverage returns unresolved. Spatial samples and their
quadrature weights are supplied by the caller.

633 nm 合成对照中，两半瞳等权，以相反方向作 ±158.25 nm 三角运动。
整周期 M=0，但 P 为 cos² 的平均值 0.5。固定模式的两端期望计数各
375000，另有 250000 落在正交模式。面接收两端各 500000。
两区同向运动时 M 仍为零，P=1。若两区固定相差 λ/4 位移，
则双程相差 π，M 和 P 同为零。不能只凭平均复振幅判断接收功率。
