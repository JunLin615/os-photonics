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
and 10⁶ zone-pair time samples. Use exact synchronized clocks. For uncertain motion see below.
Missing time coverage returns unresolved. Spatial samples and their
quadrature weights are supplied by the caller.

633 nm 合成对照中，两半瞳等权，以相反方向作 ±158.25 nm 三角运动。
整周期 M=0，但 P 为 cos² 的平均值 0.5。固定模式的两端期望计数各
375000，另有 250000 落在正交模式。面接收两端各 500000。
两区同向运动时 M 仍为零，P=1。若两区固定相差 λ/4 位移，
则双程相差 π，M 和 P 同为零。不能只凭平均复振幅判断接收功率。

## Signed area exchange / 带符号面位移交换

Use the [pinned piston replay](piston.md) with Photonics
a8b29a46f748fb49e3b6919a4553e75cb50d446b. Interpret each synthetic
sensor weight as the intensity of a matched launch and receive mode.
For z=X V(t) the double moment uses two independent pupil coordinates
X and Y but the same time. Expand exp(i K (X−Y)V) through order 14.
Use the binomial moments of X−Y and the clipped temporal moments of V.
Compare to 4 and 12 quadrature nodes along the full 20 mm horizontal
extent. The surface is uniform in the other direction.

同一时间的全瞳相位必须一起计算。独立抽取两个时刻会得到
|M|²，丢失时间方差。两个传感器的模式功率比分别约 0.99960601 和
0.99967165。相对面接收，两个端口合计少约 0.394 和 0.246 个
期望电子。这一解释使用合成权重，无实物接收模式或实测读数。

## Common and differential errors / 共模与局部运动误差

For interpolation="bounded_acceleration" each zone needs a
motion_bound as in [piston](piston.md). Optionally give common_bound
in the same format. It bounds one *identical* additional displacement
error relative to the piecewise linear histories. Per-zone bounds
cover the remaining errors. Do not allocate shared calibration error
to the common term without evidence of identical displacement.
The gate must be known. Missing bounds leave the result unresolved.

For the mean amplitude add the common and local bounds. In each
pair difference the common error cancels at every time. Add the two
local bounds and propagate the resulting coherence radius with
the pair weight. Report the nominal result and outer intervals.
The lower power bound also respects P ≥ |M|². Separate extrema
need not be attained together. The spatial quadrature is taken as
given and receives no error allowance.

633 nm 两区静止名义值均为零，若只有共同偏移 ±25 nm，
P 仍严格为 1，但相移 π/2 的端口读数有不确定度。若两区另有
相反的局部偏移 ±10 nm，瞬时 P 可降至 cos²(4π×10/633)。
共同加速度界也只影响对外部参考的干涉，不改变内部相位差。

## Incomplete illuminated area / 有效瞳面覆盖不足

Supply coverage with a source and minimum_weight f in [0,1] for
the fraction of the matched intensity represented by all zones
together. Relative weights within that sample remain known. Use
illumination-weighted coverage, not a fraction of detector pixels.
The rest of the moving arm remains illuminated with unknown phase.
The reference covers the full pupil. Omission assumes full coverage.

For f<1 the nominal subset result is shown as known_subset_nominal.
Only the intervals refer to the whole receiver. For unknown fraction
u=1−f, bound the unknown contribution to the time-dependent signal
amplitude by u. Apply the triangle and reverse triangle inequalities
to its weighted time norm before squaring. Apply the same bounds to
the reference plus or minus the known signal, using u/2 after the
combiner. Also allow the measured zone histories their stated errors.
Finite precision padding is included. Different endpoints need not
be achievable simultaneously.

在 θ=0、已知区域静止且匹配时，若只知至少 80% 的强度权重，
全瞳模式接收功率比可为 0.36 至 1。固定模式暗端分数可达 0.04，
面探测暗端可达 0.20。让剩余区域与已知部分同相或反相可复现两端。
若直接将已知部分归一化到全瞳，会错误报告暗端必然为零。
