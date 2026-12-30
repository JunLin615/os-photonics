# Coherent beat energy / 相干拍频能量

```python
from os_photonics import solve
q = solve({"task":"examples"})["wavebeat"]
print(solve(q)["result"])
period = 600*606*1e-9/(6*299792458)
print(solve(dict(q,window_s=[0,period]))["result"])
```

Supply distinct coherent vacuum wavelengths, each with peak ex,ey in
V/m as [real, imaginary] pairs on the same [y][x] periodic grid at z=0.
Use the same physical phase origin t=0, source, clock, pitches in nm and
transparent host n as in [waves](waves.md). Specify lower z_nm (default
zero), positive depth_nm and a rectangular window_s in seconds on that
clock. Up to 64 lines and 200000 sample-line pairs counting both line
indices. Keep phases moderate. Inspect per-line sampling diagnostics.

Integrate over one whole transverse period. Only equal spatial orders
pair and opposite lateral faces cancel. lower_forward_J and
upper_forward_J are signed energies in the +z direction. Keep difference
frequencies of the analytic fields and omit sum frequencies. This is
an ideal optical-cycle averaged observable for a detector passing the
beats and rejecting optical carriers. It does not describe arbitrary
subcycle shutters. incoherent_upper_J drops all distinct line pairs.

Each ordered pair contributes half the real part of Eᵢ × Hⱼ* times
exp(−i Δω t). Integrate in time with the exact midpoint phase and sinc.
Integrate the volume terms analytically along z, including decay.
The cycle-averaged energy contains a quarter of the real part of
μ₀ Hᵢ·Hⱼ* + ε₀ Dᵢⱼ Eᵢ·Eⱼ* with that same time factor. D is n²
for a nondispersive medium. For undamped Sellmeier oscillators use

    Dᵢⱼ = 1 + Σ B (1+C/(λᵢ λⱼ)) / ((1−C/λᵢ²)(1−C/λⱼ²)).

This includes oscillator kinetic and potential energy. It equals the
divided difference of ω εᵣ, including its derivative on the diagonal.
Using phase permittivity alone would lose stored energy. Check
closure_J = lower_forward_J − upper_forward_J − final_J + initial_J.
absolute_scale_J sums magnitudes for cancellation diagnostics.

合成 600、606 nm 同相平面波经过 3 µm 透明色散介质。0–30 fs 内，
流入约 3.3510×10⁻²⁹ J，流出约 3.5345×10⁻²⁹ J，储能减少补足差额。
不相干相加只得到约 1.8004×10⁻²⁹ J 流出。整拍周期内交叉项消失。
安装测试另按时间中点积分核对入口，并以两条倏逝波验证短窗可有
反向能量交换，整拍周期平均法向功率仍为零。边界处场已给定，
不含光源反作用、材料损耗、有限孔径或实际探测器响应。
