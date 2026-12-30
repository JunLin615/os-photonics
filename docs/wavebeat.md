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

By default integrate over one whole transverse period. Only equal spatial orders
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
不含光源反作用、材料损耗或实际探测器响应。

## Finite observation box / 有限观察盒

```python
q = solve({"task":"examples"})["wavebeat"]
q.update(depth_nm=300, rectangle_nm=dict(center=[80,0],size=[180,200]))
for j,line in enumerate(q["lines"]):
    line["ex"] = [[[0,0]]*4]
    line["ey"] = [[[1,0],[0,1],[-1,0],[0,-1]] if j else [[1,0]]*4]
r = solve(q)["result"]
print(r["walls_J"],r["upper_forward_J"],r["closure_J"])
```

A rectangular integration window, specified in nm from the first sample,
admits beats between different transverse Fourier orders. Pair all orders
and lines, limited to 200000 ordered pairs. Integrate transverse phase
differences over the top and bottom with interval sinc factors. For
each side fix the normal coordinate at the wall, integrating the other
two analytically. walls_J uses outward signs. Subtract side_outward_J
in the closure equation. This window does not change propagation.
The field remains spatially periodic. It is not a diffracting stop.

两个颜色分别沿法向和倾斜方向传播。全周期接收时不同横向级次的交叉项
抵消，有限观察窗则保留。30 fs 内上表面通过约 6.8341×10⁻³⁰ J，
侧面净流入约 1.4711×10⁻³⁰ J。安装测试独立计算两束 TE 波的拍频相位、
横向及时间平均系数和上表面通量。不能把侧面输运解释为放大或热耗散。

For two lines, phase_scan gives upper-face energy extrema when the
second line's complex field is multiplied by exp(iδ). The optional
phase_span_rad interval defaults to [−π,π]. Coefficients are ordered
constant, cosine, sine in joules. See [grating example](crossedbeat.md)
for the common-phase comparison. 两色时可直接计算相对相位范围内的
上表面通量极值，原始能量仍使用输入相位。
