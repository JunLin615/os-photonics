# Coherent spectral grating receiver / 周期光栅拍频接收

```python
from os_photonics import solve
q = solve({"task":"examples"})["crossedbeat"]
for H in (1,2):
    r = solve(dict(q,device=dict(q["device"],harmonics=H)))["result"]
    print(r["full"]["upper_forward_J"], r["neglected_J"])
```

Specify a [crossed](crossed.md) device at normal incidence. Use the
centered rectangular pixel layout, period_nm, optional period_y_nm,
one layer or layers, real exterior indices and optional factorization.
Each pixel may use a sourced [material](materials.md). Specify up to
eight distinct coherent lines with wavelength_nm, x or y polarization,
power_W per incident cell and phase_rad at the first surface at t=0.
Keep harmonics H between 1 and 3 and the line count times layer count
times (2H+1)⁶ at most 150000. Avoid grazing orders.

Take the complex tangential transmission coefficients at the final
interface before power normalization. Reconstruct peak electric fields
on an odd (2H+1)² grid over one period with its first sample at x=y=0.
This represents exactly the retained Fourier series. Apply the
[wavebeat](wavebeat.md) observation window in the exit medium with
z_nm measured from that interface. Full retains all transmitted orders.
Radiative omits decaying orders only at the final interface, keeping
their influence inside the device. neglected_J is the signed difference
in upper-face energy. cell_incoherent_error_J compares whole-period
incoherent energy against the propagating order sum. The observation
window has no backaction. No finite-array edge model is included.

合成 750×490 nm 周期图案，600 和 606 nm 各 1 mW，0–30 fs。
在出射面后 50 nm 的 180×120 nm 窗口，H=1 和 2 分别给出约
8.329、8.406 aJ。H=2 去掉倏逝级次后约 7.017 aJ。H=1 的窗口
再向后移 1.4 µm，差值约 −0.000019 aJ。安装测试同时用均匀膜层
核对出射复场的相对相位与功率。两次截断之差不是收敛证明。

## Common phase error / 共用相位误差

```python
q = solve({"task":"examples"})["crossedbeat"]
r = solve(dict(q,phase_span_rad=[-1,1]))["result"]
print(r["phase_error"])
```

For exactly two lines, vary the second phase by an additive δ in
phase_span_rad, default [−π,π]. The reported nominal exposure still
uses the input phases. For full and radiative, phase_scan describes
signed upper-face energy as a + b cos δ + c sin δ. For phase_error
subtract these coefficient triples first. Then examine the endpoints
and any enclosed stationary phases. low and high each give the
additive phase and resulting energy. To repeat a witness add phase_rad
to the second line's original phase. Do not vary the two models
independently when diagnosing the same physical setting.

H=1 例中，保留与忽略倏逝场的两次计算必须用同一相位。共用相位下
差值约 0.0253–1.3917 aJ。分别取完整场上限与传播级次下限会得到
超过 8 aJ 的差值，两个极端相位不能同时实现。此处独立核对两个
极值相位，不假设相位服从某种统计分布。截断阶数的影响仍要另查。
