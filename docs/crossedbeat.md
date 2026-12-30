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

## Recover a common phase and check a held aperture / 相位标定与留出孔径

Run `python examples/beat_readback.py`. The script prints a JSON line
per model with request and result. Retain the optical inputs and
per-gate settings with the coefficient sets. Pass a request object to
`python -m os_photonics.beat_calibration` or call
`os_photonics.beat_calibration.infer(**request)`. This small Python
evaluator needs only the coefficient triples and calibration data,
without a new field solve.

For each gate provide a unique id and coefficients_J in constant,
cosine, sine order. All gates must share the same additive phase δ,
positive gain g, additive baseline b in joules and phase clock.
Supply closed intervals gain and offset_J. Use one to six fit gates
with hard reading_J intervals and saturated=false. Include zero to
four holdout gates. Their readings are optional. A saturated fit
gate blocks inference. A missing or saturated holdout reading leaves
the prediction available without a joint verdict.

For each response f(δ), the recorded signal is g f(δ)+b.
Include the baseline as a zero-response gate. For reciprocal gain
u=1/g the necessary and sufficient condition for a common baseline is

    fᵢ(δ) − fⱼ(δ) ≤ (upperᵢ − lowerⱼ) u

for every pair. Compare each resulting lower bound on u with every
upper bound. Each comparison clips phase arcs with a single sinusoid.
Report fit arcs on [−π,π]. Bound each held reading independently by
bisecting an extra one-sided constraint. The reported interval spans
possible gaps. Test a supplied reading by adding both limits, and
joint_compatible by adding all available held intervals together
when every held reading is usable. Repeated checks do not refit the
reported phase arcs. Numerical slack helps with cancellation but is
not directed rounding. All coefficient and phase commands are assumed
exact. The calculation neither estimates additive drift nor validates
the underlying spatial truncation.

在出射面后 1450 nm 处施加三次已知相移，合成公共相位误差 0.55 rad，
增益 1.02，零点 0.03 aJ，每次读数误差限 0.005 aJ。
两种模型均可拟合。移至 50 nm 留出位置，完整场预测相容，只保留
传播级次的模型不相容。原始读数由同一 H=1 结构重新求场生成，
用于检验相位、标定与模型截断的区分能力，未验证真实器件。

## Shared shutter delay / 公共快门延迟

Run `python examples/beat_timing.py` after installation. Replay its
request object with `python -m os_photonics.beat_timing < request.json`.
For ordered vacuum wavelengths x,y in nm, moving a rectangular exposure
later by t seconds adds 2π c (1/x − 1/y)t to the second-line phase,
with c in nm/s. A single beat pair measures only this sum with the
common unknown phase δ. Each pair has its own constant positive gain
and baseline. Its gates use the same format as the calibration fit above.
Nominal coefficients include propagation and commanded phase shifts.

Clip the prior rectangle in (t,δ) against every surviving phase strip
including whole turns. Keep the polygons, since separate interval
projections lose correlations. Holdout pairs are evaluated separately
against the original zero-based region indices and jointly for a single
common point. A saturated holdout leaves the joint decision unknown.
The numerical guard on each strip is 1e−12 times one plus the largest
absolute projected phase on that polygon. Regions may meet at a wrap.
Assume exact frequencies, gate widths, relative phase commands and
stable common timing. Independent phase offsets per pair or clock drift
invalidate this interpretation.

合成数据直接移动 30 fs 的矩形快门，并给每对谱线的第二条加上相同的
0.4 rad。每组用三个相移读数，误差限 1e−32 J。先验 ±300 fs 内，
200 和 100 fs 拍频周期留下约 −167、33、233 fs 三个解。留出 125 fs
一组仅与 33 fs 相容。区间外仍可有周期重复，不能据此确认绝对时刻。
