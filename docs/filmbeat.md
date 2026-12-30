# Finite-exposure film dissipation / 膜系拍频耗散

```python
from os_photonics import solve
q = solve({"task":"examples"})["filmbeat"]
out = solve(q)["result"]
print(out["deficit_J"], out["dissipated_J"], out["closure_J"])
period = 600*606*1e-9/(6*299792458)
print(solve(dict(q,window_s=[0,period]))["result"])
```

Use distinct coherent lines at normal incidence with a common linear
polarization, vacuum wavelength_nm, incident power_W per line and
phase_rad at the entrance face at t=0. Provide source, clock, and
window_s on that clock. Both exterior indices are real positive numbers,
default 1. Layers in incidence order have thickness_nm and n, either a
constant real index or a sourced passive [Lorentz model](materials.md).
Use at most 64 lines. Sum one plus oscillator count over layers, then
multiply by squared line count and keep below or equal to 100000.
Steady harmonic fields exist before opening the shutter. The ideal gate
retains difference frequencies and rejects optical sum frequencies as
in [wavebeat](wavebeat.md). It does not switch the source on.

[Film](film.md) supplies complex scattering and internal amplitudes.
For strength B, resonance ω₀, damping ratio g and r=ω/ω₀, define
D=1/(1−r²−i g r). For each ordered pair multiply Eᵢ Eⱼ* by
B Dᵢ Dⱼ* and then by

- ε₀ (1+rᵢ rⱼ)/4 for potential plus kinetic energy density,
- ε₀ g ω₀ rᵢ rⱼ/2 for dissipated power density.

Add the nondispersive background electric and magnetic field energy
to storage. Use the real part after adding beat phases. The code
normalizes field products by incident admittance and area via the input
watts. Integrate each internal forward/backward product analytically
from the less attenuated endpoint, and each time factor with a sinc.

deficit_J equals incident minus reflected and transmitted energies.
Subtract dissipation and the change of stored energy to get closure_J.
balanced checks nonnegative energies and closure within 10⁻⁹ of scale_J.
Inspect conditioning separately in cancellation regimes. unresolved
retains diagnostics. incoherent_J uses steady single-line absorptance.
Do not infer temperature or a microscopic thermalization time here.

合成 600 和 606 nm 各 1 mW，经 3 µm 洛伦兹层和 90 nm 透明层。
0–30 fs 内，入射减反射及透射约 −2.8834 aJ，耗散为 +3.1649 aJ，
膜内储能减少约 6.0483 aJ。负差值来自储能释放。安装测试另对振子
速度平方在深度及时间上作复合 Simpson 积分，并以整拍周期核对
稳态吸收和分窗可加性。不涉及真实材料、样机或超短脉冲开启瞬态。
