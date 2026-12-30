# Multiple thin screens / 多面薄屏

```python
from os_photonics import solve
case = solve({"task": "examples"})["screens"]
out = solve(case)["result"]
print(out["saved"][0]["field"], out["field"], out["diagnostics"])
```

The synthetic slit transmits one of three samples, propagates 150 nm,
advances the first sample by π/2 and propagates another 75 nm. The
intermediate first sample is (2+i)/3. Replace the grids with your own
complex field and calibrated amplitude maps.

Follow [waves](waves.md) for the periodic grid, index n, vacuum wavelength,
pitches, normalization and exp(−iωt) phase. Start at z=0 with field or
tangential ex and ey. Each step first applies one optional screen at the
current plane, then propagates forward by gap_nm (zero allowed). Omit the
screen for a bare gap. Use mask for complex scalar transmission at each
[y][x] or jones for a complex 2×2 matrix per sample acting on column
(Ex,Ey). Every complex number is [real,imaginary]. Ez is reconstructed
after each screen. No interface reflections, passivity checks, pixel
averaging or resampling. A power table alone cannot define a phase screen.

The final fields are always returned. Set save to true on selected steps to
store their exit fields in saved. Step indices start at zero and z_nm is
cumulative. Compare incident and per-gap diagnostics, vary pitch and
window and check for periodic replicas and evanescent content. Changes
in forward flux at a prescribed mask do not establish absorbed power.
For incoherent mixtures supply the same steps to [coherence](coherence.md)
with method screens, placing the fields in modes. This returns final
statistics and per-mode diagnostics. Use separate screens runs for fields.

合成例在周期网格上先过单点狭缝，传播 150 nm，再将首点相位增加 π/2，
继续传播 75 nm。首面出口首点为 (2+i)/3。沿用 waves 的单位和相位约定。
每步先乘同尺寸的复振幅 mask 或逐点作用于 (Ex,Ey) 列向量的 jones 矩阵，
再沿正 z 传播 gap_nm。允许无屏或零间距。复数按实虚排列，纵向分量由角谱重建。
save 保存该步出口场，步号从零起，坐标累计。coherence 的 screens 方法
支持多模式不相干叠加。请检查采样、周期副本和倏逝波。本模型忽略界面反射，
不校验无源性，通量差不能直接当作吸收，单靠功率表也无法确定相位。
