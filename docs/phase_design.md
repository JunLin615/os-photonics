# Quantized broadband film synthesis / 宽带膜系量化设计

    python -I -m os_photonics --python-example phase_design | python -I -m os_photonics.phase_design

Use phase_design.solve with a source note, film_phase stack (incident side
first, semi-infinite substrate), one closed bounds_nm pair per layer and
a common tick_nm from zero. See [delay](delay.md) for fixed-angle spectral
derivatives, tangential amplitudes and phase planes. Each targets node gives
vacuum wavelength_nm, angle_deg, s or p polarization and a targets map.
Set R, T or r/t followed by .phase_rad, .gd_fs or .gdd_fs2 to
[target, absolute tolerance]. Add optional layer offsets in offset_nm to
model correlated process errors at each sample. Bounds apply to setpoints.

The search minimizes summed squared normalized errors using projected
gradients, taking the shortest signed phase difference. Each of steps trials
expands the step radius after improvement or halves it otherwise. Compare
rounded initial and optimized recipes, then try up to polish single-tick moves.
A score is unavailable if any requested phase observable is undefined.
Inspect individual rows in node then target order. Pass requires every limit.
Use the returned stack for further calculations. Holdout nodes are scored
only after selection. Save the request with the result. Neither the local
minimum nor unsampled conditions are certified.

从入射侧按顺序给出膜系，厚度上下界限制标称设定，量化步长从零起。
各工况可加逐层制造偏差，同时指定反透功率、相位、群延迟与色散目标和
正绝对容差。相位按最短圆周差，零幅处无定义。先做局部连续搜索，
量化后逐层尝试一个步长。所有目标逐项满足才通过，留出工况不参与搜索。
安装后运行 tests/phase_design.py，用独立递推法的合成双色及偏差目标
恢复有损双层，留出失败也保留。不能保证全局最优或样点之间的表现。

Top-level status includes both fabricated and held targets. 总状态同时计入量化与留出工况。
