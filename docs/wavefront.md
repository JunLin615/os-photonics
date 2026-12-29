# Reflected wavefront / 反射波前

Use the wavefront example from solve({"task":"examples"}). For a full synthetic thermal calculation install both packages as in the README and run `python examples/reflected_probe.py`. It crosses two absorption quadratures with two thermoelastic grids, then samples the same fifteen locations on each entrance plane. The result is a sensitivity check. Neither the structural mesh nor the optical pupil is certified converged.

For a nominal xy mirror with +z into the stack, the first-order reflected optical path change is 2 n cos(angle) Δz. Use incident_n (default 1), angle_deg (default 0), vacuum wavelength_nm and positive area_m2 quadrature weights. Full bench displacements are in metres. Do not also add pose, residual sag, or any display scaling. A weighted plane fit separates the mean piston and two path gradients (m/m). The residual is in metres. Both piston-only removal and full plane removal report area RMS, peak-to-valley, phase samples and squared magnitude of the area-averaged phasor.

This assumes coherent uniform illumination with spatially constant reflection amplitude. The axial intensity ratio is relative to an ideal flat pupil, at the nominal direction or after an ideal phase-ramp correction. It is not a search for the peak in an aberrated image. The model omits clipping, slope-dependent amplitude, polarization changes, multiple reflections and lateral motion. Resolve phase variation spatially before trusting coherent sums.

使用右手 bench 坐标，+z 指向膜系。输入真实位移和面积权重，不重复叠加位姿、残余面形或显示放大。按 2 n cos(入射角) Δz 计算双程光程差，分别去除均值与最佳拟合平面。报告的归一化轴上强度基于均匀相干照明，不代表搜索后的最大像强度。合成联算固定十五个观察点，分别改变热源积分细分和结构网格，尚未证明收敛。
