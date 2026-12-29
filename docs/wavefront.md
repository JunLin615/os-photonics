# Reflected wavefront / 反射波前

Use the wavefront example from solve({"task":"examples"}). For a full synthetic thermal calculation install both packages as in the README and run `python examples/reflected_probe.py`. It crosses two absorption quadratures with two thermoelastic grids, then samples the same fifteen locations on each entrance plane. The result is a sensitivity check. Neither the structural mesh nor the optical pupil is certified converged.

For a nominal xy mirror with +z into the stack, the first-order reflected optical path change is 2 n cos(angle) Δz. Use incident_n (default 1), angle_deg (default 0), vacuum wavelength_nm and positive area_m2 quadrature weights. Full bench displacements are in metres. Do not also add pose, residual sag, or any display scaling. A weighted plane fit separates the mean piston and two path gradients (m/m). The residual is in metres. Both piston-only removal and full plane removal report area RMS, peak-to-valley, phase samples and squared magnitude of the area-averaged phasor.

This assumes coherent uniform illumination with spatially constant reflection amplitude. The axial intensity ratio is relative to an ideal flat pupil, at the nominal direction or after an ideal phase-ramp correction. It is not a search for the peak in an aberrated image. The model omits clipping, slope-dependent amplitude, polarization changes, multiple reflections and lateral motion. Resolve phase variation spatially before trusting coherent sums.

使用右手 bench 坐标，+z 指向膜系。输入真实位移和面积权重，不重复叠加位姿、残余面形或显示放大。按 2 n cos(入射角) Δz 计算双程光程差，分别去除均值与最佳拟合平面。报告的归一化轴上强度基于均匀相干照明，不代表搜索后的最大像强度。合成联算固定十五个观察点，分别改变热源积分细分和结构网格，尚未证明收敛。

## Stress-free control / 无应力曲率对照

Run `python examples/thermal_curvature.py` with both packages. A square plate has temperature increment g z and homogeneous isotropic expansion coefficient α. A displacement field with zero elastic strain is

    ux = α g z (x − L/2)
    uy = α g z (y − L/2)
    uz = α g [z² + x(L−x) + y(L−y)]/2

Its symmetric gradient is α g z times the identity. Six scalar constraints at three separated corners remove the arbitrary rigid pose. The check compares actual displacements on z=0 with the analytic double-pass optical path and an independent coherent sum on identical trapezoidal samples. Quadratic elements can reproduce this displacement exactly in arithmetic. This isolates the optical handoff and displacement approximation from the thermal solver. It does not validate the clamp, the heat-source model or the continuous pupil quadrature in the heated-plate study.

温差为 g z 的均匀各向同性薄板具有上列无应力解析解。三个分离角点的六个标量约束消除刚体自由度。保持同一组 25 个光学观测位置，用一次和二次位移单元核对光程误差与相干强度。本算例直接指定温度场，不能据此证明受夹持热板的真实边界条件或连续瞳面积分已收敛。
