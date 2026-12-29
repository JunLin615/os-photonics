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

### Continuous pupil check / 连续瞳面对照

Run the same thermal_curvature.py exchange example. For the uniform
square with quadratic phase, the continuous axial Strehl equals
|∫₀¹ exp(−iau²) du|⁴, where a = 2παg(L/2)²/λ. Integrate the exponential
series through degree 20 in a (a ≈ 1.18, absolute field remainder below
10⁻¹⁸). The 25 raw nodes reproduce the *sampled* coherent sum, yet the
axial Strehl differs from the continuous value 0.778663 by 0.106516.
Fitting piston, tilt and defocus from the quadratic solid solution and
resampling the known quadratic shape gives the following estimates.

| Square divisions per axis / 每轴分段 | Axial Strehl / 轴上斯特列尔比 | Absolute error / 绝对误差 |
| ---: | ---: | ---: |
| 4 | 0.672147 | 0.106516 |
| 8 | 0.750210 | 0.028453 |
| 16 | 0.771440 | 0.007223 |
| 32 | 0.776850 | 0.001813 |

运行相同的 thermal_curvature.py 联算，以上式积分的幂级数作独立参照。
直接用 25 节点与相同采样的相干求和一致，连续瞳面积分却有明显误差。
用二次位移解拟合平移、倾斜和离焦，再加密光学积分，误差约按二阶下降。
该重建依赖已知二次形状，无法从稀疏测点恢复任意高频变形。
This reconstruction assumes a quadratic shape. It cannot recover
unsampled higher spatial frequencies of arbitrary deformations.

## Fixed matched receiver / 固定匹配接收

Run `python examples/bow_probe.py` after installation. Set
incident_z_sign to +1 (default, incident toward +z) or −1 (incident
toward −z as in the [Physics mirror](mirror_port.md)). This sign
multiplies 2n cos θ Δz. Retain bench coordinates and displacements in m.

Optional matched.irradiance_W_m2 specifies nonnegative incident normal
flux per surface area. The scalar receive mode has the same magnitude
profile and reference_opd_m (default zero), specified as optical path
in m and subtracted once. Power weights are area times irradiance,
normalized by their sum. Sum exp(i k₀ (OPD−reference)) with these
weights. The complex amplitude includes piston and tilt. Existing
piston and plane diagnostics remain area weighted. For absolute
differential path bounds opd_error_m, each unit phasor moves by at most
2 sin(min(π,k₀ error)/2). Sum weighted chord lengths for a disk radius.
The relative power interval excludes quadrature and unmodeled optics.

沿用固定匹配高斯接收，入射方向 −z，权重为面积乘法向辐照度，
不改变原有面积拟合。真空波长 633 nm，u=2r²/w²，形变为
±25.1863(u−1) nm（远离光源为正）。已知参考光程 c(u−1) nm 时，
连续接收功率比为 1/(1+a²)，a=2π(±50.3726−c)/633。
c=0 时正负弯曲均约 0.80000，复振幅互为共轭。c=25 时分别约
0.94035 与 0.64114。给每点 1 nm 光程误差仍能分开这两个合成假设。
脚本另检验 128→512 环积分误差，u>24 的光功率比例为 exp(−24)。
仅限径向对称的合成相位屏，不含矢量端口、参考标定误差以外的
系统偏差或一般面形反演。
