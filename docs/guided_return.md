# Installed guided return / 安装态导向支承回传

```sh
python -I -m os_photonics --python-guide guided_return
python -I -m os_photonics --python-example guided_return | python -I -m os_photonics.guided_return
```

Install NumPy and SciPy in the same environment for computation.
The example runs offline without Node or OS Physics. The Python entry
is `os_photonics.guided_return.compare(**request)`. Keep source metadata
with the request. The output is calculated, even if some inputs are
measured. For individual kernels and derivations see the
[guided support guide](guided_modulation.md).

The homogeneous block spans the origin to size_m. The front face z=0
receives uniform absorbed power and axial force over pump_m. Both pump_m
and the independent, uniformly weighted probe_m are [[xmin,xmax],
[ymin,ymax]] in metres. Use [DC, cosine peak] for heat_W and force_N,
with a common positive frequency_Hz. Positive force is along +z. Heat
must stay nonnegative. All transverse motion is constrained, the rear
has fixed displacement and bath_K, and sides are insulated and shear
free. Use constant isotropic E_Pa, nu, alpha_per_K, density_kg_m3,
mass_per_s damping, conductivity_W_mK and volumetric capacity_J_m3K.
The undeformed stress-free reference is at bath_K.

The weak probe enters from vacuum normally along +z, with tangential
electric field and exp(−iωt) convention. Enter positive real substrate_n
and transparent layers in incident order. At reference_K use index n,
thickness_nm, absolute dn_dK and fractional expansion_per_K. The film
locally follows the support temperature and back displacement. Its
expansion also moves the front reference plane. Film loading, stress
optics, slopes and thermoelastic feedback are omitted.

Enter positive integer coarse settings. The second solve doubles all
four. thermal_order sets both inclusive lateral cosine limits for
temperature, divisions the uniform front interpolation intervals per
axis, path_order both support path limits and quadrature the Gauss order
per probe axis. The global peak rise interval tests the upper endpoint
of valid_K after adding bath_K. Nonnegative absorption cannot cool
the periodic support below the bath.

- `unsupported` identifies missing optional numerical packages.
- `out_of_range` means a peak lower estimate exceeds the material range.
- `unresolved_range` means a peak upper estimate cannot confirm coverage.
- `unresolved` reports carrier or sideband changes exceeding
  limits.absolute + limits.relative times the fine field magnitude.
- `within_limits` covers only this two-grid comparison. Check model
  assumptions, small-signal linearity and other refinement paths separately.

Complex [real, imaginary] fields refer to the original front plane,
normalized to incident amplitude. The carrier is evaluated at mean
conditions. Positive and negative are first-order coefficients multiplying
exp(+iΩt) and exp(−iΩt), respectively. Each includes separate support and
coating terms plus total. The thermal estimate covers the whole block,
including areas outside the probe.

[Registered example](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8225184954).
Run `python -I tests/guided_return.py` and, in the pinned example
environment, `python examples/guided_return_check.py`. Six synthetic
frequencies meet both refinement and independent Airy comparison budgets
of 1% plus 1e−9. At the bundled frequency the fine peak rise interval
is 1.36–2.34 K. Multiplying both loads by 10 or 100 exceeds the specified
310 K ceiling. The supplementary 5× check remains unresolved.

用顶部两条命令读取说明并运行离线样例。计算只需同一环境内的 NumPy 和 SciPy。
输入须保留来源，输出属于计算结果。均质长方体从原点至 size_m，前面 z=0。
泵浦和探针均为米制两轴区间。吸收功率和沿 +z 的力各填直流量与余弦峰值，
共用正频率，功率不得为负。后面固定位移与浴温，侧面绝热且无剪切，全域
限制横向位移。材料参数见上文，以浴温为无应力参考温度。

真空沿 +z 正入射弱探针。透明层从入射侧起排列，参考温度下给出折射率、
厚度、绝对折射率温度系数和相对膨胀系数。膜后面随支承位移，前面另计
膨胀。忽略膜层加载、应力光学、坡度和热弹反馈。

粗算的温度截止阶、前面插值分段数、光程截止阶和探针高斯阶数在细算时
全部加倍。全域周期温升峰值下界超过温限则越界，上界无法确认则未决。
通过范围检查后，比较载波与两侧带总场。预算为绝对项加相对项乘细算
复振幅模。通过仅说明本次加密变化在预算内。复数为实虚部对，以入射振幅
归一，参考原前面。正负侧带按包络时间因子区分，分别列支承与膜层贡献。
六个合成频点均通过 1% 加 1e−9 的加密与艾里对照。样例频点的细算温升
为 1.36 至 2.34 K，十倍与百倍载荷越界，补充的五倍检查未决。
