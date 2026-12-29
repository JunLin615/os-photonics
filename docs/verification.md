# Verification and handoff / 数值验证与接续

Install from a checkout, then run these commands without network services. Preserve the commit and the original input set. Public results below use synthetic models only.

```sh
python benchmarks/references.py
python benchmarks/grating_comparison.py
python examples/robust_dichroic.py
python examples/witness_system.py
python examples/spectral_validation.py
python tests/smoke.py
```

For an installed-package check outside the repository, invoke the scripts by absolute path from a clean temporary directory. [The installed-interface workflow](../.github/workflows/smoke.yml) also runs all Node suites. The [exchange workflow](../.github/workflows/exchange.yml) installs the pinned OS Physics snapshot for the joint examples.

## Cross-method challenges / 跨方法复核

Run these scripts after installation. Every comparison here uses
synthetic inputs. A test can pass by correctly identifying a failure.

| Script | Observable and comparison | Main limit |
|---|---|---|
| [Fiber beat](fiberbeat.md) | HE11 and TM01 at 1550 nm, 2 W forward, half-core flux 0.94241 to 0.58640 W in 1 µm | Prescribed coherent modes only |
| [Disk window](fiberport.md) | Exterior TM01 tail 10.255% versus HE11 0.098% at two core radii | Requires independent exterior field limit |
| [Mirror transfer](mirror_port.md) | 633 nm double-pass bow, scalar 0.8000 versus 0.94118 with the path factor omitted | Vector prescribed fields give different values |
| [Port counts](../examples/jones_pair.py) | Eight-channel simultaneous 1% risk per experiment, peak power ratio 0.215–2.163 at 1000 incident photons/frame versus 0.928–0.947 at ten million | Rounded Poisson means with fixed calibration |
| [Slit discrimination](../examples/slit_candidates.py) | Same transmission at 600 nm for two thicknesses, distinguishable under a wider response | Decision changes with line-shape uncertainty |
| [Odd thermal moment](../examples/odd_heat.py) | Equal total absorbed powers, opposite surface moments with refinement toward the cosine solution | Pinned Physics and uniform host |
| [Angular mixtures](pupilmix.md) | Brewster-ring average and [constrained reconstruction](physicalfit.md) | Mutually incoherent rays |
| [Layer endpoints](growthcover.md) | Continuous witness-to-product ranges vs [grid ambiguity](growth.md) | Different hard and statistical error models |
| [Biased return](crystalheat.md) | Mirror circuit and distributed heat at the same absorbed power | Fixed thermal sink |
| [Open guide](rectbound.md) | Infinite-domain magnetic trial fields against slab bounds | Missing witness is inconclusive |
| [Substrate](substrate2d.md) | Ordinary and supercritical scattering under a gap change | Transparent half space |
| [Rayleigh cutoff](rayleighband.md) | Wavelength and harmonic refinement separately | Unresolved narrow lines possible |
| [Thermal scan](thermal_scan.md) | Pinned thermal history and Fresnel transmission separate lag from imposed branches at a held-out rate | Two synthetic hypotheses only |
| [Focused sphere](../benchmarks/focused_sphere.py) | Radial and azimuthal pupils, dipoles against vector spherical harmonics | Centered, axisymmetric |
| [Focused volume](../examples/focused_volume.py) | Internal Joule integral and external absorption, source centroid and receiver shift versus mean temperature | Uniform thermal host, insulated sides |
| [Conical](../tests/conical.cjs) | Complex order amplitudes against weak-contrast perturbation and planar limits | Check harmonic convergence per device |
| [Rectangular guide](../tests/rectvector.cjs) | Fourier vector modes against homogeneous PEC box and staggered grid | Enclosure is physical, not an open boundary |
| [Interface dipole](../tests/interfacebody.cjs) | Supercritical collection and reflected field against reciprocal illumination and image limit | No near-contact multipoles |
| [Detector redesign](../examples/detector_redesign.py) | 32 layers, pump angle and thickness rectangles, signal spectral integral and independent table reader with --export | Nominal table at 45° only |
| [Multiangle](../examples/multiangle.py) | 36 layers, 40° receiver challenge, finite source linewidth and rear admittance matching | Hypothetical materials, no manufacturing evidence |
| [Joint calibration](../examples/calibrated_dichroic.py) | Shared wavelength offset and independent ellipsometry rows | Discrete hypotheses for one specimen |
| [Cavity](../benchmarks/cavity_pole.py) | Complex scattering and half-power width against characteristic matrices | Wider fit fails passivity |
| [Periodic strip](../benchmarks/yee_strip.py) | Window, time step and mesh compared to discrete outgoing solution, then Fourier orders | Both polarizations exceed mesh tolerance |
| [Finite array](../benchmarks/strip_array.py) | TE/TM finite and infinite lattice, independent Fourier discretization and PML changes | Continuous spectrum samples, not efficiencies |
| [Focused cylinder](../benchmarks/line_focus.py) | Uniform pupil Fourier moments predict collected, scattered and absorbed powers | Uniform host and invariance along y |
| [Phase reversal](../examples/focus_heat.py) | Equal absorbed power and mirrored thermal first moment | Uniform quadrant reconstruction |
| [Index witness](../examples/index_witness.py) | Bulk dispersion, thickness compensation, polarized power and lossy band integral | Fixed lines, independent errors |
| [Open cylinder](../benchmarks/open_cylinder.py) | Harmonics, finite differences and TE/TM integrals, field and cross sections | TM staircase error |
| [Guide cascade](../benchmarks/guide_pair.py) | Unsplit box vs guided or all propagating channel connections | Omitted near fields and reflecting walls |
| [Two-axis heat](../examples/finite_heat.py), [sphere](../examples/sphere_heat.py) | Transfer to pinned Physics receiver and compare with first spatial moments | Homogeneous conductivity and insulated sides |

在已安装环境运行链接中的脚本，热学两项另需安装 exchange 工作流固定的
OS Physics 提交。对多层膜先分清前膜与有限基底，再检查输入谱和量子效率。
薄档 p 偏振在 50°、1 mm 裸背面、中心 532 nm 的合成高斯光源下，谱宽从
100 GHz 缩至 5 GHz 时泄漏从约 14.25% 升至 15.84%。多角度脚本按 p 波
导纳几何平均设计假设后膜，再以允许全部往返相位的区间上界检查 532 nm。
另在 531.99–532.01 nm 内同时包络角度和膜厚，区间外的 5 GHz 高斯谱尾按全部透射估计。信号另按非相干返回、厚档前膜、
标称后膜及 40° 入射复核，不能外推到全部角度和材料批次。

## Interpreting the checks / 如何解释检查

The [reference script](../benchmarks/references.py) emits JSON containing quantity, unit, computed and reference values, absolute discrepancy and regression threshold. Dimensionless ratios use unit 1. At a 1 to 1.5 interface the tangential field reflection is −1/5. Flux normalization gives transmission 24/25. Geometric summation of the incoherent internal reflections gives a two-surface reflectance of 1/13. A quarter wavelength in vacuum gives field i. A 300 nm vacuum delay gives 300/299.792458 fs. A uniform lossless Bragg section at resonance with coupling times length equal to one gives tanh²(1). A 45° half-wave plate swaps the axes. An equal-area antiphase pupil cancels on axis. Reinjection tests normalization using a computed eigenmode, so it is not an independent eigenvalue reference.

解析与极限对照按物理量分别报告误差。阈值仅用于识别回归。模式回注核对归一化，不能独立证明本征值正确。Python 与 CLI 使用同一内核，二者一致只能说明接口一致。使用者仍需结合输入不确定度与实际分辨率选择设计裕量。

## Which difference changes the decision? / 哪种误差会改变判断？

1. [Witness and product](calibrate.md) — Run witness_system.py. A single
   witness does not distinguish three low-index scales. The 0.99 scale
   fails the leakage limit and 1.01 fails throughput even though both
   fit the witness. Test the product separately. [Inverse fitting](inverse.md)
   illustrates a second ambiguity when deposition rates are uncertain.
2. [Power tables](response.md) — Inspect grid status separately from
   wavelength interpolation. The example at 500 nm hits a grazing order.
   For phase-sensitive work inspect [complex matrices](spectralports.md).
   Linear combinations can preserve passivity and introduce apparent loss.
3. [Scattering](spherecheck.md) — Compare geometric volume and extinction,
   scattering and absorption separately. The 32-cell sphere scattering
   error changes from −8.46% to +0.33% with volume matching. A good
   single result is insufficient evidence of spatial convergence.
4. [Optical mapping](wavefront.md) — Exact displacements at sparse nodes
   still leave pupil integration error. [Voxel mapping](voxelheat.md)
   preserves total watts while shifting the depth centroid.

分别改变样品映射、材料工艺、波长网格、空间离散和接收网格。单层见证片
无法判定成品双波段指标。光栅查表时需同时检查波长插值和全波网格。
等体积近似可能显著改变散射误差。热光联算应同时核对总功率、空间重心、
节点分配以及光学积分误差。合成结果不能代替真实制造误差与仪器校准。

With the [pinned Physics snapshot](https://github.com/JunLin615/os-physics/tree/bc789470e3305e43513e86fc8b3b9399725fafab)
also installed, run the following checks. These exercise a known thermal
gradient and projected heat transfer independently. They do not model
the temperature distribution of the voxel scatterer.

```sh
python examples/thermal_curvature.py
python examples/voxel_sheet.py
```

另行安装上面固定提交的 OS Physics 后运行这两项。前者给定温度梯度，
后者只核对投影热源，两者没有联立求解体素散射体内部的温度场。

## Selected reproducible evidence / 可复查的证据

| Study | Observation | Remaining limit |
|---|---|---|
| [Witness to cone](https://github.com/JunLin615/os-photonics/actions/runs/52529394966) | Nominal D500 leakage 0.039790 W and signal 0.701261 W | Eight discrete signal lines and synthetic transfer |
| [Thermal curvature](https://github.com/JunLin615/os-photonics/actions/runs/52528962352) | Axial Strehl discrepancy 0.106516 → 0.001813 under pupil refinement | Known quadratic shape |
| [Voxel sheet](https://github.com/JunLin615/os-photonics/actions/runs/52529965472) | 3.8772 pW projected, node fraction discrepancy ≤ 5.56×10⁻¹⁷ | Depth centroid shifts −6.874 nm |
| [Coherent table](https://github.com/JunLin615/os-photonics/actions/runs/52529784900) | 480 nm transmission near −1 between +1 endpoints | 0.002514 W/m numerical deficit |
| [Dichroic screening](https://github.com/JunLin615/os-photonics/pull/39) | D490 passes screening but leaks 20.35% at 50° p with −1% thickness | Discrete angles and wavelengths |
| [Spatial absorption](https://github.com/JunLin615/os-photonics/actions/runs/52522448291) | 1.40238 mW total, one node shifts from 438.58 to 379.44 µW | Pixel quadrature affects spatial assignment |
| [Reflected probe](https://github.com/JunLin615/os-photonics/actions/runs/52524552540) | Plane-removed RMS changes from 1.77 to 3.41 pm at fixed source quadrature | Coarse thermoelastic grids |
| [Voxel scattering](https://github.com/JunLin615/os-photonics/pull/46) | 57-cell sphere overestimates scattering by 1.70% and absorption by 2.03% | Shape and local-field errors |
| [Collected orders](grating_comparison.md) | TE and TM collected wattage differences against a finer stripe basis at 12° | Invariant stripe only, unresolved higher orders |
| [Lattice](https://github.com/JunLin615/os-photonics/pull/66) | Fourier and axial refinements affect cross-polarized power differently | Finite basis and factorization |
| [Slab facet](https://github.com/JunLin615/os-photonics/pull/63) | Doubling window changes R by about 0.000234 | Finite radiation channels |
| [Deposition map](https://github.com/JunLin615/os-photonics/actions/runs/52525084185) | 0.09 weighted reflectance and 0.75 weighted passing fraction | No production-yield inference |

Each row links to its own revision. Rerun the current code before transferring a historical result. Use [the project plan](../PLAN.zh-CN.md) and [handoff issue](https://github.com/JunLin615/os-photonics/issues/7) to locate remaining work. Input files, calibration evidence and raw measurements may stay local. No entry in this table validates performance on actual hardware.

每条记录对应链接中的特定提交，升级后应重算。优先核对开放边界、全波离散、温度与形变的空间收敛和留出预测。所有对照均为合成数据或数学参考，未作实物性能结论。
