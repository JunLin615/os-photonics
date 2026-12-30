# Verification and handoff / 数值验证与接续

Install from a checkout, then run these commands without network services. Preserve the commit and the original input set. For a separate public measurement replay, see [ReS₂](res2.md). The smoke suite includes that measured extract. Other examples here use synthetic models or mathematical references. See also the [fixed-shutter pulse energy check](polarpulse.md).

```sh
python benchmarks/references.py
python benchmarks/receiver_limits.py
python benchmarks/grating_comparison.py
python examples/robust_dichroic.py
python examples/witness_system.py
python examples/spectral_validation.py
python examples/pulse_storage.py
python tests/smoke.py
```

For an installed-package check outside the repository, invoke the scripts by absolute path from a clean temporary directory. [The installed-interface workflow](../.github/workflows/smoke.yml) also runs all Node suites. The [exchange workflow](../.github/workflows/exchange.yml) installs the pinned OS Physics snapshot for the joint examples.

## Source and coverage checks / 来源与覆盖核验

| Run from the indicated Photonics checkout | Evidence and scope |
|---|---|
| `python examples/res2.py` at 8e69222aefdb863334c362b4524d647b27acbe1c | [Public data](res2.md), [installed output](https://github.com/JunLin615/os-photonics/actions/runs/52698711424). Six entries, no instrument uncertainty. |
| `python examples/film_depth.py` at fa7d7e7f3d3eada3076c544c81bb2bb6b53086bd with Physics c02eef56d1c519d8b876d8063dbd834e85165fa2 | [Verified pair](https://github.com/JunLin615/os-photonics/actions/runs/52700451105). Synthetic fixed thermal window. Check both 14 and 15 cells. |
| `python examples/pulse_storage.py` at 2b6e0545261b01acee39bb88bc4e2f103f1fb50c | [Installed replay](https://github.com/JunLin615/os-photonics/actions/runs/52702721484). Synthetic fixed shutter, two frequency grids. |

## When does the dichroic decision change? / 二向色镜何时改变判断？

Use Photonics e3a49bab12b234fc7477193e6e6023748838f5ae for the following table.
Install this checkout once. The inputs are synthetic. Test an illustrative
8% ceiling on the 532 nm share of rear-port primary electrons. Follow
[the detailed assumptions](deposition.md#receiver-check-after-design--设计后的接收端检查).
Compare the assumptions before comparing the numbers.

| Run | What changes | What can be concluded |
|---|---|---|
| `python examples/robust_dichroic.py` | Two designs pass the original sampled screen. Add three lines on a graded coating and a detector. | D500 exceeds 8%. D510 stays below with a semi-infinite load. Both pass if evaluated just in watts. |
| Same run, Common plate | D510 gains a bare glass back. Fixed linear film gradient and input association, local coherent stacks. | 500.000 and 500.100 µm give 6.144% and 9.015%. Even a single common thickness can reverse the decision. |
| `python examples/strip_return.py` | Resolve displaced returns and side escape in x. The one-dimensional calculation drops y clipping. | For independent spots the same thicknesses give 10.111% and 10.520%. Varying the mutual coherence of the 650 nm pair still leaves both above 8%. |
| `python examples/strip_diffraction.py` | Propagate in x between aperture masks. D510, 500.000 µm, independent spots. | [Four grid/window settings](https://github.com/JunLin615/os-photonics/actions/runs/52710895747) give 10.1106% to 10.1115% by midpoint sampling. All are above 8%. This spread is empirical. |

The examples do not establish a manufacturing tolerance or an instrument
specification. Distinguish power removed at a mask from coating absorption.
The mask and open-side models do not include physical edge reflections.
The finite-grid iteration bounds do not cover geometry or sampling.

固定同一提交，按表中顺序运行。激发光在透射瓦数中的比例和它贡献的电子数
比例不同。厚度改变会移动干涉相位，横向走离还会改变接收的各谱线权重。
最后两项是一维横向模型，未覆盖有限 y 方向、侧壁反射或实验标定。
`python examples/spot_counts.py` 是另一个双谱线的监测反演问题，
勿将其中计数区间移用到本例。

### Apertures and power denominators / 孔径与分母

These subsequent synthetic checks have separate pins and thresholds.

| Installed entry and Photonics commit | Comparison | Evidence and limit |
|---|---|---|
| `python benchmarks/focused_sphere.py` at 346e3a6b1b417663116d035b9fb1d1873d698cd4 | Swap two sectors at the same radius. Both give 85% integrated pilot. | [Sector pilot](https://github.com/JunLin615/os-photonics/actions/runs/52743539907) gives 3.225% and 4.425% of original pump, 3.7941% and 5.2059% of surviving pump. Only the last pair uses the specified 4% comparison. [Calibration assumptions](voxfocus.md#two-sectors-at-one-radius--同一半径的两个扇区). |
| `python examples/strip_diffraction.py` at 38a516bda504d120ca9dc1c86532e66465236d43 | Move 532 nm alone from y=0 to +300 µm. Equal 1 mW upstream per line, D510 at 500 µm. | [Four rectangular grids](https://github.com/JunLin615/os-photonics/actions/runs/52746593878) give 10.1077–10.1100% versus 5.3159–5.3230% of rear primary electrons. Missed pump changes from 2.277% to 51.138%. The 8% decision changes with illumination at fixed film. |
| `python examples/strip_transfer.py` at 10c3a8e704a16a124651129f6972c9e65294956b with Physics c02eef56d1c519d8b876d8063dbd834e85165fa2 | Reflect the spot in y on a separate absorbing plate. Both deposit 278.798 µW. | [Mean insulated edge rise](https://github.com/JunLin615/os-photonics/actions/runs/52746241733) 0.124970 versus 0.544146 K on 13 × 9, checked against the remapped first moment. Uniform depth collapse and fixed y− bath. |

Separate mechanical checks use the same units throughout (N, N m, rad).
At Photonics 8bbf547946f13f554e0645da358e7bb890196fa5 and the Physics pin
above, `python examples/mirror_couple.py` [replays a prescribed couple](https://github.com/JunLin615/os-photonics/actions/runs/52725416992).
Zero net force still gives ±13.34256 nrad on the synthetic support.
At 552e549ea5bc0d58e0dba18195b7a1d94e78e363, run
`python examples/sphere_momentum.py` for a separate [standing-wave sphere](https://github.com/JunLin615/os-photonics/actions/runs/52745126339).
With radius 142±0.02 nm, index disk radius 0.00005 preserves a positive
force bound. Doubling that index allowance leaves the sign unresolved.
[The derivation](mie.md) excludes floating-point error.

前两项的分母分别是膜前幸存泵浦功率、接收端各谱线产生的初级电子总数。
移走激发光斑可以降低后者中的激发光占比，同时损失入射泵浦。
第三项检验空间映射，热源只含薄膜吸收。以上均为合成对照。

## Angular, timing and heat checks / 角度、时序与热源核验

Use Photonics `6b6c6071677936b767ef97dd235a95406a3f3f25` for this section.
Install the checkout and run the following from its root. Only the last
row needs Physics `c02eef56d1c519d8b876d8063dbd834e85165fa2`.
Keep the named examples separate. In particular the rear window and
the finite strip use different illumination and different geometry.

| Command | What is fixed | Diagnostic |
|---|---|---|
| `python examples/res2_holdout.py` | [Public sample 5 o1](res2.md), 600–604 nm, 30° frame hypothesis applied to 45° | Four M21 observations exceed the training tolerance, no M43 does. [Archive selection](https://github.com/JunLin615/os-photonics/actions/runs/52721358039). No uncertainty calibration. |
| `python benchmarks/strip_y.py` | [D510](strip_y.md), 500 µm, finite x, full y, equal watts per line | [Primary electron share](https://github.com/JunLin615/os-photonics/actions/runs/52719017606) 10.354% when changing only propagation phase, 15.419% with local s/p angular response, 14.885% with shortest-rotation input. |
| `python benchmarks/strip_window.py` | 532 nm p, uniform coating, first crossing, no x clipping, observation over ±1 µm at exit | [Fixed full-plane T=0.074619](https://github.com/JunLin615/os-photonics/actions/runs/52719752587), window flux from 0.000636 to 0.073600 of incident power when changing angular phase. |
| `python examples/pulse_gate.py` | [Synthetic plate](polarpulse.md), two orthogonal pulses, equal energy, delays ±10 fs | [Monitor test](https://github.com/JunLin615/os-photonics/actions/runs/52717739930) at 0.3926 with errors ±0.005 and ±0.02 gives minimum collected shares 80.98% and 77.67% of transmitted energy. |
| `python examples/strip_transfer.py` | [Absorbing film](deposition.md), 1 mW, 128 optical cells, fixed-temperature x− face | [Nonmatching grids](https://github.com/JunLin615/os-photonics/actions/runs/52718247428) preserve 303.593 µW, with 0.888669 K and 0.888934 K end rises on 13 and 31 cells. |

本表仅首行是公开测量。其余均为合成数字对照。光斑算例比较各谱线的
电子率贡献，出射窗算例只算一条谱线相对入射功率的带符号通量。
脉冲收集率以全周期透射能量为分母，监测读数以全入射能量为分母。
热网格示例单独核对总瓦数和一阶功率矩，侧向逸出不计入热源。

## Reproducing coupled readings / 双仓读数复算

Use benchmark scripts at Photonics b92494c4512e6f0c6417830e337124585699273e,
except ramp_face.py at a165c388f9adf138463ec0458ec1b57bc11c0691.
Install the two **engine** snapshots listed for each row into its own clean
environment. Keep each [Physics](https://github.com/JunLin615/os-physics)
checkout available as PHYS for scripts importing its benchmark inputs.
Use local dependency wheels for offline installation. Run from the
benchmark checkout. The linked checks record the synthetic observations.

| Command and evidence | Photonics engine | Physics engine |
|---|---|---|
| [`python benchmarks/thermal_scan.py --out traces.json`](https://github.com/JunLin615/os-photonics/actions/runs/52568123688) | `05bd3c4fab7168edd255237f224a090bffa4f0ac` | `c02eef56d1c519d8b876d8063dbd834e85165fa2` |
| [`python benchmarks/mirror_port.py "$PHYS"`](https://github.com/JunLin615/os-photonics/actions/runs/52591354575) | `abfc508a44f4cb2ead56520956ccb251f4ed1641` | `186e3d8f2e655837afd3ba85c08541799458bbd3` |
| [`python benchmarks/piston.py "$PHYS"`](https://github.com/JunLin615/os-photonics/actions/runs/52627388666) | `ba29f0f2af700541259b779e33038d301df243d4` | `45e0f5c45d98f3532a4e210b25d0e8211c7d7a11` |
| [`OPENBLAS_NUM_THREADS=1 python benchmarks/ramp_face.py "$PHYS"`](https://github.com/JunLin615/os-photonics/actions/runs/52644114673) | `91acaa11263912c3aacb09893f0a392636669f63` | `f4ec15c6d1d70a09b74d7668c99b73c2cf99751b` |

- [Thermal scan](thermal_scan.md) records commanded and sample temperatures.
  Both models give about 1.20 K at 0.05 K/s. At 0.025 K/s the widths
  separate to 0.60 and 0.80 K. This distinguishes the stipulated laws.
- [Mirror](mirror_port.md) requires signed normal motion. Reflected
  Gaussian power is 0.80000 for the bow. A prescribed vector HE11
  projection gives 0.80405. Omitting the double pass gives 0.94118.
- [Piston](piston.md) compares equal-RMS histories at 633 nm. The
  triangle gives 0.500000 at the positive output and the sine 0.459897.
  Use the supplied time histories to retain modulation sign.
- [Moving support](phaseface.md) uses the signed top surface. With
  sixteen triangles the common-clock two-window difference spans
  232.636–301.712 expected electrons. Independent offsets admit
  161.552–372.756. Allow an additional 2.109 electrons for linear
  motion interpolation under the stated discrete mechanical assumptions.
  With a fixed 3.25–14.75 ms shutter, changing mechanics at the
  common vertices and restoring finer sampling contribute −127.141
  and +230.432 electrons respectively. They partially cancel.
  Neither mesh establishes continuum accuracy.
- Four calibration windows constrain a synthetic 51 µs offset to
  37.48–64.52 µs. Keep the fifth shutter (13–14 ms) out of the fit.
  Joint prediction spans −497.755 to −486.062 electrons including
  motion and readout allowances. Dense integration gives −491.944.
  This checks interpolation and timing on the same elastic mesh.

固定快门下，力学离散和面采样的读数差会相互抵消。用四帧约束增益、偏置和
钟差，保留第五帧独立对照。这里的负数是互补端读数之差。

每行用独立安装环境，脚本版本与引擎版本分别固定。PHYS 是对应 Physics
检出路径。温度扫描、反射光程和曝光积分均为合成对照。标量与规定矢量模式、
共用钟差与独立钟差代表不同的物理假设。请保留原始有符号历程。

### Receiver diagnostics / 接收诊断

Run [receiver_limits.py](../benchmarks/receiver_limits.py) with the
current checkout installed. It submits the same synthetic inputs through
Python and the installed CLI.

- [Modal alignment](porttrack.md) preserves a 2 W sum even though the
  nominally dark output ranges over 0–0.08 W.
- [A rectangular coherent receiver](cubereceiver.md) separates mode
  mismatch from reference phase near destructive interference. The
  10⁻⁴⁰ W scale challenges numerical cancellation only.
- [A tilted periodic gap](crossedgap.md) changes by about 8.42 µW
  under harmonic refinement, larger than the 5 µW allowance even
  when transmission through the evanescent gap is negligible.

三个独立算例分别核对共享配准相位、暗端口数值相消和周期结构的谐波截断。
极小数值只是理想方程的浮点检验，不能作为实物探测能力。

### Standalone instrument checks / 独立仪器检查

With the benchmark revision itself installed, run
[`python examples/reference_channels.py`](https://github.com/JunLin615/os-photonics/actions/runs/52578923048).
Two spectra produce the same dark-subtracted broadband reference and
science signals, 0.10 and 0.44 mW. A second response gives 0.09 versus
0.10 mW. Applicability requires known spectral support, calibration and
matching exposures.

For a [finite-slit design challenge](walkoff.md) use fresh output names.

```sh
python examples/detector_redesign.py --export plate.json
python examples/slit_search.py plate.json search.json
```

[Restart evidence](https://github.com/JunLin615/os-photonics/actions/runs/52638119846)
shows eight nominal costs below zero but a +30.958 nW excess at
46° / 555 nm. At 46° / 581.375 nm, shortening zero-based layer 20 by
0.25 nm changes the excess from −0.192 to +0.134 nW. Retain the failed
conditions when transferring this model. For a standalone complex
mode reader see [cubereceiver](cubereceiver.md).

参考通道算例在相同的宽带参考和科学读数下，用第二通道区分两种解释。
狭缝再设计通过原八点后仍存在谱线与制造偏差反例。两类检查都需要保留
未覆盖工况，不能推广为真实仪器的验收结论。

## From absorbed light to a temperature limit / 从吸收到温升限值

These **separate synthetic cases** use different illumination, geometry
and conversion assumptions. Do not transfer a fitted heat fraction
between them. Each row uses scripts and engine from the same Photonics
checkout. Use Physics [c02eef56d1c519d8b876d8063dbd834e85165fa2](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
where indicated.

| Question | Photonics checkout | Command and evidence |
|---|---|---|
| Does a 100 µW shot put at most 7 µW into the specimen? | [8dde1f2](https://github.com/JunLin615/os-photonics/tree/8dde1f2096958b571d2e5cdd46bbe07065550b19) + Physics | [`python examples/calorimetry.py`](https://github.com/JunLin615/os-photonics/actions/runs/52669659824/job/163011395222) |
| Can two spectral observations predict local heating at 580 nm? | [2175858](https://github.com/JunLin615/os-photonics/tree/2175858740ea5d73f7c845b04b73ce13eb39033c) | [`python -m os_photonics.oscillator_heat < examples/oscillator_heat.json`](https://github.com/JunLin615/os-photonics/actions/runs/52693076982) |
| Does 1 nW total limit the hottest cell to 5 mK above the sink? | [0541ccf](https://github.com/JunLin615/os-photonics/tree/0541ccf08b6f969717395d1b1e863b5c5532d0ff) + Physics | [`python examples/cube_depth.py`](https://github.com/JunLin615/os-photonics/actions/runs/52695149958) |

For each checkout, start in its root with Node.js 18+ available.
Use a fresh Python environment, e.g. Python 3.14 as in the installed
checks. Install with `python -m pip install . ../os-physics` for a sibling
Physics checkout or `python -m pip install .` for the standalone row.
For disconnected installation provide build and runtime wheels locally.

- [Specimen and mount](spectralbalance.md). The final red-weighted
  line uses a rising weight within 500–502 nm. Multiply fractions by
  100 for µW. Optical observations alone permit more than 7 µW.
  Two-site calorimetry gives 6.555–6.778 µW before the held-out shot.
  See the [independent replay](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8209114638).
- [Oriented layer](oblique.md). With fixed conversion the supplied input
  gives 5.636–5.831 µW. Adding `"max_change_per_nm":[0.00025,0.00025]`
  permits 6.034 µW. The slope limit is an input assumption.
- [Finite cubes](voxelheat.md). Two-region heat allocation alone gives
  4.354–7.927 mK on the 20 nm thermal grid. At the end of the script,
  a fixed probe volume and reading give upper bounds of 4.613 and
  5.202 mK at 20 and 10 nm. The reversal precludes certification from
  the coarse estimate. Neither grid bounds the continuum peak.

三组算例分别检查样品和支架热量分离、转热比例的波长假设、热源空间
分配与热网格。各输入独立。例中的读数及误差均为合成条件。判断限值
时需分别核对光学吸收、实际转热部分及温升，不能把三者混用。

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
| [Joint spectrum](https://github.com/JunLin615/os-photonics/actions/runs/52663519590) | Shared table gives 2/3–1.2 for the output ratio, gain 10/9 maximizes a separate two-line throughput | Exact keys and hard intervals |
| [Crystal surface](https://github.com/JunLin615/os-photonics/actions/runs/52662173092) | A periodic shift mimics complex coherence until a reference scan fixes the phase modulo one fringe | [Synthetic linear conductor](crystalheat.md) |
| [Port planes](https://github.com/JunLin615/os-photonics/actions/runs/52662554929) | An extra spectral sample leaves one of two position regions | Matched lossless leads |
| [Prism optimization](https://github.com/JunLin615/os-photonics/actions/runs/52659588753) | 653.177 nm placement yields a 644.48 µW worst-case optimum | Two specified incoherent rays |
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

## Focused guide replay / 安装目录逐项重放

After installing, run `python -I tests/utility_replay.py` from this checkout.
Use the same interpreter for installation and replay. The script checks
every Python guide example against its module CLI and callable, retaining
one JSON line per utility and a nonzero exit if any replay failed. Node
must be on PATH for entries requiring it.

For a minimal environment, with setuptools and wheel available to the
build interpreter and a new destination, one offline POSIX example is

```sh
python -m venv --without-pip .venv-minimal
target=$(.venv-minimal/bin/python -c 'import sysconfig;print(sysconfig.get_path("purelib"))')
python -m pip install --no-index --no-build-isolation --no-deps --target "$target" .
.venv-minimal/bin/python -I tests/utility_replay.py
```

Repeat with numerical dependencies installed in a separate environment.
Inspect status in both outputs. Agreement on missing_dependency or
unsupported records a handled limitation. It provides no computation
for that model. This check does not replace the installed smoke suite.

逐项对照同一安装环境中的命令行和 Python 调用。即使前项失败也会
记录后续结果。缺依赖和不支持仍按原状态报告，不能计为物理检验通过。

[Four-quadrature phase intervals](jones_interval.md) use only the
standard library. Run `python -I tests/jones_interval.py` for the
installed example, inconsistent readings and an interior extremum.
四相区间入口无需额外包，连续场对照另需数值环境。
