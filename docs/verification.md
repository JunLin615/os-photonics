# Verification and handoff / 数值验证与接续

Install from a checkout, then run these commands without network services. Preserve the commit and the original input set. Public results below use synthetic models only.

```sh
python benchmarks/references.py
python benchmarks/grating_comparison.py
python examples/robust_dichroic.py
python tests/smoke.py
```

For an installed-package check outside the repository, invoke the scripts by absolute path from a clean temporary directory. [The installed-interface workflow](../.github/workflows/smoke.yml) also runs all Node suites. The [exchange workflow](../.github/workflows/exchange.yml) installs the pinned OS Physics snapshot for the joint examples.

## Interpreting the checks / 如何解释检查

The [reference script](../benchmarks/references.py) emits JSON containing quantity, unit, computed and reference values, absolute discrepancy and regression threshold. Dimensionless ratios use unit 1. At a 1 to 1.5 interface the tangential field reflection is −1/5. Flux normalization gives transmission 24/25. Geometric summation of the incoherent internal reflections gives a two-surface reflectance of 1/13. A quarter wavelength in vacuum gives field i. A 300 nm vacuum delay gives 300/299.792458 fs. A uniform lossless Bragg section at resonance with coupling times length equal to one gives tanh²(1). A 45° half-wave plate swaps the axes. An equal-area antiphase pupil cancels on axis. Reinjection tests normalization using a computed eigenmode, so it is not an independent eigenvalue reference.

解析与极限对照按物理量分别报告误差。阈值仅用于识别回归。模式回注核对归一化，不能独立证明本征值正确。Python 与 CLI 使用同一内核，二者一致只能说明接口一致。使用者仍需结合输入不确定度与实际分辨率选择设计裕量。

## Selected reproducible evidence / 可复查的证据

| Study | Observation | Remaining limit |
|---|---|---|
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
