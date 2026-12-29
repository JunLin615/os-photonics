# Parallel-plate walkoff / 平行板回光走离

```python
from os_photonics import solve
q = solve({"task":"examples"})["walkoff"]
out = solve(q)["result"]
print(out["step_nm"], out["plane"]["R"], out["reflection"])
```

Use a [backside](backside.md) stack. The tangential electric field envelope
on the entrance face is proportional to exp(−x²/w²), w=waist_nm.
This is the **surface footprint**, along the in-plane projection of
the incident ray for positive angle. Width along y cancels. Incident power
is one. Each return is a displaced copy with the same carrier, fixed
central Fresnel factors and plane-wave phase at a common x. Do not add
another phase for the displacement. Reflection centers start at 0 and
transmission at D/2, where D=2d tan(substrate angle). Each additional
round trip shifts by D. The transmitted series uses flux-normalized
amplitudes with its common phase dropped.

For total power the interference of paths i,j is multiplied by
exp(−((i−j)D)²/(2w²)) and coherence raised to |i−j|. For coupled power
project each path onto a unit Gaussian of the same width, carrier and
polarization at reflection_x_nm or transmission_x_nm (defaults 0 and D/2)
before averaging. Each projection uses that same exponential with the
distance to the receiver center. The two coupled outputs are fractions
of **incident** power. Missing mode power is not heat. residual is one
minus both total powers. On a lossy plate this includes physical loss.

returns counts extra round trips for transmission and delayed beams for
reflection. For each port, the omitted amplitude norm is bounded by the
first omitted magnitude divided by 1−|g| for complex round-trip gain g.
If that bound is B and retained magnitudes sum to L, truncation = B(2L+B)
bounds either power error under these assumptions. status checks only
that tail against atol. Edge clipping, wedge, diffraction during transit,
rapid angular changes of coatings, coating shifts, and beam curvature
need separate treatment. The rigid envelope approximation requires
narrow divergence and negligible spreading over significant paths.

合成 532 nm、45°、s 偏振、1 mm 玻璃板，表面光斑半径 0.30 mm。
相邻回光间距 1.069 mm。平面波反射率 0.15032，有限光束总反射率
0.16847，接收前表面匹配模式的功率比例 0.09195。
`node tests/walkoff.cjs` 另按高斯横向波数谱逐角重算复反射，
保留实际相位曲率和菲涅耳变化。128 与 256 点积分差小于 1e−10，
两项与平移近似偏差分别约 2.26e−6 和 2.76e−6。此误差仅适用于该例。
测试还覆盖法向有损双面镀膜、反向角度、无相干极限与截断界。
