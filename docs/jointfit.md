# Joint coating calibration / 联合校准

```python
from os_photonics import solve
case = solve({"task":"examples"})["jointfit"]
result = solve(case)["result"]
print(result["profile"], result["retained"], result["predictions"])
```

Use one specimen and a finite set of candidate stacks. Supply
[power observations](calibrate.md), [ellipsometry samples](ellipsometry.md)
and distinct observation IDs across both. Each method needs fit rows.
Use the same instrument ID for exposures that share the same wavelength
and angle calibration. Each hypothesis has id, source, explicit offsets
for every instrument and optional nonnegative penalty_chi2. Add offsets
in nm and degrees to nominal coordinates, including all power-kernel
samples. The penalty represents independent prior evidence, counted
once per hypothesis. Specify the phase reference. Unresolved required
fit phase excludes the pair. Holdout scores stay separate.

Add standardized squared residuals for power and circular Δ and ordinary
Ψ. Correlations apply only within the power data by split. Conditional on
a hypothesis the two techniques and both ellipsometric observables are
treated as independent. No robust loss or unwrapping is applied. A profile
entry minimizes over calibration hypotheses at a fixed stack. Retain
all pairs within delta_chi2 of the global minimum. Predictions list the
true-coordinate power values in indices order. This sampled range need
not cover other solutions, dispersion errors or calibration drift.

示例为无色散合成单层。标称 530 nm 的读数在两种解释下完全相同。
80 nm 膜厚配 +2 nm 波长偏移，或 79.699248 nm 膜厚配零偏移。
二者 d/λ 相同，在同一角度下功率和椭偏量均不能区分。固定各自的
加性偏移后，标称 750 nm、55° 的留出椭偏观测给出 χ² 约 0 和
5.067。它不参与选择。若用它重新拟合，应另留独立验证集。真实
600 nm 下 s 反射功率的候选跨度仅约 1.35×10⁻⁵。该窄范围不能推广
到其他工况。每个假设须明确给出各仪器的偏移及来源，测量记录不被
改写。仅支持同一片样品。阈值由调用方给出，不解释为置信度。
