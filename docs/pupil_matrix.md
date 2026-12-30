# Direct transmission intervals / 直接约束透射率

```python
from os_photonics.pupil_matrix import enclose
print(enclose(stack=dict(substrate_n=1.5), polarization="p",
              angle_deg=[54,58], wavelength_nm=[510,600], panels=16))
```

Use constant real positive scalar indices, air incidence, isotropic
layers with thickness_nm and n, and a semi-infinite substrate. Give
closed intervals in external degrees and vacuum nm. Optional
scale_range multiplies all coating thicknesses (default [1,1]).
The result encloses the transmitted fraction for local s or p.
Set transfer_method="matrix" on SharedMonitor.transfer or in
the [calibration budget](pupil_budget.md) for Python or JSON.
This changes only the spectral calculation. The pilot duty codes
still use the original angular disk method at design wavelength.
The default transfer_method="disk" retains table and plate support.

For each equal angle panel, bound q = sqrt(n² − sin² θ), admittance
Y = q for s or n²/q for p, and phase φ = 2π q d scale / λ. Evaluate
each sine and cosine about the phase midpoint with its first derivative
and a remainder bounded by half the squared phase radius. Multiply
characteristic matrices from air to substrate using interval arithmetic.

    M = product [[cos φ, i sin φ / Y], [i Y sin φ, cos φ]]
      = [[a, i b], [i c, d]]
    T = 4 Y₀ Yₛ / ((a Y₀ + d Yₛ)² + (c + b Y₀ Yₛ)²)

Use the union envelope over panels. This estimates T directly when
reflection is close to unity. Matrix dependency can widen results
considerably, especially for wide bands or near resonances. Cutoff,
overflow, phase beyond 10⁶ rad or unresolved denominator returns
[0,1]. Scalar arithmetic endpoints expand by a floating-point step.
Transcendental functions and final powers include padding. Treat these
as numerical diagnostics without a formal rounding guarantee.

## Post-hoc comparison / 事后对照

Run `python benchmarks/pupil_matrix.py` for 126 sampled recursive
Fresnel solves across three stacks and both polarizations. In the
16-layer p case, 47.5°–47.9°, 530.99–532.155 nm, the one-panel
interval 0.04768–0.06581 contracts to 0.05051–0.06172 in 16 panels.
The nine probes give 0.05268–0.05892. Probe agreement cannot establish
continuous coverage.

Run `python benchmarks/pupil_analyzer.py --matrix` on the three
[previously inspected synthetic cases](pupil_analyzer.md). Keep the
count frames, projected polarization constraints, shared spectral
and shift budget, and 4% limit unchanged.

| Case | Disk mW | Matrix mW | Matrix Q,U box mW |
|---|---:|---:|---:|
| 1 | −36.815 to −29.097 | −33.699 to −28.949 | −37.811 to −16.334 |
| 2 | −12.019 to 15.743 | 4.056 to 17.600 | −6.174 to 22.771 |
| 3 | −21.378 to −1.935 | −9.660 to −0.750 | −22.698 to 15.224 |

The second case now supports above 4% under the common calibration.
The matrix upper bound actually increases in all three cases. The
midpoint integration in that benchmark shares the characteristic
matrix equations. The Fresnel probes above provide a separate check.
Keep the original result at 2/3. This comparison uses known inputs
and makes no claim about fresh data or instrument performance.

只适用于空气入射、正实常折射率、各向同性膜和半无限基底。对外部角度
等分，每段包络纵向波数、导纳和相位。以相位中点展开正弦余弦，二阶
余项取半径平方的一半。逐层做区间矩阵乘法后直接求功率透射率。遇到
截止、大相位、溢出或分母不确定时退回 [0,1]。数值留量不构成形式证明。

在光谱配准预算中指定 transfer_method 为 matrix，辅助光图案不变。
旧数据第二例下界变为正值，但三个上界都变宽。矩阵中点积分与区间法
共用物理方程，另用递推菲涅耳抽查 126 点。此为事后比较，原 2/3 保留，
无新增实测。
