# Finite grating versus infinite grating / 有限与无限光栅

Run `python benchmarks/strip_array.py` after installing. For custom inputs:

```python
from os_photonics import solve
case = solve({"task": "examples"})["strips"]
result = solve(dict(case, polarization="TM", periods=3))["result"]
print(result["status"], result.get("samples"), result.get("loss_by_period"))
```

Synthetic binary strips in vacuum extend along y. At normal incidence (+z)
compare TE (Ey) and TM (Hy) at vacuum wavelength_nm, exp(−iωt). Each
period_cells wide period contains a centered ridge_cells wide ridge of
index ridge_n = n or [n,k] (n>k≥0), depth_cells thick. Length unit is pitch_nm.
Use an integer side gap in cells and ≥8 cells per shortest wavelength.
The comparison uses a normal lattice plane wave in [open2d](open2d.md)
and the continuous-time discrete outgoing solution in [yee2d](yee2d.md).
Both have identical face coefficients and dispersion. Check status before
reading results. Converged refers only to the linear solve.

For width W cells, lattice phase K=2π pitch_nm/wavelength_nm and
X=2πm/period_cells, use Z=2 asin√((K/2)²−sin²(X/2)). Exclude cutoff cases.
For each sign, Fourier sum the contrast sources at (X,±Z) including
the TM exterior halo, then multiply by i/(2W sin Z) from the outgoing
discrete Green function. Translate the centered sum to the ridge origin
and the front/back reference faces. Include the incident term for m=0
transmission. As in tm, convert magnetic amplitudes to tangential E
conventions with ±cos(angle). These are **samples of a continuous spectrum**
per array width. Their squared magnitudes are not order efficiencies.
front, back are finite, r,t are periodic and dr,dt are absolute complex
differences. max_change takes the largest difference across propagating samples.
Angle labels use continuum wave numbers. Away from the sample directions
use ordinary open2d for an angular scan with continuum excitation.

loss_by_period is integrated absorption width in each period divided by
period width, averaged in mean_loss. periodic_A uses the same continuum
incident flux convention. Discrete flux normalization would multiply
both by 1/cos(Z₀/2), with Z₀ the normal lattice phase. Loss comparisons
include termination and PML error. periodic_balance uses discrete flux.

For pitch 40 nm, period 640 nm, thickness 80 nm, fill 0.5, n=1.25+0.02i,
λ=640/√2 nm, 1/2/3 periods yield TE max_change 0.004920/0.000365/0.001459,
TM 0.000502/0.000172/0.000140. With 16 instead of 10 PML cells the last
TE difference becomes 0.001463. The two-period dip is not evidence of
monotone convergence. The benchmark compares a halved pitch, increased
PML thickness and an independent periodic Fourier calculation separately.

同一格距下，有限条带与无限周期结构共用离散色散关系和面系数。有限阵列的连续角谱只在周期衍射方向取样，按阵列宽度归一化并移动到相同参考面，不能把模平方直接当作衍射效率。逐周期吸收可以显示边缘与内部的差异。算例为合成数据，TE 两周期偏差比三周期小，加厚吸收边界后该趋势仍在。还需独立检查空间网格和周期傅里叶截断。
