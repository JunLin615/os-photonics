# Local coating heat and shared receivers / 膜内热反馈与共享接收机

Install NumPy and SciPy alongside OS Photonics. Run the following anywhere
after installation. The complete input is JSON serializable. For a separate
scalar characteristic-matrix and energy check run
`python -BI tests/film_feedback.py` from the source tree.

另装 NumPy 和 SciPy。安装后可在任意目录调用，参数可存为 JSON。
仓内测试以独立标量特征矩阵核对热态每段通量、温度和接收机读数。

```python
from os_photonics import film_feedback
job = film_feedback.example()
hot = film_feedback.solve(**job["exposures"]["part"], process=job["candidates"]["a"])
print(hot["cells"], hot["slice_W"], hot["temperature_K"], hot["residuals_K"])
result = film_feedback.screen(**job)
print(result["hypotheses"], result["status"], result["current_hulls_A"])
```

## Heat map / 热映射

Use point values in the [tensor convention](film_tensor.md). Each state
has wavelength_nm, angle_deg and incident, with coherent front s,p then
rear s,p pairs in √W at the two outer faces, air ports, exp(−iωt).
States share one coated patch and add incoherently. Use group names to
apply the same [fabrication process](film_screen.md) across exposures.
The optional positive integer slices per layer divides its fabricated
thickness equally. Cells follow front-to-back material order as zero-based
[layer, slice]. For each state the signed difference of adjacent normal
fluxes deposits heat in W. Assume all absorption becomes heat. Small signed
roundoff is retained. Fields report the outgoing amplitudes of the last
evaluated geometry, with phase at its displaced faces.

按张量膜约定输入单值。两外表面均为空气端口，负时间指数，前 s,p 后 s,p
相干复振幅以 √W 计。不同状态在同一膜面区域非相干叠加。按 group 共享工艺。
每层按 slices 等厚划分，沿前到后以零起点的层号和段号登记。法向通量差
以 W 计，假定吸收全转为热，保留舍入符号。出射相位参考末次计算的热态外表面。

Provide a finite nonnegative resistance_K_W matrix for that patch and
cell order. Entry i,j gives the rise in cell i per watt in cell j for the
specified mounting and cooling. Supply a matching matrix for each geometry
if this approximation changes. Starting at reference_K the target is
reference_K + matrix @ slice_W. Each slice uses the local rise relative to
reference_K for linear fractional thickness expansion_per_K and real index
dn_per_K (scalar or u,v,z triple, fixed extinction). Both default to zero.
The response matrix is fixed during a solve. Choose valid_K inclusive bounds,
tolerance_K on the largest absolute unrelaxed target residual and max_steps.
The update multiplies residuals by relaxation in (0,1]. An out-of-range
target or exhausted iteration yields outside_domain or unresolved. Keep
matrix registration and temperature validity with the input. This is a
local steady fixed point, with no guarantee of uniqueness, dynamic stability,
or an error bound from residual alone.

非负静态响应矩阵的第 i 行 j 列为第 j 段每瓦功率引起第 i 段的温升，
需与分段、光斑和散热边界匹配。几何改变影响响应时应另给矩阵。每次求解内
矩阵固定。从参考温度开始，目标为参考温度加矩阵乘分段热功率。相对厚度
膨胀系数与折射率实部温度系数按局部温差线性修正，默认零，后者可按三主轴
指定。消光系数固定。最大绝对温度残差在松弛前判定，目标超温域或迭代耗尽
时不作电流判定。稳态残差不能保证唯一解、动态稳定性或误差上界。

## Shared evidence / 联合筛选

Each setup links an exposure to one [calibrated receiver](film_instrument.md).
Each named drift scenario gives all receivers' gain and offset_A, default 1
and 0. The gain multiplies the whole readout including dark current and
its calibration sigma before adding the offset. Try the Cartesian product
of named processes and joint drifts. Reuse each process/exposure solution.
Witness pruning, product holdout, sigma_margin and requirements follow
[film_screen](film_screen.md). Only listed discrete alternatives are tested.
No probability model or interpolation across drift scenarios is implied.

每个 setup 指定曝光与接收机。每种漂移情景列全接收机，增益作用于含暗电流
的总读数和标定标准差，随后加偏置。工艺与联合漂移取笛卡尔积，同工艺同曝光
复用一次热解。见证片筛选后成品只作留出检验，沿用原电流容差规则。
仅检验列出的离散情景，未推断情景间连续范围或概率。

The synthetic 600 nm example uses a quarter-wave witness and a lossy product
with two depth cells. At 1 W the selected scenario gives 0.325626 A reflected
(1 A/W) and 1.119756 A transmitted (2 A/W), with 0.114496 W absorbed.
合成算例为四分之一波见证片和两段有损成品，输入 1 W。上述结果无实测含义。
