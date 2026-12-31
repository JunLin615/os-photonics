# Supported composite receiver / 复材有限阵列接收表

Use a finite array_patch request with support.collections (each with receive).
Omit incidence, wavelength and support.gap_nm. See tests/patch_table.py for a
two-material example. Python or stdin JSON works offline after installation.

使用有限阵列 array_patch，support.collections 内各自配置 receive。
间隙、入射角、方位角和波长统一放在轴表，各轴严格递增，可单点。
双材料完整调用见 tests/patch_table.py。安装后离线运行。

```python
from os_photonics import patch_table
table = patch_table.reduce(request=case, axes=axes, held=held)
sample = patch_table.read(table, held[0])
comparison = patch_table.receive(table, rays)
```

Run `python -I -m os_photonics.patch_table` with one JSON object on stdin.
Set operation to reduce, read or receive and pass named arguments alongside.
Only reduce invokes the installed finite solver and Node. Copy patch_table.py
and a trusted table to read or receive with `python -IS patch_table.py`.
The combined request, axes and held points reproduce the numerical experiment.
Use the exact same device, detector definitions and receiver irradiances.

仅 reduce 需要安装求解器及 Node。标准输入 JSON 用 operation 指定函数，
同层放命名参数。复制单文件与可信表即可独立读出。表保留器件、探测器、
接收照度及验证点。节点按 gap_nm、angle_deg、azimuth_deg、wavelength_nm
排列，最末轴最快，各通道按原顺序。单位为接收照度下的 √W。

The last axis runs fastest in gap_nm, angle_deg, azimuth_deg, wavelength_nm.
Each node has a complex row per receiver, in collection order. Pairs are
[real, imaginary]. For incidence θ, azimuth φ in degrees, p is
(cosφ cosθ, sinφ cosθ, −sinθ), s is (−sinφ, cosφ, 0), toward +z,
exp(−iωt) at the array origin. Interpolate real and imaginary parts
multilinearly in these moving coordinates. No periodic wrap or extrapolation.
Missing corners invalidate only affected receivers. Exact nodes require no neighbors.

For each ray supply point (four coordinates) and amplitudes_ps (two complex
pairs relative to the base field, including phase). Sum modes coherently at
one wavelength and gap. Each output reports signal power and balanced
2 Re(signal* conjugated reference) at the specified phase steps.
An incomplete group yields missing ray indices, no partial powers.
Do not add overlapping receiver powers as independent ports.

各射线 point 给四坐标，amplitudes_ps 给局部 p、s 的复系数，含相对相位。
沿 +z 入射，阵列原点为相位参考，在随动基下对实虚部分别多线性插值。
同间隙同波长按场相加再作平衡检波。各通道独立报告缺点，不跨方位缝、
不外推、不把缺失当零。重叠接收机功率不可相加。

Validation uses separate finite solves off the lattice. Row error is the
Euclidean norm of the complex difference for unit Jones drive. Deltas
(prediction minus direct) require held data for every ray. These are sampled
interpolation checks in one discretization. They provide no continuous error
bound, mesh convergence claim or measurement. Preserve the original solution
for near fields, absorption and solver diagnostics.

独立留出坐标另作数值求解。行差二范数对应单位偏振输入的最大振幅误差。
全部射线均有留出值才给预测减直接计算的功率差。仅检验同离散下的采样插值，
连续域、网格收敛与实测另验。近场、吸收和诊断需保留原解。

## Exposure and mesh check / 混合曝光与网格对照

Optional refined_subdivision in reduce requests a larger integer subdivision
at held points only, preserving the physical dimensions and origin. The
portable table then includes both direct rows, their norm difference and
the subdivision. Existing tables remain readable.

Use patch_table.expose(table, groups) or operation expose. Each group has
a positive weight (all sum to one) and rays as in receive. Average the
detected signals of mutually incoherent groups, each with its own coherent
angular sum and the configured reference. This assumes a common reference
amplitude and phase schedule for each channel across groups. The returned
signal and balanced frame differences are prediction minus held
(interpolation), held minus refined (mesh) and prediction minus refined
(combined). A missing group suppresses its total and dependent differences.
See tests/patch_exposure.py for independent direct drives. A subdivision
change includes changes of the numerical field solve. It cannot establish
convergence or a physical error bound.

reduce 可选 refined_subdivision，只对留出坐标以更大整数细分重算，
保持物理尺寸与原点。expose 的 groups 各含正权重 weight 与 rays，
权重合计为一。组内按场叠加，组间按功率与平衡帧加权，同一通道各组
共用参考振幅与相移程序。分列预测减留出、留出减加密、预测减加密。
缺组时输出缺失权重，不补零或重归一化。网格差也包含数值求解变化，
不能据此断言收敛。旧表仍可读，未加密时网格对照缺失。
