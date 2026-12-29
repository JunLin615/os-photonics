# Coherent two-port tables / 相干双端口响应表

```python
from os_photonics import solve
import json
case = solve({"task": "examples"})["spectralports"]
table = solve(case)["result"]
saved = json.dumps(table)
result = solve(dict(task="spectralports", table=json.loads(saved),
                    wavelength_nm=480))["result"]
print(result["status"], result["S"][1][0], result["missing_W_m"])
```

Generate a table with a [filmports](filmports.md) stack, a source label,
fixed front angle_deg in the xz plane and polarization s or p. Both
exteriors must support propagating lossless modes throughout the sampled
domain. Supply increasing vacuum wavelengths_nm, absolute matrix error
atol, maximum interval width max_step_nm and bisection limit max_depth.
Each interval tests the Frobenius norm of complex matrix error at three
interior fractions (¼, ½, ¾). At a tested point this bounds the output
amplitude error norm for unit input norm. Narrow features can be missed.
Compare fresh wavelengths and repeat with smaller maximum steps.

The calculated os-photonics/coherent-film/1 JSON carries front and rear
reference planes in nm with +z into the stack and exp(−iωt). Rows of S
are outgoing front then rear, columns incoming in the same order.
Amplitudes are complex pairs in √(W/m), normalized from tangential
electric fields. Supply incident as two complex pairs, default [[1,0],[0,0]].
For exact_node use the stored numerical S. For interpolated use a linear
blend of adjacent complex matrices in vacuum wavelength. Blending
preserves passivity and reciprocity but can reduce power. For outside
or unresolved return no S. A power spectrum cannot supply this table.

The synthetic example is 1200 nm of air with wavelengths [400,600],
atol 0.002, max_step_nm 25 and max_depth 8. Both end transmissions are
+1 while the analytic amplitude at 480 nm is −1. With 88 stored nodes,
the interpolated transmission is approximately −0.998742 − 0.000151i.
The apparent deficit 0.002514 W/m is entirely numerical. Never use
missing_W_m as a heat source. Check direct layer powers instead.

用 filmports 膜系、来源、固定前侧入射角和 s 或 p 偏振生成表格。两侧
外介质须无损且有传播通道。指定递增真空波长、矩阵绝对容差、最大波长
步长及二分深度。比较每段四分之一、中点、四分之三位置的复矩阵
Frobenius 范数误差。对单位输入，该值约束这些测点的输出振幅误差，
仍可能漏过窄峰，需独立复算其他波长并缩小最大步长。

前后参考面以 nm 表示，沿 +z 进入膜系，采用 exp(−iωt)。S 的行对应
出射端口，列对应入射端口，均为先前后背。振幅从切向电场按功率归一，
单位 √(W/m)。节点直接取数值结果，区间内按真空波长线性混合复矩阵。
超域或未解决时不返回 S。仅有功率谱不能建立相干表格。例中 1200 nm
空气层两端波长的透射振幅均为 +1，480 nm 处却为 −1。线性插值保持
无源和互易，但此处产生约 0.002514 W/m 的表观损失，不能当成热源。
请直接核对各层吸收。
