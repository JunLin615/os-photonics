# External vector feedback / 有限体外部矢量回扰

Use the [adaptive P1 thermal and elastic job](patch_conjugate.md) with
NumPy and [OS Physics](https://github.com/JunLin615/os-physics/tree/6a0a9ebf15e7bc1c10e32de021dfc7742ecc4526).
This synthetic case uses two counterpropagating angular spectra per wavelength.
Run in a new directory. The CLI takes the same JSON without writing fields.

沿用自适应 P1 热网、线弹性形变和上面版本的只读 Physics。合成例在各波长使用
两个反向集中的矢量角谱。在新目录运行。命令行读取同一 JSON，不写场档。

```python
from os_photonics import patch_return as p
import json
from pathlib import Path
job = p.example()
Path("input.json").write_text(json.dumps(job))
p.write("fields",pairs=1,**job)
run = p.resume("fields",**job)
print(run["status"],run["history"][0]["ledger"]["lines"][0])
new = p.redrive("fields/000000000.zip",1,0,
                drive_sqrt_W=[[.003,.004],[-.002,.006]],
                return_matrix=[[[0,0],[-.5,0]],[[0,.4],[0,0]]])
print(new["status"],new["ledger"]["lines"][0]["ports"])
```

`python -m os_photonics.patch_return < input.json > run.json`

Replace a line's impressed drives with `external`. Specify 1–12 ordered
modes, each a sum of lobes. On the lattice dispersion sphere
2 sin(q/2) = t n, t = 2π pitch/wavelength, multiply the Cartesian complex
polarization by exp(concentration (n·axis − 1) − i q·center_nm/pitch_nm),
then project transverse to n. Axis is a unit vector in propagation direction,
concentration is nonnegative. Use real/imaginary pairs and exp(−iωt).
The phase reference is the lattice origin. Orthonormalize in dΩ by ordered
QR with positive diagonal. The same ray coordinate labels incident and
outgoing channels, so vacuum has S = I. The basis has angular tails in both
hemispheres. Directional lobes do not specify hard apertures.

将某谱线的局部源替换为 external，按顺序给 1–12 个模式。每个模式叠加多个
波瓣，沿传播单位轴，浓度非负，按上式以 nm 定焦心，复偏振用笛卡尔实虚对。
格原点定相，投影横向后按立体角加权、正对角 QR 正交化。入出均以传播方向
标记，真空直通。两半球均有尾部，无硬孔径。

Let B map edge polarizations into these outgoing power waves as in
`patch_motion.angles`. Regular incident fields are 2i B† a / f,
f = pitch_m² t / (2 Z₀), consistent with the interference term in the
optical theorem. Solve all columns on the displaced body at each thermal
update. For external drive d in √W and strict contraction R (`return_matrix`),
solve the lossless coupler and body together.

    b = S a
    a = sqrt(I − R R†) d + R b
    reflected = sqrt(I − R† R) b − R† d

The square roots are positive Hermitian. Source power equals reflected
power plus orthogonal escape (negative and positive z), mapped and
omitted heat, and signed balance. The two hemisphere terms integrate
only the field after removal of b. Returned power is internal. Do not
add it to losses. Phase in radians is arg(reflectedᵢ / dᵢ) for the entire
simultaneous drive, null for zero numerator or denominator. It is a model
prediction. Scales in the pulse job multiply powers, including the source.

B 是外模接收投影，按光学定理的干涉项用其伴随构造入射正则场。每次热更新
重算变形体全列响应。R 为严格压缩复矩阵，平方根取正厄米根，以上无损耦合器
与散射体联立。源功率等于外反射功率、扣除端口后两半球逸出、窗内外热及
带符号残差之和。回返功率是内循环。相位为同时驱动下各端口反射相对驱动的
预测弧度，分子或分母为零则无定义。时间段系数乘功率。

`redrive(path,half,line,...)` reads coarse/fine response matrices from one
accepted pair. It recomputes fields, clipped absorption and nodal power
at the archived state using absolute new amplitudes without pulse scaling.
No new mechanics or thermal step is taken. Change the job and rerun for a
new trajectory. Only the archived mode span can be driven. Use this reader
for external lines. The older angle reader requires impressed sources.
The loop is monochromatic within each frozen step, without propagation
delay, Doppler shifts or mechanical work. Doubling polar and azimuthal
sampling and Green quadrature together does not certify a narrow mode,
spatial convergence or phase near a null.

读档选半步和谱线，用绝对复驱动和新反射矩阵重配粗细响应、场、分片吸热和
节点功率，跳过旧脉冲倍率。仅限原模式空间及冻结状态，改温度轨迹须重算。
旧角谱读取器仅支持局部源。逐步冻结单色反馈，无传播延时、多普勒或机械功。
角谱及格林函数共同加密不能证明窄瓣、空间或近零相位收敛。

In tests/patch_return.py, the first 40 nm step maps 473.354 nW and omits
227.552 nW. At 1 ns the peak is 300.53139 K cropped and 300.56499 K full.
Full-window first absorption at 40/30/25 nm is 700.906/724.814/708.278 nW.
The 20 nm case exceeds the dense mesh budget. See #1990.

同格裁窗只影响热回送。完整窗的格距变化仍非单调，20 nm 超网格上限。
复算见上述测试，保留 #1990 数值未决。
