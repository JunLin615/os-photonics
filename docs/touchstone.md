# Two-port file to circuit / 双端口文件到级联

Install OS Photonics and Node.js 18+ on PATH. The parser alone needs
only Python. Run this offline without a checkout.

```sh
python -I -m os_photonics --python-example touchstone | python -I -m os_photonics.touchstone
```

The synthetic A and B sections share 193000 GHz. For a unit wave
from L the output at R is +0.4i in √(W/m), or 0.16 W/m. A second
frequency in A has no match in B. Expect status partial, one solved
sample and the missing channels under uncovered.

Use local files in component order. From the repository root run

```sh
python -I -m os_photonics.touchstone examples/touchstone/input.s2p examples/touchstone/filter.s2p < examples/touchstone/splice.json
```

This example includes a nonreciprocal input section and reflections.
At 193000 and 195000 GHz, forward transmission is 0.48i/(1−0.2r),
with r=0.3 and −0.3 respectively. The reverse numerator is 0.42i.
The missing 194000 GHz is listed separately. See
[the calculation checks](../tests/touchstone.py).

安装后可用第一条命令直接复算，解析只需 Python，级联另需 Node.js。
第一个合成例中 L 端单位入射，193000 GHz 的 R 端出射为 +0.4i，
对应每米 0.16 W。第二例按组件顺序读本地文件，输入段非互易，
计算包含接续后的反复回波。194000 GHz 在第二个文件缺失，单列报告。

## Input / 输入

Use `read_s2p` on one file, or `solve` on a list of components.

```python
from pathlib import Path
from os_photonics.touchstone import read_s2p, solve
from os_photonics.utilities import guide

request = guide("touchstone")["example"]
table = read_s2p(**request["components"][0])
print(table["channels"], table["samples"][0]["S"])
report = solve(**request)
for row in report["samples"]:
    print(row["wavelength_nm"], row["status"], row["S"])
```

Each component supplies text (string or file bytes in Python), source,
kind (measured, simulated, fitted or synthetic), ordered channels,
reference_planes_nm, basis=orthogonal_power_waves and phase=exp(+iwt)
or exp(-iwt). For example, use `text=Path("device.s2p").read_bytes()`
to retain the file digest. CLI file arguments replace omitted text.
The SHA-256 covers exact bytes, or UTF-8 for inline strings.

Use only calibrated, orthogonal, propagating power waves with matched
in/out bases. The operator must establish that connected channels
have compatible mode profiles, normalization, coordinate frames,
phase references and units. The file alone cannot establish this.
The common real resistance is metadata. No electrical-to-optical
conversion or impedance renormalization is performed.

每个组件显式给出来源、数据类型、端口次序、参考面坐标（nm）、功率波
基和时间约定。传入原始字节时摘要对应原文件。仅接受正交传播功率波，
使用者须确认连接两端的模场、归一化、相位、坐标和单位相容。参考电阻
仅作元数据，不执行电参数到光学量的转换，也不重整阻抗。

## Interpretation and limits / 转换与范围

This reader implements the two-port Version 1.0 ordering described in
the [IBIS Touchstone specification](https://ibis.org/touchstone_ver2.0/touchstone_ver2_0.pdf).
Require one explicit option line such as `# GHz S RI R 50`. Accept
Hz, kHz, MHz or GHz, a positive real reference resistance, and RI,
MA (magnitude and degrees) or DB (20 log10 magnitude and degrees).
Ignore ! comments. Require one complete row per positive, strictly
increasing frequency with S11, S21, S12, S22 pairs. Conjugate exp(+iwt)
inputs. Output uses exp(−iωt), [real, imaginary] pairs, outgoing rows,
incident columns and increasing vacuum wavelength in nm. Exact rational
frequency strings in Hz determine matches. No extrapolation or filling.

Omit links for import only. Otherwise use globally distinct names and
explicit reciprocal connections (fixed through or [slab](slab_path.md)) as in
[circuit](circuit.md). The optional complex incident array follows
external component order, defaulting to unit first-channel excitation.
Each sample retains the circuit's own conditioning, power diagnostics,
and status. No common samples gives uncovered. All common samples
unresolved gives unresolved. Some solved with missing or unresolved
samples gives partial. Inspect passivity separately. No measurement
uncertainty is inferred.

Unsupported raises a ValueError subclass, including keyword blocks,
noise rows, omitted option fields, non-S parameters and mixed reference
resistances for a circuit. Invalid data raises ValueError. The CLI
prints errors to stderr with nonzero exit.

按 Touchstone 1.0 双端口顺序 S11、S21、S12、S22 读入，每个正频率
一整行，频率严格递增。选项必须完整，支持 Hz 到 GHz、RI、MA 与
DB，角度用度。正时间指数输入取共轭，输出负时间指数，矩阵行出列入，
按真空波长递增。按有理频率精确匹配，缺点不插值。省略 links 仅导入。
连接时用全局唯一通道名及显式互易连接（固定值或平板导模）。逐点查看
无源性、功率和病态诊断，未估计测量误差。关键字块、噪声数据、非 S
参数、缺失选项和不同参考电阻直接级联等均不支持，命令行非零退出。
