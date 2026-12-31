# Modal S-parameter file to circuit / 模式端口文件到级联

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

## Move the planes and export / 逐频移面和导出

Apply a [matched portdata shift](portdata.md) to a component before
connecting it. Links are defined **between the new planes**. Supply
the remaining path only. A negative outward distance removes propagation.
The following synthetic line adds a quarter wave at the splice at 193 THz.

```python
from os_photonics.touchstone import solve, export_s2p, read_s2p
from os_photonics.utilities import guide
from math import pi

q = guide("touchstone")["example"]
q["components"][0]["shift"] = dict(
    propagation_source="synthetic matched line", outward_sign=[-1, 1],
    target_planes_nm=[0, 2250], samples=[
        dict(frequency_Hz="193e12", beta_rad_m=[2*pi*1e6]*2)])
r = solve(**q, frequencies_Hz=["193e12", "194e12", "196e12"])
print(r["samples"][0]["S"][1][0], r["uncovered"])
component = export_s2p(r, phase="exp(+iwt)")
print(read_s2p(**component)["samples"])
```

Expect −0.4 forward. Only 193 THz is exported. Use decimal strings
for Hz. A requested grid replaces the union and can include frequencies
absent everywhere. For a constant shift model use beta_rad_m directly
instead of samples. Per-frequency beta_rad_m requires at least one
matching row. No interpolation. Shift rows lacking propagation remain
in the imported table with input_S and null S. Optional loss and error
arrays follow portdata. The shift error bounds apply to the individual
component. The subsequent circuit uses nominal shifted values.
Shifted tables preserve the input digest, original planes and input kind
under sha256 and transformation metadata. Check status and uncovered
before interpreting results.

```sh
python -I -m os_photonics.touchstone --export new.s2p examples/touchstone/input.s2p examples/touchstone/filter.s2p < examples/touchstone/splice.json
```

Export a single imported device or a solved two-port circuit. CLI writes
a **new** file with increasing Hz, RI, default exp(−iωt). Pass
`--phase 'exp(+iwt)'` to conjugate for that convention. Keep the JSON
report and original request with the file. The export field provides
the metadata for re-import with the file. Exported kind is calculated.
The file alone omits coverage gaps, calibration, uncertainty and plane
coordinates. Never infer a continuous band from adjacent exported rows.

移面先于级联，连接段应按新平面重新给定，避免重复计算传播。外向距离为负可
去嵌已知路径。示例在 193 THz 增加四分之一波长，前向振幅变为 −0.4。
频率用十进制字符串，指定清单后可检查所有文件都缺失的频点。色散移面表需
至少一行匹配，未匹配行保留 input_S，移面结果为空。器件误差界不传播到级联。
导出仅含可用频点，需另存请求、报告、参考面和误差证据。命令行拒绝覆盖。
用 export 元数据及原文件读回，按计算结果处理，不当作原始测量。

## Multiple propagating modes / 多传播模

```sh
python -I -m os_photonics.touchstone --export cascade.s4p examples/touchstone/converter.s4p examples/touchstone/converter.s4p < examples/touchstone/modes.json
python -I tests/touchstone_modes.py
```

Use read_snp and export_snp for 1–32 named channels per device.
Each mode is a separate port. Give the ordered labels and plane
positions on both axes. A circuit can have up to 64 total and 32
external channels. The CLI export suffix must match that external count.
For Version 1.0 S data the two-port order above is special. For N≥3
start each matrix row on a new line and split into groups of four
pairs, last group possibly shorter. Only the first line per matrix
includes the frequency. One-port rows contain only frequency and S11.
Supply complete matrices, including any mode conversion and return
channels. No inference of missing entries, mode identity or orientation.

The synthetic example connects two nonreciprocal mixers with TE0 and
TE1 paths. Both mixers apply the same forward rotation with cosine 0.8
and sine 0.6. Reverse amplitude gain is 0.5 per mixer. For unit L0
incidence, propagation factors a and b give R0 = 0.64a − 0.36b and
R1 = 0.48(a+b). At 193 THz R1 ≈ 0.2870 − 0.4077i. The requested
194 THz is absent from both files. Changing both guide thicknesses
to 561 nm additionally removes the complete 193 THz matrix because
TE1 is cut off. These are ideal matched paths without radiation coupling.
The supplied mixer is an assumed model for testing the connection,
not a prediction for changed waveguide geometry.

多模时每个正交传播模式对应一个端口，按两轴相同顺序给出通道名和参考面。
单器件 1–32 通道，电路共至多 64 个，外部至多 32 个，导出扩展名按外部
通道数指定。三端口及以上按行读写，每行最多四对数值，剩余另起行，只有
第一行带频率。矩阵必须完整，模式与相位需自行对齐。合成例串联两个转换器，
接两条独立 TE 路径。194 THz 两文件均无数据。若同时将厚度改为 561 nm，
193 THz 的 TE1 截止，整张矩阵不再可用。未计辐射耦合，改变导模参数后
继续使用同一转换器仅用于接口验证。
