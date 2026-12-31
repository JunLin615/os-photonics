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

## Align fields before assembly / 级联前对齐模场

Run `python -I examples/touchstone/tracked.py` after installation.
The synthetic reflector has swapped labels and a +i incident basis
factor on its first file channel. [porttrack](porttrack.md) maps the
300 THz entry +0.5 into the second reference channel with amplitude
−0.5. A 4 W input there returns 1 W. Index intervals overlap at
299 THz and the fields are missing at 298 THz. Only 300 THz exports.
The fields come from [vectorchannel](vectorchannel.md), the error
bounds and S are synthetic assumptions.

* Use power_unit="W" for all components of a finite 3D circuit. Drive
  and output amplitudes then use √W. Check balance_error_W,
  component_deficits_W, link_losses_W and internal powers in W.
  The same linear elimination applies to dimensionless S and through
  coefficients. No conversion between watts and watts/metre is performed.
  Default W/m and slab links remain for width-invariant devices.
  Keep JSON metadata on export. Touchstone alone has no such unit tag.
* Optional tracking needs unit-watt incident modes, time-reversed outgoing
  partners, exp(−iωt) fields, registered local frames and 1–8 channels.
  Supply tracking.reference as a porttrack reference, tracking.error_source,
  optional min_overlap and tracking.samples. Each sample includes
  frequency_Hz as a decimal string, source, port_ids and modes in **file**
  order. These use the reference grid pitch and the component planes.
  At least one frequency must coincide. Keep the input field records.
* Alignment precedes any shift and connection. Specify shifts and links
  in **reference** order. Inspect raw_S, alignment, and uncovered.untracked.
  Missing or ambiguous assignments withhold the full matrix. Local overlap
  phase does not calibrate a delay. The alignment error covers phase alone
  and is not included in later shift or circuit diagnostics.

三维器件全部指定 power_unit="W"，入射、出射用 √W，功率按 W 给出。
默认 W/m 与平板连接用于宽度不变的模型，不混合或换算。可选 tracking
采用 1–8 个单位瓦入射模式和时间反演的出射基，场为负时间指数。
按文件顺序给各频点场、物理端口、来源，至少一频匹配。按参考顺序给定
后续移面参数与连接。合成反射器交换模序且首模带 +i，相位校正后第二模
反射由 +0.5 变为 −0.5。299 THz 折射率区间重叠，298 THz 无场，仅
300 THz 可用。局部重叠相位不标定时延，相位误差单列，未传播至级联。

## Replay in a separate program / 跨程序谱线接收

```sh
python -I -m os_photonics --python-example port_receiver | python -I -m os_photonics.port_receiver
(set -C; python -I -m os_photonics.touchstone examples/touchstone/input.s2p examples/touchstone/filter.s2p <examples/touchstone/splice.json >circuit.json)
python -I -S os_photonics/port_receiver.py circuit.json <examples/touchstone/drive.json
```

The final command needs only [port_receiver.py](../os_photonics/port_receiver.py),
Python 3.9+ standard library, the circuit JSON report and the new drive.
Use a fresh report filename. Keep trusted files local. The JSON includes
individual component responses and calibration metadata. Call
`os_photonics.port_receiver.solve(report=report, **drive)` for the same
calculation. Use a connected report with explicit phase, basis and power_unit.

Supply one complete coherent incident vector per distinct positive
frequency_Hz (string). Use the reported channels, plane coordinates,
exp(−iωt) and √W or √(W/m) amplitudes. Compute b=Sa at each exact
frequency. Sum squared magnitudes by channel across mutually incoherent
lines. Inspect passive for each solved point. The receiver uses nominal
S without a passivity correction, error propagation, interpolation,
spectral quadrature or finite exposure beats.

The inline synthetic example cancels one output at 193 THz. The file
example drives opposite sides on different lines. Of 5.25 W/m incident,
0.25 W/m is uncovered at 194 THz. The known lines contribute about
0.65992 and 0.27921 W/m. Any gap sets output_power to null. Inspect
covered_output_power separately. Unobserved inputs require an explicit
model before use.

最后一条命令只需独立脚本、标准库、电路 JSON 和新激励。用新文件名并保留
含组件与标定信息的报告。每条频率给齐同相位基的复入射矢量，逐频矩阵相乘，
不同谱线假设非相干，按通道加功率。合成文件例中 5.25 W/m 入射有 0.25 W/m
未覆盖，仅报告其余两线贡献，全谱输出为空。仅计算标称值，未作无源修正、
不确定度传播、插值、谱积分或有限曝光拍频。未观测通道不能自动当作零。

## Calibrated reflecting probes / 已标定反射夹具

```sh
python -I -m os_photonics.touchstone --export recovered.s1p < examples/touchstone/probe.json
python -I tests/touchstone_fixture.py
```

A component may use deembed instead of shift and tracking. Provide
outward_sign in instrument order, a hard absolute_error per measured
complex entry and **one** of these calibrated models.

* fixtures is one two-port file per channel. Each uses instrument then
  device channel order on both axes, including at the right port.
* coupled_fixture is one full file for n instrument channels followed by
  n device channels (n ≤ 16). Include calibrated cross terms.

Each fixture takes the usual read_snp arguments plus absolute_error.
Keep text inline or pass bytes from Python. Use the same reference
resistance, power unit and instrument labels and planes. Links and drives
refer to the **device** labels and planes, taken from the fixture files.
Each common frequency goes through [portdata](portdata.md) with all
returns. Inspect row.deembedding for conditioning, rank, observations
and S_error_frobenius_bound. The circuit uses the nominal result only.
A missing calibration or unresolved return withholds that entire matrix.
Imported status alone acknowledges file handling. Only solved rows export.

At 193 THz the synthetic mirror gives 0.6 − 0.8² × 0.5/(1 − 0.6 × 0.5)
= 1/7. Removing it recovers +0.5. At 194 THz no calibration is provided.
At 195 THz the probe transmission vanishes. Neither row exports.
A second check uses a joint mode rotation to recover diag(0.2, 0.8)
despite instrument cross terms of 0.288.

组件可用 deembed 提供逐通道双端口夹具或整组混模夹具，不与移面、追踪
同时指定。按仪器端在前、器件端在后给定行列顺序和参考面。仪器记录和
每份夹具文件分别给定复数逐项硬误差界。后续连接和激励用器件端名称及
参考面。逐频考虑多次反射，级联仅用标称值。合成例 193 THz 从 1/7 恢复
0.5，194 THz 无标定，195 THz 夹具无透射。后两点不导出，详查逐行诊断。

## Propagate finite cross-section modes / 有限截面导模传播

```sh
python -I -m os_photonics --python-example vector_path | python -I -m os_photonics.vector_path
python -I tests/vector_path.py
```

Use a vector link in a watt-normalized circuit in place of through.
For the two synthetic converters in modes.json, replace both slab links
and declare power_unit="W" on both components before solving.

```python
from os_photonics.utilities import guide

for i, link in enumerate(request["links"]):
    del link["slab"]
    path = guide("vector_path")["example"]
    del path["wavelengths_nm"]
    link.update(source="synthetic PEC", vector=dict(path, order=i, reference_wavelength_nm=1550))
```

[vectorchannel](vectorchannel.md) solves a straight, nondispersive PEC
box on the fixed grid at the reference and each exact wavelength.
Choose zero-based order within count (1–4) at the reference.
[porttrack](porttrack.md) aligns each entire retained basis to that
reference using the declared relative field and absolute index bounds.
Incomplete or ambiguous retained bases have null through. Compare
diagnostics for cutoff versus solver failure. Check mesh and window
index changes in mode. Bounds constrain label assignment only.
Omitted modes, crossings between samples and lead compatibility remain
the caller's responsibility.

The matched reciprocal factor is exp[(iβ − α/2)L] with L=length_nm
in metres and optional nonnegative empirical α=alpha_power_m_inv.
There is no open-boundary radiation, junction coupling or propagation
error bound. The installed 10 µm example gives 0.38803+0.92164i at
1000 nm. The second retained mode is unavailable at 2500 nm.
The test checks the discrete PEC sine dispersion on both branches
and a standalone receiver. Two of three 1 W lines are covered.

以瓦归一的器件可用 vector 连接段，固定无色散 PEC 盒在各真空波长解全矢量模。
参考波长下从零指定阶次，保留 1–4 模，以给定场和折射率误差逐频对齐。
保留基不完整或模序不确定时传播系数为空。检查求解诊断、网格和扩窗差异。
示例 2500 nm 第二模缺失。两转换器联算三条各 1 W 谱线，覆盖两条。
假定端口配对匹配，未计算开放边界辐射、接头混模或传播误差界。

### Open circular fiber / 开放圆光纤

```sh
python -I -m os_photonics --python-example fiber_path | python -I -m os_photonics.fiber_path
python -I tests/fiber_path.py
```

Use `os_photonics.fiber_path.solve(**case)` for distinct vacuum wavelengths
in nm. For a circuit link set `channels`, `source` and `fiber` (the same
case without wavelengths_nm). Both ends must represent the same unit-W
mode with aligned axes and phase conventions. Match by symmetry and
radial order in a straight circular isotropic guide with infinite cladding.
For [HE11](fiberhe.md) fix polarization_rad (default 0). Inspect dispersion
separately from phase, especially at material knots. [TE01 and TM01](fiberhigher.md)
retain the signed V margin. No higher hybrid modes or bend coupling.
Supply real indices or sourced lossless models (table rows [nm,n,0]).
The reciprocal factor is exp(iβL − αL/2), α an optional phenomenological
power attenuation in inverse metres. The S matrix is unavailable if any
requested branch is missing. Inspect paths before exporting solved lines.
A solver_error preserves the diagnostic, including material or V limits.

合成示例按圆对称性、径向阶数及固定偏振轴逐波长追踪。直纤无限包层，
两端同模同参考约定，归一到瓦。无弯曲和端面失配，额外衰减按功率指定。
独立调用给真空波长列表，级联用 fiber 键并删去 wavelengths_nm。
TE01 在 2200 nm 截止，导出只含有解频点，需另存原报告。安装后运行上方
测试，135 THz 截止，194 THz 缺测，193 THz 输入 1 W 得 exp(−0.001) W。

### Export a guide directly / 直接导出导波段

```python
from os_photonics import path_ports, touchstone
from os_photonics.utilities import guide
case = guide("path_ports")["example"]
report = path_ports.solve(**case)
print(report["samples"])
component = touchstone.export_s2p(report)
print(component["text"])
```

Use `python -I -m os_photonics --python-example path_ports | python -I -m os_photonics.path_ports`
for the same report, usable with port_receiver. Supply positive decimal Hz
strings. Select model fiber, vector or slab with the corresponding
fiber_path, vector_path or slab_path parameters except wavelengths_nm.
Reference planes run from start_nm (default zero) to start_nm + length_nm.
Choose reference_ohm for file exchange only. Waves are normalized to W
(slab W/m). The through factors are reciprocal with zero reflection in
matched modal bases. Save the report and channel metadata alongside
Touchstone text. Only resolved samples are exported, without interpolation.
A fully unavailable report remains readable but cannot produce a file.

独立导出无需夹具。频率用十进制 Hz 字符串，模型参数省去波长列表。
参考面从 start_nm 到该值加段长。参考电阻仅用于文件交换。两端同模匹配，
无反射，平板按 W/m，圆纤和 PEC 盒按 W。示例只导出 193 THz，
135 THz 截止原因仍在完整报告中。全部缺失时不能导出。

### Multiple fiber modes / 多模光纤

```python
case = guide("path_ports")["example"]
del case["parameters"]["branch"]
modes = ["HE11_x", "HE11_y", "TE01", "TM01"]
case["parameters"]["modes"] = modes
case["channels"] = [side+m for side in ("L", "R") for m in modes]
report = path_ports.solve(**case)
component = touchstone.export_snp(report)
```

Choose any nonempty subset in place of branch and polarization_rad.
Use that order first at the start and then at the end. Ideal matched
propagation preserves the Cartesian polarization pair and has no
intermodal mixing. If any mode is unavailable, the entire matrix at
that frequency is absent. Inspect missing_modes by zero-based index
and paths for individual branches. Rerun with a smaller basis only
when physically justified.

按起面、末面依次填写同序通道。只求指定子集，固定横向基，模间不耦合。
任一缺模则该频率整张矩阵缺失，按从零开始的序号检查缺模原因。
如仅使用基模，须显式改用较小基组重算。

### Project sampled fields onto a bidirectional link / 双向采样场导入

```sh
python -I -m os_photonics --python-example fiber_trace | python -I -m os_photonics.fiber_trace
python -I tests/fiber_trace.py
```

Use fiber_trace.solve with the same fixed-axis fiber parameters and
a single decimal frequency_Hz. Each end supplies [fiberport](fiberport.md)
weighted samples, source and optional disk_window, or the string "dark"
for a known zero incident field. Keep the same +z axis at both ends.
Only forward coefficients on the left and backward ones on the right
enter the incident line. Retain projections for omitted modes, finite
window diagnostics and signed residuals. The receiver uses the nominal
projection even if disk quadrature is unresolved. Check diagnostics
before use. No estimate of an unknown exterior field, launch reflection
or field consistency between planes. A zero projection has no receiver
power report. The installed one-point example illustrates syntax only.
The test integrates two unit HE11 modes with opposite directions.

两端共用正 z 轴、横向坐标、峰值复场与面积权重。左端取正向、右端取反向，
仅已知无入射才填 dark。原始投影保留反向波、未选模式及截窗诊断。
即使积分未决也可计算名义投影，需另行检查误差。零投影不生成接收功率。
单点示例仅演示输入，测试按芯包分区积分反向传播的两支单位瓦基模。

### From a finite aperture to a fiber / 有限孔径到导模

Run `python -I examples/aperture_fiber.py`. In fiber_trace.solve replace
left samples by `left=dict(aperture=job, axis_nm=[x,y])`. The vector
[finite_aperture](finite_aperture.md) job omits plane.wavelength_nm.
The exact frequency sets the common vacuum wavelength. Its output plane
must equal start_nm. The fiber axis is in world nm there. Use the output
pixel centers and dx_nm × dy_nm for the tangential projection, at most
16384 samples. Check window and pitch sensitivity independently of source
subcells. The saved aperture includes the vector field and signed flux.
The incident trace is prescribed. No self-consistent facet reflection
or correction of unmeasured tails is included.

示例给出方孔到直纤的合成投影，左端用孔径任务和纤轴世界坐标，频率决定真空
波长。输出面须与光纤起面重合，以像元中心和面积积分。固定孔径，纤轴横移
450 nm 后 TM01 出口约 24.92 µW。仅为给定场的截窗投影，未求端面反馈，
不能当作器件实测耦合效率。保留场、通量及投影诊断。

### Internal vector fields / 纤内复场

In fiber_trace.solve add `points_nm=[[0,0],[120,80]]` (fiber-relative
transverse positions) and `distances_nm=[0,5000,10000]` for a 10 µm
guide. Each planes entry holds complex peak E_V_m and H_A_m and signed
time-average flux_z_W_m2. Opposite directions travel d and L−d with
the same modal attenuation. Reflection of the basis through a transverse
plane reverses longitudinal E and transverse H. A standing wave can have
zero net flux and a nonzero field. Only the chosen guided subspace is
reconstructed. Radiation, fields at discontinuities and local material
loss from a phenomenological path attenuation are outside this model.

points_nm 是相对纤轴的横向位置，distances_nm 从起面沿正 z 计。
所选导模双向相干叠加，反向基翻转纵向电场与横向磁场。可查看复峰值场
和有符号时间平均通量。驻波零净通量仍可有电场。未重建辐射模和突变近场，
不能从经验衰减系数推出局部发热。

### Independent trace reading / 独立读场

```python
from os_photonics import archive
from os_photonics.utilities import guide
job = guide("fiber_trace")["example"]
job.update(points_nm=[[0,0],[220,70]], distances_nm=[100,300])
row = dict(id="link", request=dict(utility="fiber_trace", arguments=job))
archive.write("fiber.zip", [row], source="synthetic")
```

```sh
python -I -S examples/read_fiber.py fiber.zip link 1
python -I -S examples/read_fiber.py fiber.zip link 1 --csv
```

Use a fresh filename. The standalone script verifies the record digest
in a trusted archive and selects a zero-based plane. Transverse positions
are relative to the fiber axis. z includes the start coordinate. Use JSON
to keep the original modal parameters. The CSV lists complex peak fields
and signed axial flux density. No quadrature areas are assumed.
Optional `--areas weights.json` takes one positive nm² value per point
in order. With valid integration weights, use the returned samples
with a source identifying the record digest in a new fiber_trace input
at the same frequency and aligned plane. Check modal windows again.
Two points only demonstrate the format.

新归档用新文件名，按从零开始的面序号读取。坐标 x、y 相对纤轴，z 含起面位置。
无积分权重时 CSV 面积留空。可按点序提供正面积列表，单位平方纳米。
如重新投影，需核对频率、参考面、坐标轴和截窗，注明原记录摘要。此处两点仅演示格式。

### Independent fiber lines / 多谱线导模

```sh
python -I -m os_photonics --python-example fiber_lines | python -I -m os_photonics.fiber_lines
```

fiber_lines.solve uses common fiber_trace geometry with a list of
{frequency_Hz,left,right} records. Combine coherent fields at each frequency
first. Different lines are mutually incoherent. Each keeps its own complex
samples in input order. Sum outgoing watts by channel and signed flux
densities by point. Inspect each projection and its window diagnostics.
A known dark input is supported. A missing branch makes full totals null.
Covered totals include only complete lines, without estimating the missing
input. Use touchstone.export_snp on report for frequency-ordered export.
The installed example loses TE01 at 135 THz and retains 193 THz.

同频先相干叠加，再逐谱线独立投影。各线保留复场，跨频只加出射瓦数和逐点
有符号通量密度。缺模时完整总量为空，已覆盖部分不补偿。显式暗输入可贡献
零功率。各线均须另查截窗和积分误差。

### Oriented fiber entrance / 任意取向的光纤入口

```python
from os_photonics.utilities import guide
from os_photonics.fiber_trace import solve
path = guide("aperture_path")["example"]
path["plane"].pop("wavelength_nm")
path["steps"] = path["steps"][:1]
job = guide("fiber_trace")["example"]
job.update(left=dict(aperture_path=path, axis_nm=[100,100]), right="dark")
result = solve(**job)
print(result["aperture"]["fiber_frame"])
```

Use a vector [aperture_path](finite_aperture.md) ending on the input
facet. Omit the wavelength as above. Here axis_nm is measured in local
u,v from the first center. The fiber extends along u × v. start_nm is
the longitudinal port coordinate assigned to this entrance, independent
of bench z. In aperture.fiber_frame the bench origin is the entrance
axis point. Add distance_nm times normal to locate later sections.
For fiber_lines, use the same registered fiber frame across all resolved
lines. This remains a prescribed projection. The tiny example only
illustrates registration. Check aperture tails and quadrature before use.
See tests/tilted_fiber.py for rotation, signed flux and spectral cutoff.

在左端提供省去波长的矢量 aperture_path，末观察面与光纤入口重合。
axis_nm 在末面局部 u,v 上从首点中心量取，光纤沿 u×v 延伸。start_nm 是
入口在端口纵向坐标中的位置，独立于台架 z。返回的 fiber_frame 给出台架
中的入口轴心，沿 normal 方向增加 distance_nm 可定位后续横截面。多频
合并时各有解谱线须使用同一光纤坐标系。仍为给定场的投影，小例仅示意配准，
请另查截窗尾部和积分误差。

### Tested frequency segments / 经留点检验的频段

Use port_receiver.interpolate or add --interpolate to port_receiver.py.
Keep the solve request, adding knots_Hz (ordered frequency strings),
max_step_Hz (string) and tolerance (absolute Frobenius norm).
Every recorded line remains exact or unavailable as recorded. Between
knots interpolate real and imaginary S linearly only for missing lines.
All intervening recorded rows are checks. Require at least one inside,
a common power basis and planes, passive solved rows throughout, and
all checks within tolerance. Ensure consistent mode tracking and phase
gauge externally. No extrapolation, inferred absorption or heat transfer.

Optionally supply curvature_per_Hz2, an externally justified upper bound M
on the Frobenius norm of the second frequency derivative throughout each
interval. With exact samples the linear remainder is at most
M(f−a)(b−f)/2. Multiply by the input vector norm to bound each outgoing
amplitude error, then square magnitude ranges and sum across lines.
These conditional ranges exclude data and floating-point error. A
contradictory interior check rejects the interval. Passing checks do
not prove the derivative bound or exclude unobserved cutoffs.

运行 `python -BI tests/port_interpolation.py`。合成 TE01 在 193–195 THz
中点复矩阵差 0.13361，超过 0.1 时不插值。193–194 THz 中点差 0.03378，
可按同一判据接收。仅补未采频率，保留已记录的截止和失败。需自行确认
模态、相位及参考面一致。给定全段二阶导数范数上界后才输出条件功率区间，
独立理想延迟对照覆盖 8 W 和 1 W。不推断热源或连续域精度。

For uncertain samples pass sample_errors with one frequency_Hz, source and
nonnegative frobenius radius per solved row. Omission assumes exact samples.
At a held frequency, add the linearly weighted endpoint radii and check
radius to the nominal discrepancy for the tolerance gate. A curvature
conflict requires a discrepancy beyond both uncertainty and curvature
combined. At a new line, combine endpoint uncertainty and the conditional
curvature remainder. Recorded lines need only their own radius.

Pass analyzers as a mapping of names to complex unit vectors in the
outgoing channel order. Each is an alternative measurement of |v†b|².
Combine amplitudes before taking power, then sum across frequencies.
Different analyzers need not be orthogonal. Do not sum them as independent
power channels. Missing lines prevent a total. The ideal-delay control in
tests/port_interpolation.py has a nominally dark analyzer with conditional
upper power 0.325 mW and the bright analyzer interval contains 4 W.

可给每个已解频点注明来源和复矩阵 Frobenius 误差半径。留点判定同时
计入两端加权误差及该点误差。新频率的读数范围还需要全段曲率上界。
analyzers 按输出通道顺序给复单位矢量，每项独立相干投影后跨频加功率，
不要求互相正交，不能直接相加。名义暗端为零仍可能有泄漏。

### Frequency-dependent power-wave gauges / 逐频模态规范

Give port_receiver.solve, interpolate or heat a gauges list with exactly one
entry per solved frequency. Each entry gives frequency_Hz (string), source,
native_channels in that sample's order, common_channels in request order,
and incident and outgoing matrices of [real,imaginary] pairs. Each column
expresses one common wave in native coordinates. Only square unitary changes
within a reference plane are supported. Map only compatible physical ports.
The caller must identify corresponding modes and supply the alignment,
including any backwards-mode conjugation. This cannot recover phase from
power. Use the same phase convention and normalization throughout.

With incident U and outgoing V the receiver forms V† S U **before** testing
held frequencies or interpolating. Lead and omitted-channel powers use
native incident waves U a. Sampled heat uses those waves too. No heat is
inferred between samples. Exact unitaries preserve Frobenius error radii.
Include any gauge uncertainty in sample_errors and give curvature for the
common frame. The returned gauges record the supplied maps.

给每个已解频点一条 gauges，列出字符串频率、来源、原通道和共同通道
顺序，incident、outgoing 分别按实虚对列出共同基到原基的酉矩阵。仅限
同参考面内相容通道，反向基共轭等约定由调用方给出，功率不能补相位。
先转换再做留点与插值检验，实采频点的热源用原基入射波，未采频点不补
热源。酉变换本身的误差需计入样本半径，曲率按共同基给定。

Run `python -BI tests/port_gauges.py` for an affine synthetic matrix,
standalone -IS interpolation, two-sided coherent heat and invalid maps.
合成仿射矩阵在 194 THz 留点差 1.78×10⁻¹⁶，另核双端相干热源和无效变换。

### Nonorthogonal modal coordinates / 非正交模态坐标

```sh
python -I -m os_photonics --python-example port_metric | python -I -m os_photonics.port_metric
python -BI tests/port_metric.py
```

For external full-rank modes use NumPy and `port_metric.solve`. At each
frequency give the coefficient map b = S a, and Hermitian positive definite
incident_gram and outgoing_gram in the same channel order. Entries are
[real,imag]. Power is a†Gᵢa or b†Gₒb in W or W/m, with exp(-iwt), positive
power in each travel direction and no incoming/outgoing cross term.
Use zero overlap between distinct physical ports, including all distinct
reference planes. Evanescent, indefinite and singular metrics are unsupported.

Ordered Cholesky gives G = R†R with upper triangular R and positive diagonal.
The saved incident_to_power and outgoing_to_power take coefficients to
orthogonal amplitudes. Labels prefixed with power: depend on the supplied
order. Preserve native field phase and ordering over frequency or register
the resulting orthogonal frames before interpolation. A factor condition
number above max_condition withholds S. Otherwise max_power_gain is the
squared largest singular value of Rₒ S Rᵢ⁻¹. The passive flag compares it
to 1 + gain_tolerance and leaves gain visible even on failure.

Pass the result to `port_receiver.solve` for offline replay in the new
basis. For original coefficients use `port_metric.apply(report=report,
lines=[dict(frequency_Hz="193e12", incident=[[1,0],[0,.5]])])` at solved
samples. Read native_outgoing as coefficients only. The test checks sums
against direct complex field superpositions on three synthetic samples.

外部求解器逐频提供系数散射矩阵和入、出两个厄米正定功率矩阵，复数用
[实,虚]。沿各自传播方向取正功率，单位 W 或 W/m，时间约定 exp(-iwt)。
不同物理端口间重叠置零。要求入、出之间无净功率交叉项，暂不支持倏逝、
不定或奇异度量。按输入通道顺序作正对角上三角分解，两个换基矩阵把
系数变成正交功率波。任一因子的条件数超 max_condition 则不给该频点
散射矩阵。归一化后最大奇异值平方超过 1 + gain_tolerance 会标记非无源。
跨频插值前须统一场相位和次序或配准正交基。正交表可离线交给
port_receiver，原坐标用上面的 apply 在已解频点驱动。native_outgoing
是系数，不能直接对其模方求和。测试独立叠加三分量合成复场核对功率。

### Power metrics from tangential fields / 由端面切向场求功率矩阵

Use `port_metric.from_fields` or `python -I -m os_photonics.port_metric --fields`
with the previous W request and a nonnegative cross_tolerance. Each
sample now supplies frequency_Hz, S and faces. Each face lists channels
at one reference plane, positive quadrature weights area_m2 and incident
and outgoing arrays indexed by local channel then quadrature point.
At each point supply peak [Ex,Ey,Hx,Hy] phasors in V/m and A/m as four
real/imaginary pairs in an orthonormal frame with x cross y pointing
outward. Register both directions on the same points. Assign each channel
to exactly one face. Channel names set the order in S.

The Hermitian part of the integrated complex flux yields the outward
power form with diagonal blocks −Gᵢ and Gₒ and off-diagonal block C.
The spectral norm d of Rᵢ⁻† C Rₒ⁻¹ bounds the omitted cross term by
d times the sum of directional powers. Above cross_tolerance, coupled_flux
withholds the orthogonal S and passivity flag. Below it the flag concerns
only the separated powers. Verify field sampling, registration, signs and
the permitted residual independently. This input does not fit S.

用上节 W 输入，另给非负 cross_tolerance，逐频改给 frequency_Hz、S 和
faces。各面列本面 channels、正面积权重 area_m2、incident 和 outgoing。
依次按本面通道、采样点给 [Ex,Ey,Hx,Hy] 四个峰值复数对，单位 V/m、A/m。
两方向共用点位，正交局部 x 叉乘 y 指向外侧。每通道仅属一个面，面内
参考面一致。对复通量积分取厄米部，得到两个方向的功率矩阵和交叉块。
relative_cross_bound 乘双向功率之和界定略去的交叉功率。超限则保留原始
采样与诊断，不给正交 S 和无源结论。限内的无源标记仅针对分离功率。
采样误差、方向与配准另核，散射矩阵须自行提供。

Run / 运行 `python -BI tests/port_flux.py` for independent pointwise flux
and an incompatible impedance / 独立逐点功率对照与波阻抗不相容的合成例。

### Transport nonorthogonal field bases / 非正交端口场配准与跨频跟踪

Use port_metric.track or python -BI -m os_photonics.port_metric --track
with the from_fields request. Add uv_m, one distinct local [u,v] point
per area on every face. Keep coordinates, weights, local axes, channel
sets per face and reference planes fixed. Point and face order may vary.
Give positive impedance_ohm to scale H alongside E, min_overlap in (0,1]
and nonnegative max_relative_error.

Increasing frequency starts in the first Cholesky power basis. On each
face separately for each direction the weighted E,H columns in power
coordinates are aligned to their previously transported counterparts by
the closest unitary in Frobenius norm. Inspect relative fit error against
the previous norm and the minimum principal cosine between subspaces.
A failed step withholds S and breaks the following chain. Start a new
series to set a fresh anchor. For solved rows use port_metric.apply in
original native coordinates or port_receiver.solve in tracked coordinates.
This choice of gauge can mix modes and accumulate drift. It supplies no
independent absolute phase reference, modal identity or group delay.

每面按 uv_m 坐标配对，不插值。局部轴、面积和参考面须一致，磁场按
impedance_ohm 缩放。以最低频功率坐标为起点，逐频分面、分方向拟合
酉矩阵，同时检查最小主角余弦和相对残差。失配停止，不跨断点。
安装后运行 python -BI tests/port_transport.py，合成三频更换非正交基、
相位和点序，核对 S 与原生出射系数。正交偏振替换中断，错位拒绝。
跟踪可能混模和累积漂移，不能代替独立相位标定。

### Changing port grids / 异网格端口

Pass cell_grids=True to port_metric.track. Replace uv_m and area_m2 on
every face by edges_m=[u_edges,v_edges] with strictly increasing metre
coordinates. Fields are constant per rectangle with u varying fastest.
The returned uv_m then denotes the lower corner. Each face must keep
its exact outer domain. Flux normalization uses native areas. For each
adjacent frequency pair the registration compares both bases on the
union of edge coordinates weighted by the square root of intersection
area. Memory must fit that refined pair. No interpolation beyond the
aperture or correction for unresolved subcell variation is included.

局部矩形网格按 u 快变给定常值复场。每面边界保持一致，原格核算通量，
相邻频率两套格线求并后按交叠面积配准。输出 uv_m 指左下角。需容纳
相邻两面的公共细分，格内变化需另核。运行 python -BI tests/port_cells.py
检查正交分割、相位变化及部分重叠，宽度比 1:2 的同起点均匀场
重叠为 1/√2，超过残差限时中止追踪。

### Anchors and chunks / 独立相位锚和分频续算

Use port_metric.track(...,anchor=dict(source=note,frequency_Hz=f,faces=faces))
at the first frequency f of a segment. Supply independent complex incident
and outgoing references in the same convention. Their ordered flux
orthogonalization defines the power coordinates. The first sample must
pass the same registration tests as later transitions. The reference
contains no S data. Keep the original reference and all chunks.

Pass resume=port_metric.checkpoint(report) to track a strictly higher
chunk instead. This JSON stores the last solved face data, basis maps and
settings. Use trusted checkpoints and identical registration conditions.
A failed endpoint cannot resume. Start a new report with a new reference
after a gap. Keep separate segments separate for interpolation. Without
a calibrated reference, tracking retains an arbitrary initial basis.
Neither an overlap test nor a checkpoint certifies phase accuracy.

每段首频可用独立标定的入射和出射复场定相，按通量有序正交化，
首频也须满足重叠和残差限。分批时保存末频场及变基，以相同条件
按严格递增频率续算。保留可信断点和原始各段，失配后另起新段并
独立给锚，禁止跨缺口插值。运行 python -BI tests/port_anchor.py
核对变网格五频点、JSON 接续、失配和重新定相。合成锚无实测精度含义。

### Correlated reference errors / 相关锚误差与跨频曝光

Use port_metric.ensemble (CLI --ensemble) with the common track settings
and scenarios instead of samples and anchor. Each id, positive weight,
anchor and complete samples describes one joint calibration realization.
Change anchor traces, measured fields and S together as needed. Retain
every realization and its registration diagnostics. Use the same physical
labels for the uncertain references. No continuous error guarantee.

Pass the resulting report to port_receiver.gates (--gates) with a solve
drive in tracked coordinates, analyzer (complex unit or attenuating mode,
conjugated on projection), windows_s (start, stop pairs). Frequencies are
positive rational strings. Phases refer to t=0. Exact line differences
enter the rectangular beat integral. Supply mutually coherent lines.
mean_W and covariance_W2 are population moments over normalized weights
of the window-averaged powers. Missing requested data block both moments.
Inspect per-line passivity separately. No electronic or shot noise.

每一情形同时给出独立锚、全频端口场和散射矩阵，保留同一情形跨频误差。
各频点入射复幅以同一时刻为相位原点。按矩形曝光积分拍频后，
用情形权重汇总各窗均值与总体协方差。缺测不删情形。运行
python -BI tests/port_ensemble.py 检查纯标准库离线接收及解析负相关。

### Signed face flux / 不定通量

Use port_metric.signed or `python -BI -m os_photonics.port_metric --signed`
with the from_fields request omitting cross_tolerance. For each face
diagonalize the complete Hermitian outward Poynting form including both
directions. Scale its eigenvectors by sqrt(abs(eigenvalue)) to map native
pairs to negative and positive coordinates. Require equal counts and
no null space. Project [I,S] stacked vertically onto both subspaces,
then right-divide the positive mapping by the negative mapping. Reject
ill-conditioned maps or a smallest incoming singular value below the
joint map norm divided by max_condition. Use port_metric.apply for a
native stimulus. The exported S works with port_receiver.solve in
signed coordinates. Only the net power difference is invariant.
Phases and degenerate eigenvectors need external registration across
frequencies. The original from_fields still rejects excessive cross flux.

每个端面同时处理入射和出射的复场，保留交叉项。要求正负惯性指数相同、
无零空间且入射映射可稳定求逆。signed 通道名标记端面内按特征值排列的
坐标槽，不能直接当成原传播模式。原系数驱动用 apply，净流出等于正功率
减负方向功率。跨频相位和简并换基另需标定。tests/port_flux.py 原交叉
超限仍未决，联合求解与独立 E、H 叠加积分一致，净流出 −10.693668 mW。

### Common anchor phase / 连续锚相位

In port_receiver.gates use e.g.
`anchor_phase=dict(source="synthetic",range_rad=[-1,1],incident=[0,1],outgoing=[0,0],parts=8)`
on already registered channels. Let θ range continuously over the stated
interval. Entry jk of each S acquires exp(i θ (incident[k]−outgoing[j])).
The same θ applies to every line. The receiver integrates rectangular
beats, combines identical phase slopes, then bounds each sinusoid on
each equal subdivision including interior extrema. phase_bounds_W
gives per-window ranges and their hull across scenarios. The nominal
mean and covariance still refer to θ=0, even if outside the interval.
Multiple slopes can overestimate ranges. No rounding allowance or
uncertainty in mixing angles is included.

已配准通道共用一个连续相位变量，各通道分别指定入射、出射斜率。
跨线先合并同斜率再分段包络，保留内部极值，逐窗报告各情形范围及总包络。
各窗极值未必同时达到。均值与协方差仍指零相位扰动。多斜率可能偏宽，
未计舍入与非对角换基误差。tests/port_phase.py 独立核对双频双通道、
区间内部最大和入出同斜率抵消。

### Track both signs / 双符号通量配准

Use port_metric.track(signed_flux=True, ...) or --track with signed_flux
true, omitting cross_tolerance. Supply uv_m or use cell_grids as above.
The lowest frequency establishes the signed eigenbasis. On each face
the inverse joint transform synthesizes E and H from **both** native
directions for each signed unit wave. The two signs then transport
separately. Rotations update the joint transform, projected drive and S.
Use checkpoint to continue. An optional anchor at the first frequency supplies sourced
faces without S. Factor their joint flux directly. Reject an unbalanced
or ill-conditioned transform. The external signed eigenvectors define
the reference, including the eigensolver convention within degeneracies. A change of native coordinates that changes the sign subspaces
can cause a tracking mismatch even for an unchanged device.

联合变换逆矩阵合成两向原始场，按正负通量分别配准，保留交叉项。
首频可给外部 anchor 的双向场，直接分解联合通量，拒绝符号失衡或病态锚。简并仍受特征基选择影响，可断点续算。原始坐标非酉变化可能改变
正负子空间。错配后禁止跨缺口续接。tests/port_signed_track.py 对照
酉混模、复相位、异序采样与独立总场净通量。

### Ordered mode rotations / 连续混模误差

Pass anchor_mix to port_receiver.gates in place of anchor_phase, without
gauges. For example, use the following for independent launch and
analyzer errors. Use the same axis index to share an error across rotations.

    dict(source="synthetic", axes=[dict(range_rad=[-.3,.4],parts=2),
                                  dict(range_rad=[-.1,.2],parts=3)],
         rotations=[dict(direction="incident",channels=["a","b"],axis=0,slope=1),
                    dict(direction="outgoing",channels=["a","b"],axis=1,slope=1)])

At every frequency rotate the incident vector and analyzer separately
in list order by slope times the indexed angle, using rows (cos,−sin)
and (sin,cos). Select physically mixable channels at the same plane.
Group equal Fourier slopes before enclosing the cosine terms per box.
mix_bounds_W spans all boxes and scenarios for each exposure. Mean
and covariance remain nominal. Cost grows with the product of parts
and quadratically in the expanded line terms. Floating arithmetic,
with optional complex mixing. Set phase_rad on each rotation and
optionally add the angle indexed by phase_axis to that fixed offset.
For the resulting φ multiply the upper off-diagonal by exp(iφ) and
the lower by exp(−iφ). Reuse an axis to correlate phase with rotation.
See tests/port_mix.py.

同一轴在所有频点、旋转与曝光间共用。按顺序旋转入射与检偏向量，
仅用于同面可混合模式。合并相同斜率后逐盒包络，输出每窗功率范围，
均值协方差仍按标称。分段数乘积决定盒数，每次旋转的 phase_rad 可再加 phase_axis 指定的连续变量，右上和左下分别乘正负相位因子。可与转角共用轴，不与 anchor_phase 合用。

### Guided receiver returns / 导模接收回扰

    from os_photonics import port_receiver
    loop = port_receiver.feedback(**request, load=network,
                                  load_source="synthetic", max_condition=100)
    if loop["status"] == "computed":
        loaded = dict(request, lines=loop["loaded_lines"])
        heat = port_receiver.heat(**loaded, heat_fraction=1)

Supply a solve request with report and a second passive report network
in the same channel order, planes, units and phase. Use gauges for the
device and load_gauges for the return when needed. The latter maps
device outputs back to incident waves. Include path phases in the return.
Use --feedback with NumPy. The optional heat step requires a sampled
hybrid device. For each exact line solve (I−RS)a=d with fixed injected
wave d. Reject when max(1,largest singular value) divided by the smallest
exceeds max_condition, or at singularity. This screens amplification and
conditioning, without establishing dynamical stability.

Inspect free, checks and covered_receiver. The latter covers only
solved loops. Missing lines suppress loaded_lines. Net load power
is |Sa|²−|RSa|², in the input power unit, and can include unobserved
outputs. Net device power plus net load power equals |d|² plus
2 Re(d†RSa). Neither net value alone measures heat. Window deltas
compare loaded against free outgoing fields. Unretained guided modes,
radiation and evanescent waves do not feed back. No dynamics or
automatic recalculation of the loop after a temperature change.

同一参考面、相位、通道与功率单位下，逐线闭合被动复矩阵。外路传播相位
需含在负载中。固定注入下保留源与回波干涉。缺频与奇异回路分列，仅全覆盖
才给完整带载入射，可另算体热。只回送已导出的通道，热态更新后需再闭合。
tests/guide_load.py 用 45 次往返核对，合成两线右窗分别增加 5.197 与
4.381 µW。该示例负载并非实测。
