# Offline ellipsometry CSV / 离线椭偏观测

Save this synthetic table as `glass.csv`. The second row requests a prediction only.
将此合成表保存为 `glass.csv`。第二条数据整行缺测，仅用于预测。

```csv
wavelength,angle,psi,sigma_psi,delta,sigma_delta
500,0,45,1,359,0.5
550,0,,,,
```

```python
from os_photonics import solve
from os_photonics.ellipsometry import read_ellipsometry, samples

table = read_ellipsometry("glass.csv", source="generated", specimen="glass",
                          instrument="ideal", kind="synthetic", split="fit",
                          wavelength_unit="nm", angle_unit="deg", reference="tangential")
answer = solve(dict(task="ellipsometry", stack={"substrate_n": 1.5},
                    reference="ray", samples=samples(table)))
print(answer["result"]["fit_score"])  # 4
```

```sh
python -m os_photonics.ellipsometry glass.csv --source generated --specimen glass --instrument ideal --kind synthetic --split fit --wavelength-unit nm --angle-unit deg --reference tangential
python tests/ellipsometry_csv.py
```

## Contract

The importer uses only standard Python. The first command prints the converted table.
The solver and the end-to-end test also require Node. Use one UTF-8 CSV per acquisition
and split. Set kind to `measured` or `synthetic`. Preserve the original file separately.
The table records its SHA-256 over untouched bytes, ending line numbers and input units.

Use positive vacuum wavelength in nm or um. Incidence from the incident-side normal
has magnitude below 90°. Choose deg or rad for **all** angles and standard uncertainties.
Supply either or both channel pairs. Each value needs its own positive sigma.
Leave both cells blank for a missing channel. Ψ lies in [0°,90°]. Δ retains full cycles.
The [solver](ellipsometry.md) uses Δ = arg(rp/rs) with exp(−iωt). The reflected p
basis changes sign between ray and tangential conventions. In the air-to-glass example,
normal incidence gives Ψ = 45° and tangential Δ = 0°. Observing 359° leaves +1°,
or two standard deviations, even after conversion to ray coordinates.

Call `samples(fit_table, holdout_table, ...)` once for the entire study. It rejects repeated
file digests and shared specimen/instrument/wavelength/angle across splits, including
complementary channels and missing rows. Conditions use 14 significant digits after
conversion to nm and degrees for this check. Keep identifiers stable. This cannot
detect renamed instruments or establish statistical independence. Within a file,
each converted wavelength and angle must be unique. Separate same-split files can
represent repeats. Keep the input alongside scores for provenance.

## 使用约定

导入仅需 Python 标准库。第一条命令输出换算后的表，求解和端到端测试还需 Node。
每份 UTF-8 CSV 对应一次采集及一种分组，显式声明实测 measured 或合成 synthetic。
请另存原件。表中保留原始字节的 SHA-256、记录结束行号、来源和输入单位。

真空波长为正，单位 nm 或 um。入射角相对入射侧法线，绝对值小于 90°。
所有角量及标准不确定度统一选 deg 或 rad。至少提供一对观测与不确定度列。
有效观测必须有正标准不确定度，缺测时两格同时留空。Ψ 范围为 [0°,90°]，Δ 保留整周。
[求解器](ellipsometry.md) 采用 exp(−iωt) 和 Δ = arg(rp/rs)。两种约定的反射 p 基差一个负号。
例中空气正入射玻璃，Ψ 为 45°，切向基 Δ 为 0°。观测 359° 换到光线基后圆周残差仍为 +1°，
对应两个标准差。

所有拟合与留出表须一次传入 `samples(fit_table, holdout_table, ...)`。拒绝相同文件摘要，
同一样品和仪器的相同波长与角度也不能跨组，包括互补通道和缺测记录。
跨组检查将 nm 和度保留 14 位有效数字。请固定标识，此检查无法识别仪器改名或证明统计独立。
单表内换算后波长与角度组合必须唯一。同组的不同文件可记录重复采集。请随分数保存输入以供追溯。
