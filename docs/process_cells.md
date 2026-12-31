# Calibrated process films / 标定后的工艺盒膜系

Set both `export_table` and `export_process_boxes` on a process_lots
system before freezing the acquisition protocol. Use the same complete
study, including the raw acquisition files as strings, as in
[processcover](processcover.md). Example after defining study and rows
as in [the installed test](../tests/process_cells.py):

```python
from os_photonics import process_film, process_table

bundle = process_film.bind(study=study, system_id="new", films=[
    dict(device="part", samples=[dict(wavelength_nm=600, angle_deg=0,
                                      launch=launch)])], max_samples=16)
report = process_table.replay(bundle=bundle, rows=rows)
```

Pass the same keyword objects as JSON on stdin to
`python -BI -m os_photonics.process_film` and
`python -IS path/to/process_table.py` respectively. Only generation
needs Node. The default 4096 limit counts film samples summed across
devices and cells before field generation. It excludes the initial
process search and does not limit bytes. Treat bundles as private.
They contain the design, material alternatives, source information,
meter priors, calibration reports and acquisition digests. Retain
the original study for regeneration.

In data.evidence.models inspect shared_training and shared_joint
(per profile under profiles if present). Feasible witnesses give a
compatible calibration and training or joint lot boxes. A missing
witness supplies no calibration estimate. Selection uses training
only. Each data.cells entry links to this material by model id and
to its own fresh process box by zero-based index in base.models.
The meter constrains the material interpretation of measured power.
It supplies no phase. A fresh fabrication has independent thickness
errors. Never transfer the witness coupon thickness to it.

Point coordinates in order are scale, shared nm offsets, normalized
error axes and individual nm offsets in stack and layer order.
Each selected device uses front coatings between transparent media,
constant or tabulated indices for signed n,k shifts. See
[film conventions](processcover.md#generate-converter-tables-from-stacks--从膜系生成双侧离线表)
for local power bases, reference distances and launches. The four Jones
channels, actual simulated stack and layer loads at the requested launch
are in films. Replay may use new receiver paths, retaining only that
cell's power intervals. Stored loads always refer to the original launch.
For nonzero box widths, sample_decision uses center fields and cell power
intervals. Overall acceptance stays unresolved, even when every sample
passes. All simulations are conditional on the supplied models.

在锁定采集方案前给 process_lots 整机同时打开 export_table 和
export_process_boxes。上方两个调用分别生成、读出。也可用 JSON
经标准输入调用，读出只需标准库。默认预算在工艺搜索后、场计算前
限制所有盒与器件合计 4096 个谱角样本，不限字节。整档保留设计、
材料、标定参数、采集摘要和来源，应本地保存，并另存原始输入。

在 data.evidence.models 检查训练与联合标定可行点，多线型时逐个查看
profiles。没有可行点不代表已确定标定值。仅凭训练筛选材料。各盒
通过 model 对应材料，以 index 对应该模型从零计的独立新制程盒。
仪器只约束功率数据对应的材料，复相位来自模拟。见证片膜厚不移植到新品。
坐标依次为比例、公共厚度偏差（nm）、归一化误差轴和各器件逐层独立偏差（nm）。
支持透明两端之间的正面膜及常数或表格 n,k 偏移。films 给出中心膜系、
双侧四个复通道和原始入射对应的逐层吸收。离线可改光路并混合同盒功率区间，
原始层热量保持不变。盒有宽度时仅给中心模拟判定，整体验收保持未决。

Run `python -BI tests/process_cells.py` after installation. Synthetic CSV
references give gain 1000 and dark 20 counts at fixed drift 3 counts/s.
Independent Airy amplitudes on both sides yield heat fraction
1 − |r+t|² under equal in-phase illumination. Across 16 cell centers
the standalone readout gives 55.58–79.81 µA at 0.7 A/W under 1 mW.
合成原始计数，独立 Airy 复幅核对同相双侧吸收及离线电流，非实测。
