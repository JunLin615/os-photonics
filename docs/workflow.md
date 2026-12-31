# Offline composition / 离线组合

Use Python workflow.solve or stdin. Run these after a noneditable installation.
The bundled synthetic example rotates a heat source into the instrument frame
and needs NumPy. Each call has its own dependencies. Check the respective
guides for units and limits.

安装后用下列命令发现允许的入口、运行合成热源旋转示例和逐行批处理。
示例需 NumPy，各操作依赖和物理单位见对应指南。

```sh
python -I -m os_photonics.workflow --list
python -I -m os_photonics --python-example workflow > job.json
python -I -m os_photonics.workflow < job.json
python -I -m os_photonics.workflow --jsonl < job.json
```

Supply steps with unique id, listed call and keyword arguments. Replace any
value with `{"$result":["id","field",0]}` to copy an earlier field by key
and zero-based list index. Use the id alone for the entire previous result.
Omit outputs for all results or give a template of these references. A
completed job only indicates calls returned. Inspect physical status,
coverage and errors explicitly when selecting outputs.

例如下方用四维表计算新光束。参数 jobs 中可用对象引用先前结果，
路径首项为步骤名，随后为字段名或从零开始的数组下标。
省略 outputs 会保留全部结果。completed 只表示执行结束，
筛选摘要时仍须查看物理状态、缺测和误差。

```python
from os_photonics import workflow
jobs = [
    dict(id="table", call="patch_table.reduce",
         arguments=dict(request=case, axes=axes, held=held)),
    dict(id="detector", call="patch_table.receive",
         arguments=dict(table={"$result":["table"]}, rays=rays))]
summary = workflow.solve(steps=jobs, outputs={"$result":["detector","channels"]})
```

Use tests/patch_table.py for the inputs. Other combinations include
film_instrument.calibrate into film_tensor.transfer, space_guide.heat
into space_grid.partition and yee3d.sheet_drives into yee3d.solve.
For binary checkpoints use the Python stream API. By default a job retains
needed intermediate results in memory. JSONL isolates failed jobs by line.
Archive a trusted job with utility workflow and arguments set to the job.

输入见 tests/patch_table.py。还可把标定传给膜系、热源传给材料分区、
电流片传给瞬态求解。二进制断点用 Python 流接口。默认所需中间结果
驻留内存。JSONL 逐行隔离失败，可用 utility workflow 归档可信作业。

Pass the same kernel.vectorchannel result to multiple boxes in space_bend.path
to reuse a six-component eigensolve (Node and NumPy, tests/workflow.py).
同一矢量模解可用于多段弯头，保持各段坐标、网格和模式顺序一致。

A missing optional numerical or peer package can yield status
missing_dependency with the package, step and completed step names.
Check status even for a JSONL record with ok true.
缺少可选科学计算或联算依赖时会列出包名、所在步骤与已执行步骤。
JSONL 的 ok 表示调用正常返回，仍需检查 status。

## Finite material and blank / 有限材料与空白参考

With NumPy, try this installed synthetic cavity study.

```sh
python -I -m os_photonics.workflow --pulse-example > pulse.json
python -I -m os_photonics.workflow < pulse.json
```

workflow.pulse_example builds an ellipsoid, evaluates its local material law
at 550 and 600 nm, and compares two 20-step transient runs on the same grid.
Each plane feeds two complex receivers. The reference is the blank forward x
amplitude under the same drive. Ratios above unity can occur in this gated
cavity comparison. Do not interpret them as passive device transmittance.
Check the common band before interpreting a result. The frequency evaluation
here checks material response only. See [Yee planes](yee3d.md).
Other installed calls include space_link.path and space_link.propagate
([spatial bends](space_guide.md)), film_tensor.solve with depth_fractions and
[film_screen.screen](film_screen.md).

上例用 NumPy 建合成椭球，在两波长核对材料频响，并对同网格、同驱动空腔
及样品做瞬态计算。整面复场投影到两个模式，除以空腔前向 x 振幅。
有限门控腔体比值可超过一，不能当无源透射率。请先检查材料共同有效域。
频域部分仅计算材料响应。

Only results needed later are retained. Set spool_bytes to a nonnegative
integer to use temporary files for live results. The limit counts ASCII JSON
payloads together, excluding filesystem overhead. Exceeding it raises a
ValueError. Temporary files are removed on normal exit or exception.
peak_spool_bytes reports the peak payload. Inputs, active operations, referenced
steps during expansion and final outputs still need RAM. Use compact outputs.
Test with tests/workflow_pulse.py including one byte below the observed peak.

只保留后续需要的结果。可选 spool_bytes 对临时文件中同时保留的 JSON 字节数
设上限，超限报错，正常返回或异常均清理，峰值见 peak_spool_bytes。
文件系统开销、输入、当前求解、引用展开及最终输出的内存另计。

## Selective temporary storage / 按路径暂存

With spool_bytes set, select_spool=true writes each distinct requested path
once and reads only the paths needed by each subsequent call. A nested path
and its parent count separately. Files are released after the last use of
each path. Unselected leaves still undergo finite JSON validation. Use a private
temporary directory. Each solver still constructs one complete step, and inputs,
the path index, selected arguments and final results must fit RAM. Omitting
outputs requests all full results. Compare tests/workflow_select.py with
tests/workflow_pulse.py. For 4096 synthetic unit-total rays a band sum and
a single reflectance occupy 38 bytes together in the tested installation.

给定 spool_bytes 并启用 select_spool 后，各条不同引用路径分别暂存，按需读回，
最后一次使用后释放。父子路径单独计费。省略 outputs 仍会请求所有完整结果。
未选择的数值仍查有限性。单步求解、输入、路径索引、所选参数和最终输出仍需内存。
4096 条合成光线取两数在本次环境共暂存 38 字节。

## Reproducible chains / 独立复算

    python -BI -m os_photonics.workflow --example coating | python -BI -m os_photonics.workflow
    python -BI -m os_photonics.workflow --example tensor | python -BI -m os_photonics.workflow

The coating job needs Node. It exports nominal and shifted manufactured
[designs](design.md) to coating_batch for witness, independent part and two
receiver checks. D300 and D150 pass the design filter. No retained product
passes both bands. Nominal D150 passes holdout but misses signal,
D300 misses holdout and pump. Audit eight pairs of watts independently
from the matching checkout after installation.

    python -BI -c 'import json; from os_photonics import study,workflow; print(json.dumps(study.record(dict(utility="workflow",arguments=workflow.example("coating")),source="synthetic")))' | python -IS examples/read_coating.py

The standalone characteristic-matrix reader uses only standard Python on a
trusted study. It checks covered s, p and unpolarized incident rays through
real constant isotropic layers, without evanescent waves. It reads retained
models, so calibration and design selection require separate verification.

The NumPy tensor job connects posed solids to [matched finite currents](yee3d.md).
Inspect line status, absolute fields, quadrature differences and transient
truncation. Run the same commands with supplier_phase.records (Node),
film_feedback.screen (NumPy and SciPy), space_field.solve or yee_current.solve
(NumPy) to obtain individual synthetic workflows. See [supplier records](supplier_phase.md),
[hot receivers](film_feedback.md) and [spatial windows](space_guide.md).

coating 需 Node，导出合规工艺成品，联合见证筛选、独立成品留出与两路整机。
D300 和 D150 通过设计筛选，但两波段无共同合格成品。上方独立脚本只用标准库，
按保留模型重算八对反透瓦数，限实常折射率、各向同性、传播波和完整覆盖，
不复核标定筛选。tensor 用 NumPy 把有位姿的实体传给同源时频计算。检查谱线
状态、绝对场、求积差和时域截断。其余命令名可按上文替换，均为合成输入。
