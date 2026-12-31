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
