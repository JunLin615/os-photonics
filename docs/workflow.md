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
For binary checkpoints use the Python stream API. Each job retains
intermediate results in memory. JSONL isolates failed jobs by line.
Archive a trusted job with utility workflow and arguments set to the job.

输入见 tests/patch_table.py。还可把标定传给膜系、热源传给材料分区、
电流片传给瞬态求解。二进制断点用 Python 流接口。单个作业中间结果
驻留内存。JSONL 逐行隔离失败，可用 utility workflow 归档可信作业。

Pass the same kernel.vectorchannel result to multiple boxes in space_bend.path
to reuse a six-component eigensolve (Node and NumPy, tests/workflow.py).
同一矢量模解可用于多段弯头，保持各段坐标、网格和模式顺序一致。

A missing optional numerical or peer package can yield status
missing_dependency with the package, step and completed step names.
Check status even for a JSONL record with ok true.
缺少可选科学计算或联算依赖时会列出包名、所在步骤与已执行步骤。
JSONL 的 ok 表示调用正常返回，仍需检查 status。
