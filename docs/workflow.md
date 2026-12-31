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
temporary directory. By default each solver constructs one complete step, and inputs,
the path index, selected arguments and final results must fit RAM. Omitting
outputs requests all full results. Compare tests/workflow_select.py with
tests/workflow_pulse.py. For 4096 synthetic unit-total rays a band sum and
a single reflectance occupy 38 bytes together in the tested installation.

给定 spool_bytes 并启用 select_spool 后，各条不同引用路径分别暂存，按需读回，
最后一次使用后释放。父子路径单独计费。省略 outputs 仍会请求所有完整结果。
未选择的数值仍查有限性。默认单步求解、输入、路径索引、所选参数和最终输出仍需内存。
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

## Solve into pages / 求解时分块

For a stack with incident rays in W and bench positions in m, provide
one JSON header then one independent ray per line. Use a new private directory.

```sh
python -BI -m os_photonics.result_pages write rays44 <<'EOF'
{"stack":{"substrate_n":1.5,"layers":[]},"source":"synthetic","page_size":1}
{"point_m":[0,0,0],"power_W":1,"angle_deg":0,"polarization":"s","band":"signal","wavelength_nm":600}
{"point_m":[0,0,0],"power_W":2,"angle_deg":0,"polarization":"p","band":"signal","wavelength_nm":700}
EOF
python -BI -m os_photonics.result_pages read rays44 --first 1
python -BI -m os_photonics.result_pages replay rays44 --count 2
```

Expect 0.12 W reflected by the bare synthetic interface. One Node session
handles all pages. Global powers and heat moments accumulate in ray order.
For open-lattice full fields use the following Python example or a JSON
header with current and page_size followed by one wavelength number per line.

```python
from os_photonics import result_pages, yee_current
job = dict(yee_current.example(), method="open", fields=True)
waves = job.pop("wavelengths_nm")
report = result_pages.write("lines44", current=job, wavelengths_nm=iter(waves), page_size=1)
print(report, next(result_pages.read("lines44", first=2))["line"]["status"])
print(result_pages.replay("lines44", first=1, count=2))
```

Use strictly increasing wavelengths in nm to catch duplicates across pages.
Keep the current drive and geometry fixed. See [Yee conventions](yee3d.md).
Each page rebuilds the material and solves independently. No transient,
contour inversion or supplier uncertainty pooling here. For stacks pass
stack, source and an iterable of distinct ray records as rays to write.
The header, one solver page, per-band totals and encoding buffers need RAM.
Replay also holds the saved page. Disk max_bytes includes file payloads and
hashes, excluding filesystem overhead. Failures can leave an incomplete
directory without manifest.json. Use trusted archives and retain the code
revision separately. Checksums detect accidental damage on touched pages.
Exact replay uses the current installation. Only a full range checks the
summary. Test with tests/result_pages.py and tests/result_spectrum.py.

In workflow.solve, a kernel.beam step with stack, source and rays can set
page_size alongside call. Use select_spool and spool_bytes. Select individual
samples or heat points by index, or compact totals. The workflow keeps the
input in memory and stores only referenced outputs temporarily.

首行为条件，后续逐行输入光线，或给 current 后逐行输入严格递增的波长数值。
示例裸界面反射 0.12 W。仅支持膜系非相干光线、固定有限源开放频域，逐页重建，
不合并供应商不确定度、不做瞬态或围道反演。索引从零起，读取和精确复算只核
所涉页，全范围才核总账。保存可信私有目录和代码版本。预算含文件内容与摘要，
不含文件系统开销，失败可能留下无清单的目录。内存需容纳公共输入、单页求解、
编码和各波段总量，复算另需原页。工作流步骤可另设 page_size，与 select_spool
及 spool_bytes 同用，输入仍驻留，临时写入指定单条场或热源及汇总值。

## Integrated installed examples / 安装后联算

```sh
for model in hot splitter gate; do
  python -BI -m os_photonics.workflow --example "$model" | python -BI -m os_photonics.workflow
done
```

Use the full development environment and tests/workflow_installed.py.
The synthetic [hot design](film_feedback.md) checks paired recipes,
lateral heat flow, calibration and blind measurements. The [splitter](space_guide.md)
imports a native OS Optics project and passes registered apertures and a
two-sided screen to the field solve. The [gated case](yee3d.md) uses FFT
on a tensor solid with a shortened drive and vacuum padding. Compare the
finite window with the transient separately from the full-decay spectrum.
The split and hot examples have no experimental data.

完整环境运行上例。hot 从膜厚设计到多斑热态标定、盲测与整机。
splitter 将 OS Optics 原生位姿和分光片交给多窗求解，后窗被遮挡。
gate 从实体到矩阵自由张量全波，使用短电流与真空隔离，同窗比较与完整
衰减谱分列。三例均为合成，不能推定实际精度。

Run `python -BI examples/beam_memory.py` after installation to compare
256 and 4096 generated rays at 64 per page. A Python 3.12 trial wrote
87,627 and 1,425,178 bytes with tracemalloc peaks near 182 and 183 kB.
Each last-ray replay touched one page. These peaks cover traced Python
allocations only. Node, native buffers and total RSS need separate measurement.
上例按 64 条分页，光线数增至 16 倍后，末条复算仍仅读一页。峰值为 Python
跟踪到的分配，未计 Node、原生缓冲及进程总驻留内存。

## Remote receiver tiles / 远端接收面分块

Use NumPy and SciPy for the open solver. This installed synthetic example
solves one frequency, saves six tiles in a temporary directory and streams
the same records into two signed flux integrals and one complex port.
The receiver step names a prior writer by id. The template can name another
writer. The workflow controls all paths, counts live payload bytes against
spool_bytes and releases maps after the last consumer. No fields survive
workflow exit. For a persistent run use a **new** private directory.

~~~sh
python -BI -m os_photonics.workflow --example receiver | python -BI -m os_photonics.workflow
~~~

~~~python
from os_photonics import receiver_store as rs, workflow
args = workflow.example("receiver")["steps"][0]["arguments"]
rs.prepare("maps", **args)
print(rs.resume("maps", limit=2)["remaining"])
print(rs.resume("maps")["complete"])
print(rs.detect("maps", plane=0, first=[-3,-4], shape=[10,11]))
print(rs.project("maps", template="maps", plane=0, template_plane=0, channel="reference"))
print(rs.replay("maps"))
~~~

~~~sh
echo '{}' | python -BI -m os_photonics.receiver_store inspect maps
echo '{"plane":0,"first":[-3,-4],"shape":[10,11]}' | python -BI -m os_photonics.receiver_store stream maps
~~~

All receiver_store commands take keyword arguments on stdin, including an empty object
for defaults. For project give template as a directory path. Use inspect
to recover the complete job and solve summary. The installed reader needs
only the standard library for inspect, stream, detect and project.
Plane numbers start at zero. Each [remote window](yee3d.md) has an axis,
integer index, absolute first pair and shape along cyclic transverse axes.
One solve covers all planes per nonempty batch. Both the solver working
set and a tile must fit RAM. Stream yields **whole** intersecting tiles.
Check the final complete line and exit code. Only accessed tiles are
verified. Detect and project clip to the requested sample rectangle.

The one-sided spectral integral uses 2 Re(Eu Hv* − Ev Hu*) times cell
area, signed toward the positive axis, in J/Hz. Scattered fields subtract
the vacuum reference from the signal. The cross terms are interference.
Overlapping windows count shared samples independently. Project uses
the reciprocal overlap of yee_remote.receive with the selected recorded
template, reading two tiles at a time even with different layouts.
Match coordinate origin, source timing and phase conventions yourself.
Pitch, wavelength, axis, index and overlap coverage are checked. Nearly
zero signed template flux makes normalization ill-conditioned. These
finite-window overlaps need not partition energy. Check both solve statuses,
material range, receiver extent, quadrature and grid error separately.

Use a single writer, trusted records and a filesystem supporting hard links.
Each file contains a SHA-256 line and JSON. A process interruption can leave
uncommitted .writing- files. Resume ignores them and checks every committed
tile against the job and position. Keep the original installation for resume.
It requires matching study.engine metadata and exact repeatability of the
material summary. Replay compares all tiles under the current installation.
max_bytes covers committed file content including digests, excluding abandoned
files and filesystem overhead. On budget failure resume with a larger budget.
Retain inputs until prepare succeeds. No protection against malicious changes,
storage failure or power loss is assumed. See tests/receiver_store.py.

安装后可将一个频率的真空参考场和含器件总场分块保存。工作流示例用临时目录，
按最后一次引用释放，永久保存另用新目录。每批有新块时重解一次材料，保留求解工作区和单块内存。
平面从零编号，起点为横向循环轴上的绝对格号。流读返回相交的完整块，
须核对末行和退出码。探测时按所选范围裁切，正轴有向谱能量以 J/Hz 计，
分列总场、参考、散射与干涉。重复窗口各自计数。可跨不同分块的档案做复端口投影，
两块同时驻留，调用方核对原点、时间和相位，近零净通量归一病态，不能按通道直接相加。
检查两端状态与适用域，读完不表示收敛。任一命令用标准输入传参数对象。
只读与投影可用最小安装，完整复算另需计算依赖。

只用可信单写目录和支持硬链接的文件系统。准备完成后可跨进程续算，
保留原安装环境，重算材料摘要须逐值相同。中断遗留的临时文件不计入预算，
预算只计已提交文件内容，超限可提高后续算。选读只检验涉及的块，
续算会检查全部已存块，完整复算另核所有场值。摘要不能认证来源，断电或介质失效另需备份。

## Pulsed film to a native splitter / 热态膜系接原生分光

~~~sh
python -BI -m os_photonics.workflow --example instrument | python -BI -m os_photonics.workflow
~~~

Use NumPy, SciPy, Node and OS Optics (tested at b5dcfee35b8551d1bc087110bab065b6b0ce49fe).
The synthetic 600 nm study uses film_array.design to fit the witness,
then tests the part independently. Only the left patch feeds the relay.
At 6 and 8 µs the raw transmitted s,p amplitudes in √W map to local x,y
of a single source pixel at unit efficiency and zero added phase. The
native laser supplies pose only. This ideal mapping omits imaging losses
and feedback into the film. The complex analyzer readings include a
reference drift and must stay separate from the physical source.
The native oblique PBS splits the incident field of a 300 nm patch.
The first window shadows the second. Compare screen branch powers with
the much smaller collected power. No heat is inferred from missed light.
Qualification reports the film study at a local fitted point only.
Check violations, fits and both field statuses. See tests/workflow_instrument.py.

合成 600 nm 例由见证片拟合后独立检验成品。取 6 和 8 微秒左区原始透射
s,p 复振幅，理想无损零附加相位映射到光源单像元局部 x,y，原生光源只给位姿。
检偏参考漂移不带入传播，未模拟中继成像损耗或膜系受回光影响。
倾斜 PBS 的小片分支功率与下游截获功率分开，前窗遮挡后窗，遗漏光不算发热。
qualification 仅为膜系局部拟合点判定，另查工艺违反、拟合状态及两次传播状态。

To exercise an abrupt process exit before publishing tile three, run
`python -BI tests/receiver_interrupt.py /path/to/minimal/bin/python`
using a full installation as the driver. The optional argument tests
the read-only CLI with a separate installation on the same machine.
第三块提交前退出子进程，保留前两块并续算其余十八块。参数可给同机最小安装，
检查跨环境只读命令与完整环境的通量和复投影。

## Spectral current checkpoints / 跨谱材料解与离线增窗

With NumPy and SciPy installed, use fresh directories. The last command
can run separately on a minimal installation with a copy of the closed map.

~~~sh
python -BI -m os_photonics.current_store --example | python -BI -m os_photonics.current_store write bank
echo '{"line":0,"destination":"later","planes":[{"axis":"x","index":-20,"first":[0,31],"shape":[3,5]}],"tile_shape":[2,3],"limit":1}' | python -BI -m os_photonics.current_store receive bank
echo '{}' | python -BI -m os_photonics.receiver_store resume later
echo '{"steps":[{"id":"a","call":"receiver_store.detect","receiver":"saved","arguments":{"plane":0}}]}' | python -BI -m os_photonics.workflow --receivers '{"saved":"later"}'
~~~

Use current_store.prepare then resume(limit=...) instead of write for
interrupted spectra. The remote object is the input of yee_remote.prepare
without wavelength_nm. One batch shares material discretization and the
drive histories. Each wavelength still needs its own dispersive operator
and solve. Files use the receiver checksum and publication rules above.
The job holds shared inputs and runtime. Each zero-based .line stores the
job digest, line index, summary and state. Complete counts all requested
records, including the example's out-of-band 450 nm with null state.
Check status per line. Unresolved iterates remain unresolved when propagated.

current_store.read("bank", line=0) needs only standard Python. Each edge
key lists three half-pitch coordinates relative to cell zero's centre
and a Cartesian axis numbered from zero. Pair arrays store real then
imaginary parts. On impressed keys direct is i Ĵ/(ε₀ Ω), with the half-step
Fourier integral of the drive and Ω = 2 sin(ω Δt/2)/Δt. On material edges
induced stores the corresponding polarization divided by ε₀ and field
the sampled electric spectrum, all in V s/m. Keep overlapping sources
separate. t is Ω Δx/c and center is cos(ω Δt/2). The exp(−iωt) phase
reference remains the pulse start.

current_store.restore("bank", line=0) returns summary and window reader.
It regenerates the vacuum propagator with NumPy, checking the relevant
solver files. Keep the original runtime for exact comparisons. The receive
command copies one line and its inputs into a standalone receiver-store/2
job. Its resume skips material solves. Replay deliberately solves anew.
Use workflow.bound({"saved":"later"}, **job) to bind existing maps for
detect and project. Aliases occupy the same namespace as steps. External
maps remain read-only, outside spool_bytes. Only accessed tiles are checked.
Caller-selected paths stay separate from the workflow JSON.

用新目录保存共同源和材料，按频点独立提交。prepare 后可分批 resume，未完成频点从头算，
不保存迭代基。单批复用材料离散，不跨频复用色散矩阵。complete 含带外记录，逐频核对状态。
read 用最小安装即可读取边坐标和复数对，外加与感应源重合时仍分存。restore 用 NumPy
重建真空传播核，要求相关源码相同。仅适用于原开放真空背景和原有 256 格位移范围。
receive 将单频解和输入复制到独立接收目录，后续分块续算无需重解材料，完整 replay 会重算。
单频状态、格林核和目标块仍需内存。工作流通过外部别名读取既有接收面，目录只读且不计入暂存预算。
沿用单写、可信目录、硬链接与已提交字节预算规则。跨环境浮点结果需另核。
见 tests/current_store.py，可额外传入最小安装的 Python 路径。

### Layered spectra and time gates / 分层多激励存档和跨频曝光

Use fresh trusted directories on a hard-link filesystem. Install NumPy for
the solve and projection. With the installed package, set one BLAS thread
per worker. Save the source revision and numerical libraries separately.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -m os_photonics.stack_store --example | python -BI -m os_photonics.stack_store prepare basis
echo '{"workers":2}' | python -BI -m os_photonics.stack_store resume basis
```

```python
from os_photonics import stack_store as s
if __name__ == "__main__":
    m = dict(x=dict(x=[1,0], y=[0,0]), q=dict(x=[1,0], y=[0,1]))
    s.register("basis", destination="map", mixtures=[m,m,m],
               planes=[dict(index=-2, first=[0,0], shape=[4,3])], tile_shape=[3,2])
    print(s.render("basis", destination="map", workers=2))
    print(s.summary("map", line=1)["energy"])
    print(s.project("map", line=1, plane=0, mixture="q", ports={"x":"signal"}))
    print(s.expose("map", plane=0, mixture="q", weights_Hz=[1e13,2e13,0],
                   gates_s=[[1e-15,7e-15]]))
    print(s.replay("basis", destination="map"))
```

Each CLI action takes the first directory as an argument and the remaining
keywords on stdin as JSON. In Python write combines prepare and resume.
Line indices follow wavelengths_nm. Each line solves all drives together.
Optional layers_by_line replaces case.layers at every frequency with the
same cell counts and caller-supplied dielectric data. See [passive
supports](yee3d.md) for restrictions. The pulse histories share one time
origin. Check linearity, material validity and spectral sampling separately.

Separate workers own disjoint lines. Supply lines=[0,2] to resume or render
those indices. No locks or duplicate-writer recovery. Committed files are
immutable. A missing bank line requires a fresh solve. A missing map tile
requires rebuilding that line's radiation kernel but no material solve.
Each file starts with the ASCII SHA-256 of the remaining JSON after the
newline. Use trusted inputs. The digest detects damage, without authenticating
the archive. Preserve job and all *.line and *.tile files. Summary checks
one line header only. Exhaust stream to check selected fields. Skipped
lines and other planes remain unchecked. Registration binds each map
to its bank job and each rendered line to one checkpoint. The map alone
suffices for readout. Keep both directories for fresh replay.

For independent reading copy os_photonics/stack_reader.py alone.
Run `echo '{"line":0}' | python -BIS stack_reader.py summary map`.
Use read on basis to recover the drives, currents and fields, or stream
on map with lines and plane to emit JSONL and a final complete marker.
The expose action uses standard Python. For positive-frequency Fourier
integrals in V s/m and A s/m multiply each by its supplied bin width
in Hz, synthesize with exp(−i2πft) and integrate twice the real part of
E × H* along +z over the window. Rectangular gates use the exact difference
frequency sinc including the midpoint phase. The sum-frequency term is
excluded. Negative flux is retained. The result is a finite coherent comb
in J, with diagonal and beat contributions. It is neither an infinite pulse
integral nor a heat estimate. Zero widths exclude lines explicitly.
Any weighted unsupported line returns uncovered. Budget one block per
active line, quadratic pair storage and work per pixel. Large absolute
times can lose phase precision. No interpolation or tail bound is implied.

Projection uses one common incremental QR on tangential E and impedance
scaled (Hy,−Hx) for every named template and both fields. This preserves
their joint inner products before applying yee_stack.project rank and
signed flux tests. Memory includes one tile and a quadratic factor in
the number of columns. All templates come from named mixtures in that map.
Rank near a threshold and near-zero cross terms can depend on rounding.
Run tests/stack_store.py with a minimal Python executable as argument.
Append --strict for the original near-zero cross-term comparison (#1990).

Resume and render require identical installed solver file digests. Finish
each partial map line under its recorded engine. Replay allows a changed
environment, compares JSON values exactly after excluding runtime metadata
and the runtime-dependent bank digest, and reports changed tiles and
environment agreement separately. CLI replay exits 1 on a value mismatch.
The engine record omits CPU features, BLAS build and thread settings.
Record those alongside the archive. Even identical metadata gives no
guarantee of bitwise equality or of physical convergence.

按频点分配进程，同频共享多激励矩阵。每条线独占写入，支持硬链接的可信目录。
换窗和重配复权重可复用材料解。按谱给 layers_by_line 时保持厚度格数与时间原点。
摘要只核对单频登记，独立读取需完整消费所选窗。每个正频复谱乘相应 Hz 宽度，
按负时间相位相干叠加，解析积分矩形门内两倍实部的 +z 通量，单位 J。
分列对角和拍频，不含和频、带外尾部或热量。非零权重未覆盖则明确返回缺口。
分块共用 QR 后按有符号通量联合投影，近零交叉项原判据见 #1990。
续算需相同源码，部分窗同频须用原运行环境。复算单独报告环境差异和逐值差异。
请另存版本、硬件、数学库及线程信息。示例为合成输入，未证明网格收敛。

### Folded imaging and registered logs / 折叠成像与登记读数

```sh
python -BI -m os_photonics.workflow --example relay | python -BI -m os_photonics.workflow
```

Install NumPy, SciPy and OS Optics. workflow.example("relay") produces
a synthetic acquisition plan, UTF-8 CSV text, a native ProjectSnapshot
and a clocked two-lot problem. The example binds the rows of
film_readings.ingest to film_lots.solve by plan index. Changing the plan
requires updating the record links. Keep real logs local and supply
their source, permission and distinct acquisition identifiers.
The blind readings check a different exposure from the training sample.
Only standards and hot training constrain the joint region. Candidate
reference scores use the supplied hypothesis weights. See
[lot conditions](film_feedback.md) for the conditional interpolation model.

The [native relay](space_guide.md) uses a prescribed folded route
at 600 nm through two spherical singlets and two plane mirrors.
Normalized Gaussian and odd launch modes on a 64 by 64 periodic grid
couple to two collected modes and a prescribed passive splitter.
The first four channels feed two patch faces. The last pair feeds a
terminal receiver. Delay is about 10.17 ps, here much shorter than the
thermal step. The right-endpoint 4–7 microsecond gate includes parts
of two bins. Inspect lots.status, midpoint_failures, tables, bands,
followup and relay.column_paths. Neither conditional inclusion nor
a small residual qualifies a physical instrument. See tests/workflow_relay.py
for direct integration and tests/space_relay.py for a different grid and
sub-delay steps.

合成 CSV 按预先登记的角色和行号联到热膜批次。替换计划须同步更新引用，
真实数据应在本地注明来源、许可和独立采集编号。批次 A 同时改变折射率和
厚度，B 改变厚度。标准和热见证约束联合域，成品另验。两片厚透镜和双镜
折叠光路按给定模式和无源分光回送，计入轴向延迟。此例热步长大于光程时延。
请分查插值中点、盲测、门电荷和补测得分。未验证实际标定或量产分布。

Bind a read-only stack map with workflow.bound using the same receiver
aliases as for vacuum fields. Keep paths outside the study. Supported
calls are stack_store.summary, stack_store.expose and stack_store.project.
The first two require only standard Python. Example with the map above

```sh
echo '{"steps":[{"id":"gate","call":"stack_store.expose","receiver":"camera","arguments":{"plane":0,"mixture":"q","weights_Hz":[1e13,2e13,0],"gates_s":[[1e-15,7e-15]]}}]}' |
  python -BI -m os_photonics.workflow --receivers '{"camera":"map"}'
```

只读分层谱窗由调用方绑定别名，工作流数据不指定文件路径。最小环境可读摘要和曝光，
联合端口投影另需 NumPy。见 tests/stack_migrate.py。

## Layered camera and thermal network / 分层多窗与热网

After installation use NumPy and OS Physics for the full synthetic study.
Choose a new private directory on a filesystem supporting hard links.

~~~sh
python -BI -m os_photonics.stack_experiment --example > camera.json
python -BI -m os_photonics.stack_experiment trial < camera.json
echo '{"destination":"trial/camera","lines":[0],"blocks":[1,3]}' |
  python -BI -m os_photonics.stack_store replay trial/bank
~~~

In Python call stack_experiment.run("trial", **stack_experiment.example()).
The writer retains request.json, bank and camera. Save stdout separately.
For a changed detector use workflow.bound({"camera":"trial/camera"},
**request["analysis"]) or the workflow CLI with --receivers. Only the last
network step needs Physics. The first two steps also run separately with
standard Python via stack_reader.py detect or heat and the camera directory
plus the corresponding arguments object on stdin. Check step status and
unmapped power. Interrupted archives use the stack_store resume and render
operations above. Keep original inputs, calibration, revision and private data local.

安装后用新目录运行，保存标准输出。按需更换电子参数后用只读别名复用 camera，
独立读出仅用标准库，末步热网才需要 Physics。中断后可按前节分步接续。
合成双频输入在两个基底面取同尺寸窗口，第二窗错开一个横向格。
以共同脉冲起点为零，参考场只含相同分层环境中的直接激励。额外光程按频率给出，
已算传播段不可重复计入。输入和各步结果要另查缺谱、漏映功率和数值残差。

* stack_store.detect takes contacts with paths aligned at each image's first
  cell and identical x,y orientation. Use an ideal unit-magnification relay.
  Add both tangential E and H coherently within each contact, multiplying each
  by its complex amplitude times exp(+2πi opl_nm/λ) per line for exp(−iωt).
  Use the same medium and propagation sense within a contact. Specify all
  gains including losses. There is no check of optical realizability, no
  automatic phase recovery or diffraction along the extra path.
  Multiply signed +z flux by direction (±1) and a flat A_W. Solve
  τ dI/dt + I = R P + dark_A. Each difference frequency Δf has factor
  1/(1−2πi Δf τ). Omit initial for periodic/quasiperiodic steady response
  or specify total initial.A at initial.time_s for positive tau_s. Gates
  share one history. Report raw signed energy, DC, beats, dark, transient,
  total charge and a weighted sum across contacts. This linear flux proxy
  may be negative. Check collection and sampling before interpreting charge.
* stack_store.external accepts the project arguments with ports mapping
  names to explicit E_V_s_m and H_A_s_m arrays [2,nx,ny,2] in x,y and
  real,imaginary order. Require source, index, wavelength_nm, basis ["x","y"],
  phase "exp(-iwt)", additive phase_rad, lower_nm (xy corner) and two
  pitch_nm values. Cell [0,0] starts at (0,0) on the archive lattice for
  this edge convention. Templates must span the window. The joint QR
  uses exact rectangle intersections of piecewise constants and the same
  signed metric as project. Only the common window contributes. Budget for
  all templates, one field tile and common subdivision strips. This preserves
  discontinuities but cannot infer subcell variation or edge currents.
* stack_store.heat integrates full-pulse J/Hz times weights_Hz and repetition_Hz
  for independent pulses. Assign each voxel aggregate, finite layer.j,
  depth.j and remaining tail to fractions of thermal nodes in the given
  frame. Missing fractions stay unmapped. Check the per-band source balance
  separately. Treat node order, positions in metres, links in W/K and
  fixed temperatures in K as caller-supplied registration. Depth edges
  count pitches into the substrate. Do not add the transmitted interface
  flux a second time. No lateral heat density, optical feedback, short-gate
  thermalization, or inference of contact resistance is implied.
* replay accepts optional zero-based blocks in plane then first-axis then
  second-axis order, identical selection for all requested computed lines.
  It still solves the entire selected line. Unselected tiles are unchecked.
  Compare scope, matches, changed_tiles and diagnostics for the first differing
  path and per-channel maxima in stored units, or a missing/damaged tile.
  Broken line records stop the audit. No automatic repair or tolerance.
  Solver and map runtime differences include peer versions, compiler, ABI,
  libc and thread settings. Native build flags and hardware equivalence
  require independent checks.

每个触点内先对齐首格同向 x,y 再相干叠加 E,H，采用同介质同向理想等倍中继。
逐频复增益与额外光程由用户给定，未求额外路径衍射或检验被动性。带符号通量乘
方向和恒定响应度。一阶电路可给定初始总电流或用稳态，多门共用同一历程，
触点间按电荷加权，允许负值。外部模板以格边为准，窗口须完全覆盖，按实际交叠
面积做共同投影，未推断格内变化。热源按整脉冲独立重复，体素总计、逐层、
深度各段与尾部独立分配，遗漏单列。坐标、节点和热导需自行配准，未解横向热源或
温变光学回馈。复算选块按面、第一轴、第二轴从零编号，未选块未经核查，
分列环境变化、缺块和逐分量差。见 tests/stack_experiment.py 的独立时间卷积、
10 nm 公共细格、串联热阻与损坏块测试。

### Reflective terminal maps / 有限引线跨谱回扰

~~~sh
python -BI -m os_photonics.stack_experiment --loaded |
  python -BI -m os_photonics.stack_experiment terminated
~~~

Use stack_experiment.loaded_example() or replace mixtures in
stack_store.register with networks, one per line. Give wavelength_nm,
names in the archived excitation order and the arguments of
[yee_feedback.terminate](yee3d.md) except bank. This creates stack-map/2.
The reader also accepts original mixture maps (/1). Keep old installations
for resuming old data. The read-only workflow can also call stack_store.detect,
external and heat. Use a new map to change a terminal on the same material
bank. Replay recomputes the feedback. Check the status of every line before
using matched and loaded mixtures. The terminal reference is each normalized
current pattern at its device plane. Empty-scatterer reference fields use
the same reweighted currents, without solving a second network.

To read transmitted amplitudes, supply analyzer instead of paths on a
direction +1 contact. Each line uses v†b for the complex analyzer v
(norm ≤1) and power-normalized output b. Register a common output mode,
basis and clock across the lines, including any path phase in v. Gate the
absolute square of their weighted sum. The example reports this diagnostic
with weight zero, independently of image differencing. Heat for loaded
includes lead.j losses in both directions. Distinguish net source work at
the optical device from terminal_source_W including returns, transmitted_W,
and terminal_unaccounted_W. The last quantity has no assumed heat location.
Test with tests/stack_loaded.py. It changes the load without solving the
material equations again, checks a repeated-return series and independently
integrates the transmitted charge.

以 networks 逐频指定端子次序、波长及反射与透射矩阵，改负载时新建映射，
可复用原材料档。新格式 stack-map/2 同存匹配与带载混合，仍可读旧版。
空散射体参考场沿用重配电流。透射探测由同参考面、同相位时钟的复检偏向量
共轭投影，逐频功率归一后相干接收。示例透射独立列出，未加入图像差分。
引线正反损耗合并为逐线热源，另列端子净源功、透射和未分配功率，
未分配量没有假设热化。该例为合成端子与给定耦合，未测量实际模场。

### Two-zone campaign / 双区补测至多谱整机

~~~sh
python -BI -m os_photonics.workflow --example campaign > campaign.json
python -BI -m os_photonics.workflow < campaign.json
~~~

With OS Optics installed, workflow.example("campaign") builds a synthetic
study using public project contracts. The first operation enumerates rear
paths through two faces with at most two reflections. Inspect paths.front
and paths.truncated for omissions. The second compiles group delays and
complex transmission at 600 and 603 nm. The third replays two planned
CSV acquisitions on a spatially varying hot coating and retains the
independent part check. Inspect study.history for recommendations, actual
choices and costs. The system target does not enter the fit.

The two zones now emit distinct phase-locked carriers through separate
ideal relays onto one mode. Use the supplied fixed optical phases, relative
analyzers, dark current and calibrated A/W. Keep the acquisition clock
in seconds separate from the repeated 0.4–1 ps gate. Inspect
study.report.bands.assembled.charge_C, tables.assembled.comb_nodes and
midpoint_delta_A. The model uses the supplied 3 µA allowance on the
assembled prediction. Six midpoint tests sample the interpolation error
without bounding the entire volume. The outer surfaces, coherent feedback
and hot states are synthetic. No source phase recovery, lateral diffraction
in the one-pixel mode, electronic filtering, or beat heating is included.
See tests/workflow_campaign.py for a direct hot solve at an interior point
and a separate plate formula with 100000 temporal samples.

用原生工程合同构造合成色散平板，枚举至二次反射。前向出口之外还要看
反向和截断支路。按实际选择回放两次合成补测，历史推荐、支出与独立
成品留出分列。空间两区分别发出 600 和 603 nm 锁相光，经理想中继在
同一模式接收，给定相对相位与复检偏。采集秒钟和 0.4–1 ps 快门分开。
整机门限不参与训练。检查上述电荷范围、节点拍频与六个单纯形中点误差，
3 µA 是给定允许值，未证明全域界。单像元未解析横向衍射、电子滤波和拍频发热。

## Balanced comb / 共钟多谱差分

```sh
python -BI -m os_photonics.workflow --example balanced > balanced.json
python -BI -m os_photonics.workflow < balanced.json
```

With OS Optics, NumPy and SciPy, this synthetic two-zone run uses the campaign
center, two transmitted plate paths per wavelength and three overlapping,
unordered gates. The first 0.4–1 ps difference is 0.589664 fC before and
0.708196 fC after calibration. Keep the returned path cutoff with the result.
See tests/comb_meter.py for independent time integration.

Use comb_meter.detect on converged space_feedback history with its own bench.
Pass feedback_status when linking a solver. Each independent contact projects
collect modes with the conjugate analyzer and scales each carrier by
sqrt(A_W) exp(i phase_rad) on its declared plane before square-law detection.
The caller supplies mutually consistent taps, planes, splitting losses and a
common exp(−iωt) phase origin. Contact weights combine electrical currents.
A first-order circuit starts at initial_A at zero and follows intensity plus
dark_A through gaps. Zero tau_s bypasses the circuit. Delayed linear envelopes
start at the first sample upon arrival. Each pair contributes a quadratic
times a beat, integrated against the exponential response on every interval.
final_A is the left limit at the latest gate end.

Optional comb_meter.calibrate predicts indicated charge from a shared affine
meter fitted to training currents by generalized least squares. Supply a
positive definite reading covariance in training order and exact input currents.
Held residuals are reading minus prediction. The cross-gate covariance includes
only gain and bias fit uncertainty. No clock jitter, detector saturation,
intra-carrier dispersion or thermal beat response is modeled.

安装 NumPy、SciPy 和 OS Optics 后用上述命令保存、复算合成双区中心点。
传入收敛的热态轨迹及配套光路，按同一时钟和相位原点，在各自登记面以
检偏矢量共轭投影，叠加逐频响应度平方根和相位后平方。分光损失由调用者给定。
首样本从各支路到达起保持至首节点，此后线性插值。每路初始电流从零时刻
开始，暗流和拍频共同驱动一阶电路，零时间常数直通。间隙不复位，重叠门
分别积分再加权差分。首窗标定前后约 0.589664、0.708196 fC，保留截断路径。
可用已知输入电流和训练读数正定协方差联合拟合共用增益和偏置，留出只算
读数减预测。跨窗协方差仅含拟合误差。未计时钟抖动、饱和、单载波内色散和拍频热。

## Stream external modes / 异格模板流读与工程复算

```sh
python -BI -m os_photonics.stack_experiment --loaded > request.json
python -BI -m os_photonics.stack_experiment run < request.json
python -BI -m os_photonics.stack_experiment --replay run
```

For a trusted external template, append a step like this to analysis.steps
before creating the directory. Replace the digest with the full file SHA-256.
Supply `--templates '{"probe":"field.bin"}'` to both run and replay.
To reanalyze existing maps use workflow --receivers with both aliases,
camera for the directory and probe for the file.

```json
{"id":"projection","call":"stack_templates.project","receiver":"camera",
 "templates":{"u":"probe"},"arguments":{"line":0,"plane":0,"mixture":"loaded",
 "strip_cells":512,"ports":{"u":{"source":"synthetic","index":14,"basis":["x","y"],
 "phase":"exp(-iwt)","phase_rad":0,"wavelength_nm":550,"shape":[1024,1024],
 "lower_nm":[-1,-2],"pitch_nm":[30,40],"sha256":"REPLACE"}}}}
```

Each file is headerless little-endian complex128 in C order [nx,ny,2,2],
one cell containing Ex,Ey (V s/m), Hx,Hy (A s/m). The lower corner and
positive steps are x,y in nm. Each coplanar grid must cover the receiver.
Fields are constant on cells. Keep files immutable during use. Each run
hashes all bytes in 1 MiB chunks then seeks into intersecting rows and
integrates common strips by area-weighted joint QR. Memory includes a
receiver tile, strip_cells common subcells per port and the QR factor.
Rereads cost I/O. No solver memory reduction within one frequency.
See tests/stack_templates.py for a complete writer and comparison.

New experiments save an analysis record bound to request.json. Replay checks
the request, recomputes every line and tile, then compares the workflow on the
verified saved fields. Environment equality is separate. Bitwise data equality
does not validate the physics. Older runs without analysis still support
stack_store replay and workflow --receivers.

运行及复算时均在命令行用 --templates 登记只读文件别名，工程只写摘要和
参数。外模为小端 complex128 裸文件，按 x、y、场、分量排列，每格依次为
Ex、Ey（V s/m）、Hx、Hy（A s/m）。同面矩形网格给出左下边界和正步长
（nm），必须覆盖接收窗。读取期间保持文件不变。逐文件分块校验全部字节，
相交行按共同细分带和面积权重联合 QR，内存含接收块、各端口窄带和 QR 因子。
会重复读盘，单频求解仍需内存。新工程核对原请求、逐频重算和逐块比较后再
用已核场重放分析，环境变化另列。旧工程可继续用 stack_store replay 和
workflow --receivers。数值相同不证明物理正确。

## Shared drift / 共用复漂移

```sh
python -BI -m os_photonics.workflow --example drift > drift.json
python -BI -m os_photonics.workflow < drift.json
```

The two-zone campaign now also has this variant. It discovers plate paths
from geometry with two reflections and seven hits allowed, retaining terminal
reports in channels. The second carrier shares the slow complex reference
of the acquisition instruments. Its value at 180 s is frozen for the entire
picosecond pulse. Optional models.D.comb.electronics specifies tau_s and
initial_A for both projected standards (constant from zero) and hot signals.
All gates refer to the same origin. Filtered currents enter the joint lot and
drift fit. See comb_nodes[].unfiltered for the ideal pair breakdown.
The 0.4–1 and 0.8–1 ps predicted charges are conditionally 0.58354–0.58768
and 0.22813–0.22977 fC. The independent convolution in tests/workflow_drift.py
checks a grid vertex before the data exclude any candidates. That vertex
can lie outside the inferred interval. This is synthetic and assumes the
specified interpolation errors. Midpoint agreement cannot certify them.

以上命令用真实 OS Optics 接口构造合成双区工程。按几何寻路，最多七次命中、
两次反射，终止分支记录在 channels。第二载频复标定和补测仪器共用慢时钟，
180 秒处的值在皮秒脉冲内固定。可选 models.D.comb.electronics 给出一阶
时间常数 tau_s 和零时刻电流 initial_A，同样作用于从零时刻开启的已投影
标准和热膜信号。各窗从同一原点算起，联合工艺反演使用滤后电流。理想
频对分账见 comb_nodes[].unfiltered。0.4–1、0.8–1 ps 两窗条件预测分别约
0.58354–0.58768 和 0.22813–0.22977 fC。独立卷积核对筛选前网格顶点，
顶点可以在筛选后区间外。仍依赖给定误差，中点检查不能证明全域。

### Common-clock contacts / 共钟多触点联合工艺域

    python -BI -m os_photonics.workflow --example contacts | python -BI -m os_photonics.workflow

Requires OS Optics, NumPy and SciPy. The synthetic example uses two independent
RC channels on complementary polarization outputs of the same 600/603 nm
plate. Register a model with comb.contacts keyed by contact ID. Each value
has dark_A and a single-channel comb including electronics and optional
shared complex transfers. In the record give detector.plane and matching
detector.contacts with analyzers (one complex vector per line) and signed
electrical weight. Project by the conjugate transpose before detection.
The stacked optical projections must be contractive at every line.
All contacts share the optical time origin, gate_s, slow clock_s and the
downstream affine meter. Each gate integrates from the same initial state
at zero, including preceding illumination. Use separate records to inspect
different signed sums. Per-contact node charges precede downstream drift.
Use separate single-channel models for projected optical anchors.

film_lots.solve and the campaign report give joint.system and joint.blind
separately, with zero-based indices of surviving cells intersecting **all**
specified intervals for that role at one parameter point. Independent
error_A pads apply per row. The blind constraints never update predictions
or choices. Inside requires containment of every marginal, outside means
no simultaneous solution, overlap means at least one compatible point.
These are floating LP checks on a piecewise affine model. A midpoint
failure still invalidates the assumed approximation.

两个互补检偏输出分别叠加多谱复场、平方检波和滤波，按有符号电权重求和，
再套共用电表漂移。各窗从同一零时刻积分，不能把前一窗末态当下一窗初态。
每个触点可共用复标定轴，误差余量按记录独立。联合判定保留工艺、复标定和
电表的关联，单项均有重叠也可能联合无解。设计与盲测分开，盲测不参加补测选择。
中点通过仍不能证明全域精度。例中双窗差分约 0.06223–0.06640 和
0.02103–0.02261 fC，均为合成条件区间。

See tests/film_contacts.py for archive.write with utility workflow, complete
replay and tolerances on individual observables. Each compared numeric rule
now reports current minus previous in original units even on a match.
A missing path on rerun is a structural mismatch. Project packages naming
os-optics, os-optics-lc or os-physics trigger peer_sources fingerprints
of installed package Python and selected data files listed by the wheel
(.py, .json, .toml, .js, .txt, .csv). Null means unavailable. Keep builds
and revision IDs separately. A changed fingerprint does not identify the
cause of a numerical change.

工程清单在指定依赖包时记录安装源码和部分数据摘要，缺失记空。旧清单沿用旧检查。
按路径指定容差可分列跨引擎中间量和最终读数的有符号变化，仍核对其余结果。
同机复算不能替代异机验证或实测。示例测试中重复的 a 仅为提交号占位。

### Spectral reuse of external modes / 异格外模跨频复用

In a bound workflow replace stack_templates.project with
stack_templates.spectrum. Use the same binary metadata and aliases, one
per sample. Replace line with lines (ordered distinct indices) and add
modes such as {"x":["a550","a650"],"y":["b500","b620"]}. For every
line, register each sample with its phase_rad then interpolate complex
tangential E and H linearly in optical frequency on the local common
spatial subdivision. The solver never extrapolates. Exact samples are
used alone. The caller supplies consistent mode identity, normalization,
phase and plane across the band. An unregistered phase flip can cancel
a port. Inspect rank and signed metric status separately at every line.

Optional holdouts such as [{"line":1,"samples":{"x":"testX","y":"testY"}}]
supply separate direct templates at the exact frequency for all modes.
The signed projected_delta_J_Hz is prediction minus direct projection on
the same camera, only if both solve. Separate IDs are enforced. Independent
acquisition, permission and physical registration remain caller checks.
Every file is opened and hashed once per call, including unused frequencies.
Budget one open descriptor per sample. Each held line rereads camera tiles.

在已绑定的工程中按模名列出不同频率的文件别名，在交叠子格上先配相再按光频率
线性组合复电磁场。各模可用不同谱点和网格，禁止外推。固定模身份、归一和
相位参考由调用方提供。逐频检查秩、通量度量与带符号能量。独立留出必须另给
同频的全部模式，不进入插值。预测减直接投影的差不代表带内误差界。
运行 tests/stack_spectral.py 核对合成双频与独立 10 nm 网格及整项复算。

### Coupled checks / 跨引擎联算

    export OPENBLAS_NUM_THREADS=1
    for item in fiber assembly ghost_error; do
        python -BI -m os_photonics.workflow --example "$item" | python -BI -m os_photonics.workflow
    done

* fiber joins the station-defined open bend to port_receiver. Three
  1 W lines drive the fifth channel. At 130 THz the requested group
  is unavailable. Preserve the uncovered 1 W. See hybrid_facet.md.
* assembly returns the transient two-line driven and cooling history
  with OS Physics. Inspect each interval's mapping, including unmapped
  heat, vacuum flux and balance. See yee3d.md for motion and refinement.
* ghost_error compares a direct native OS Optics route with a second
  model retaining up to two reflections. Recompute thermal feedback
  for each bench. Both share process, calibration and downstream drift.
  Give film_lots.solve optional contrasts mapping a name to system record
  IDs and signed weights. All terms in each comparison must share one
  receiver and slow clock. Multiply each raw average by its own gate
  duration in seconds before weighting. Optimize the sum over each
  common cell. nominal_C omits output allowances, charge_C includes
  independent worst-case error_A for each row. Neither is an all-orders
  error bound. Inspect midpoint_failures and branch budgets independently.

三个示例均为合成。光纤示例接收第五通道，缺频单列功率。
热学示例给出温变和冷却期间各段入网、未分配、真空通量和余额。
鬼像示例用同一工艺与标定坐标重算两套光路的热反馈，再求逐窗电荷差。
同一组 contrasts 仅可用同一电表同一慢时钟的设计读数，按各自窗宽和
权重带符号求和。首窗差分之差约 11.779–11.828 aC，加入各自独立余量后
约 8.179–15.428 aC。该范围只比较指定两种截断，不包括更高阶或实测误差。
见 tests/workflow_engines.py。

### Asynchronous charge integration / 异步门联合反演

Run the synthetic native plate with an installed OS Optics and SciPy.

```sh
python -BI -m os_photonics.workflow --example timing | python -BI -m os_photonics.workflow
```

In film_lots.solve, a contact bank row may name a trigger and each
model arm may name a calibration in calibration.timing. Give a source
per entry. The local endpoints are detector.contacts[name].gate_s
(default row.gate_s) multiplied by both dimensionless rates, then shifted
by both delay_s values. Clock errors translate the integration gates only.
Light, circuit startup and flight times retain their original time origin.
All actual gates must fit the computed history. Each arm can also have an
optical responsivity scale, additive dark_shift_A and tau_shift_s. Vary
these quantities with terms such as ["timing","diode","scale",0.05]
on calibration.axes. Reuse a coordinate for correlated parameters across
records and lots. A jitter coordinate represents one bounded realization,
not a probability distribution. Distinct triggers can have independent axes.

The meter input in A is the signed charge sum divided by the **nominal**
row duration. Offset and inverse gain follow the slow record clock.
comb_nodes includes physical shutters and individual charges. final_A
is sampled at the latest closing time in the bank. Retain midpoint
failures and supply interpolation allowances separately. Growth in
simplex count is factorial. Blind intervals never constrain the fit.

共用触发器与各触点分别给出时钟倍率、秒偏移，门端点先乘两个倍率再加
两个偏移。可联合改变响应度倍率、暗电流和电路时间常数。每个坐标代表一项
有界误差，可跨批、跨窗共用，不能推断随机抖动概率。光场起点和电路起点
固定。触点各自积分，总电荷带符号相加后除以记录的标称门宽，慢时钟增益
和偏置另算。只用训练区间反演，盲测另判。单纯形中点差不保证连续域。
运行 tests/film_timing.py 核对解析阶跃、原生双频与盲测隔离。

### Gated nonorthogonal modes / 非正交外模曝光

In stack_templates.spectrum set min_overlap to a positive number up to
one for independent phase transport within each named training sequence.
The shortest wavelength keeps its supplied phase. At each subsequent
sample the code rotates the complex field to give positive real overlap
with its predecessor on the camera area, using the Euclidean metric on
(E, Z0 H). Inspect transport for corrections in radians and normalized
overlaps. Low overlap stops the calculation. This fixes a convention
for smooth interpolation. It cannot measure delay, identify modes
through a crossing or separate physical phase from basis phase.
Use disjoint keys. Held fields retain their own references.

Pass exposure={"weights_Hz":[1e13,2e13],"gates_s":[[0,8e-15]]}
for two lines in request order. At each line the jointly projected
field is reconstructed in its original nonorthogonal modes.
Integration uses the common spatial partition and exact rectangular
time kernels for exp(−iωt). For each arm signed_J is the sum of
single_J (one mode and frequency at a time), interference_J (different
modes at equal frequency) and beat_J (different frequencies).
by_mode_pair_J retains ordered E × H* contributions after time integration.
Individual entries can be negative. Missing rank returns unresolved.
This is projected signed +z energy, without a detector bandwidth or
a guarantee of completeness. Memory includes one strip of all active
templates and a square matrix of dimension modes times lines.

可选 min_overlap 按短波到长波逐模配相，用接收区 E 和真空阻抗乘 H
的正定内积。首点按输入相位，后续相邻重叠取正实。低于调用方阈值停止，
不能由此确定物理延迟或处理模态交换。留出样本不参与配相。
exposure 按请求行顺序给频宽和秒门，分别计算单通道项、同频异模干涉及
异频拍频，保留有符号的逐对焦耳量。秩不足时未决。运行 tests/stack_channels.py
核对异格、独立时间积分、低重叠拒绝和工程复算。

### Installed coupled instruments / 安装版仪器联算

With NumPy and SciPy installed, use the matching OS Optics for echo_meter
and OS Physics for hot_fiber. Run tests/workflow_coupled.py outside
the checkout to exercise the following synthetic requests.

```sh
for name in conical echo_meter hot_fiber
do
    python -BI -m os_photonics.workflow --example "$name" | python -BI -m os_photonics.workflow
done
```

* conical sends three [modal responses](rcwa.md) to one finite detector.
  Check camera.response_status even when all three gates produce a number.
  The zeroth-order selection changes the field before forming the flux.
* echo_meter evaluates zero and two [external returns](space_guide.md)
  with separate carrier delays and identical input film and meter schedules.
  Each launch return is consumed by the external loop. No returning field
  is also fed to the film. tails bounds the omitted field gain of that
  discrete loop only. It is neither a charge bound nor a geometry error.
* hot_fiber feeds a fifth guided input into [a thermally constrained
  two-section guide](hybrid_facet.md). Check convergence, thermal coverage,
  flattening errors and optical power independently. Keep the peer revision
  with the saved job.

合成算例分别用三束跨频锥形级次求有限窗能量、双频原生回路比较零次与
两次再注入的滤波电荷、第五导模接弯纤分材受约束热网。须另查谐波未决、
热源漏映射和轴向压平残差。再注入占用全部返回端口，不重复施回膜层。
尾项只界定离散回路省略的场增益。保存工程时另存依赖提交号。

### Trigger histograms / 触发抖动分布

Run the installed timing command above with `--example jitter`. Each gated contact record
may add jitter with source, offsets_s and probabilities. Use a dedicated trigger distinct
from arm calibrations. The positive masses sum to one. Each offset shifts all actual
shutters together after clock correction. Every sample must fit the history. At each
process and calibration node we integrate each contact and combine signed charges
before computing the mean, population sigma_C and support_C. Inspect comb_nodes.samples.
Only the mean enters the affine meter and interval comparison. Supply intervals on
averages. This computes marginal gate readings without joint shot statistics or a
confidence guarantee. Independent blind intervals stay out of training.

用 jitter 示例给异步触点增加同一次采集共享的触发偏移分布。每个记录给来源、
秒偏移和对应概率。先对各样本重算电路与带符号电荷，再按概率求均值、
总体标准差和取值范围。比较区间对应重复采集均值。各门分别求边缘分布，
未估计跨门协方差。合成晚窗的插值误差仍超标，见 tests/film_timing.py。

### Degenerate template frames / 简并外模配准

Supply subspaces such as [["x","y"],["z"]] alongside min_overlap in
stack_templates.spectrum. Partition all named training sequences exactly once.
Within each group provide at least two identical wavelength knots across modes
and distinct samples. The first frame determines scaling and phase. Each step
whitens both local Gram matrices in the same positive E,H metric and takes
the unitary polar factor of the new-to-old overlap. Map back preserving the
initial frame Gram matrix. Every principal cosine must meet min_overlap.
The resulting complex_weights (real, imaginary pairs) act on source fields
including their declared phases. Inspect subspaces.steps for transforms.
Interpolation follows transport. Rank loss or insufficient overlap stops the
operation. Holdouts enter only direct projection. Degeneracy membership is
caller supplied. This convention cannot recover physical delay or absolute gain.

对同组简并模指定共同波长节点，首点决定标度和相位。白化后用相邻重叠
的极分解自动处理模序交换和复混合，保留首点内积矩阵。任一主角余弦
低于 min_overlap 或局部秩亏即停止。复系数在各文件自带相位之后使用。
留出不参与跟踪。分组需调用方给出，不推断真实时延或绝对增益。
见 tests/stack_channels.py。

### Finite devices and dynamic paths / 有限器件与动态路径

Install NumPy, SciPy and OS Optics. These inputs are synthetic.

```sh
for name in edges dynamic regroup
do
    python -BI -m os_photonics.workflow --example "$name" | python -BI -m os_photonics.workflow
done
```

* edges shares one 120 nm period between infinite conical orders and finite
  cuts of 1, 2 and 4 periods. Compare scattered energy at two delays for
  600 and 611 nm. The largest cut uses FFT. Quadrature checks leave spatial
  refinement open. Periodic efficiencies and finite cross sections have different units.
* dynamic passes one native two-depth shadow to both a switched coupler
  and a junction heated by its own loss. Both use two causal filter taps.
  Compare gates and budgets over the same 1 ps, with fixed geometry.
* regroup follows the leading pair at each end from 194 to 130 THz.
  Inspect other_guided and uncovered_incident_power separately. Use fiber
  for the original full-set requirement.

edges 共用非等宽条纹，区分无限周期效率与有限截面，比较两道双色散射门。
四周期走 FFT，数值求积通过仍需空间加密。dynamic 由同一原生双深度遮挡
分别驱动外定切换和自热回路，检查相同时间窗及能量账。regroup 仅要求
各端首组，其他导模与缺频分列。完整模组需求仍可用 fiber。见 tests/workflow_physical.py。

### Paired charge decisions / 双门电荷判定

Use `--example joint_jitter` for a two-gate difference in [24,26] aC.
film_lots.joint_jitter takes a frozen report, two system or blind IDs from
one lot, dimensionless weights, inclusive limits_C and max_pairs per node.
For each original mesh node, solve two transportation problems over all
joint laws preserving the supplied marginal masses. Coupling witnesses
contain zero-based histogram indices and probability. Compare independent
draws and, for matching histograms, identical offsets. Check the mass
residuals. Budget or numerical failure leaves bounds unresolved. These are
physical pre-meter charges before interpolation and calibration uncertainty
is pooled. Every node is included, even if later ruled out by training.
No continuous posterior or device yield follows. See tests/film_joint_jitter.py.

在同批两条整机或盲测记录上按权重相加电荷，自定闭区间。固定各门的
边缘概率，逐节点求任意相关结构下达标概率的最小和最大值，给出联合
概率表的非零项和边缘残差。独立抽样与完全同步另列。覆盖原网格所有
节点，不筛后验，不反馈训练。保留原中点失败和预算未决，不代表量产良率。

### Multiple simultaneous decisions / 多门联合判定

Use --example multi_jitter for three gates. Supply two or more gate IDs
and optional additional rules, each with weights in gate order and limits_C.
The event is the intersection under one joint distribution per node.
max_pairs limits the product of histogram lengths before allocation.
Sparse storage scales as that product times gate count, plus solver memory.
The numerical LP reports a dual gap after a uniform feasibility correction
and checks marginal residuals separately. Neither is an exact certificate.
See tests/film_joint_jitter.py for analytic three-event bounds.

多门按同一联合分布同时满足主判据与 additional 中所有加权电荷闭区间。
max_pairs 限制各直方图长度的乘积，稀疏矩阵非零数再乘门数。
逐节点报告边缘残差与修正后的对偶间隙，浮点结果非严格证明。

### Grouping external modes / 外模自动分组

For stack_templates.spectrum set neff_gap instead of subspaces, keep
min_overlap and supply real dimensionless n_eff per training port.
All modes must share a wavelength grid. Join pairs if the absolute index
gap is within the chosen tolerance at any knot or their ordering reverses
between adjacent knots. group_edges records the evidence. Use connected
components over the whole band for transport. This conservative grouping
can combine unrelated branches and miss crossings between knots.
Principal cosines still govern acceptance. The transported basis can mix
modes with different propagation constants. Do not assign its channels
individual eigenvalues or infer physical delays. Held samples contribute
only to direct checks. See tests/stack_channels.py.

指定 neff_gap 和 min_overlap，各训练模板给实数有效折射率 n_eff。
同网格逐点近简并或邻点排序反转的模式按全带连通分量合并，
group_edges 记录依据，留出模板不判组。仍检查主角余弦。
可能过度合并或漏掉采样间交叉，混合后的基不能直接推定本征值和时延。

### Registered systems / 已配准系统

Run the installed synthetic workflows with NumPy, SciPy and the indicated peers.

~~~sh
for name in supported hot_patch mounted zones
do
    python -BI -m os_photonics.workflow --example "$name" | python -BI -m os_photonics.workflow
done
~~~

Use supported to inspect finite stripe interference and patch heating,
hot_patch for a steady thermal return, mounted for two radiating gaps
with constrained leads and zones for retarded interfaces with linked
thermal masses. tests/workflow_registered.py uses OS Physics 4862671c
for hot_patch and mounted and OS Optics b13db29e for zones.
Check the physical status inside results separately from CLI completion.

安装后从任意目录运行。supported 检查分层支撑有限结构干涉，
hot_patch 和 mounted 分别用 OS Physics 做有限条回热及受约束引线
热网回读，zones 用 OS Optics 更新分支界面。另查 results 内物理状态、
热网覆盖、截断与缺频。均为合成演示。

### Partial clock observations / 部分相关观测

Run `python -BI -m os_photonics.workflow --example paired_clocks | python -BI -m os_photonics.workflow`
with the timing dependencies. In film_lots.joint_jitter supply optional
observations. Each row names two selected gates in order, source, kind
(synthetic or measured) and one of the following inclusive intervals.

* rho bounds the Pearson correlation of their trigger offsets in seconds.
  Fixed marginal means and nonzero standard deviations turn the normalized
  product into a linear cost on every possible pair of bins.
* lag_s selects second offset minus first. probability bounds the mass
  inside that window, including endpoints. Use the exact histogram units.

All rows constrain the same coupling at each node. Supply intervals from
an independently characterized clock population. No sampling confidence
or metrology is inferred. The report copies the rows, lists attained
values in observation order and omits independence or shared-offset
comparisons incompatible with the bounds. inconsistent_observations is
a numerical infeasibility report from HiGHS. No node probability follows.
Dense extra storage scales with observations times histogram product.
The frozen report and its original training split remain unchanged.

每条 observations 给有序门对 gates、来源 source、类别 kind（synthetic
或 measured）。rho 约束两门触发偏移的皮尔逊相关系数，或用 lag_s 指定
第二门减第一门的闭区间，以 probability 限制落窗概率。各节点内所有约束
共用同一联合分布。按输入顺序返回达到值，排除不相容的独立和同步对照。
不可行单列，不当作器件失败。区间及来源由调用者提供，不推断抽样置信度，
不修改原训练与留出。额外稠密存储随约束数与直方图长度乘积增长。

### Paired clock log / 配对时钟原始记录

~~~sh
python -I -m os_photonics.workflow --example clock_log | python -I -m os_photonics.workflow
~~~

Supply UTF-8 CSV text with columns `shot,gate,offset_s`. Offsets are additive
residual delays in seconds relative to the calibrated trigger, one per gate per
planned shot. Declare ordered shot and gate identifiers before ingestion.
`film_clocks.ingest` rejects duplicates, foreign rows and nonfinite offsets.
It preserves incomplete shots, source, permission, kind and CSV digest. Bind
each complete-case marginal in `laws` to the matching film_lots record's
`jitter`. Replay the original pairs with `film_clocks.replay` on system or
blind nodes of one lot. Each rule takes weights in gate order and closed
charge limits in C. Fractions count simultaneous passes. Missing shots count
as all failed or all passed for the planned bounds. No resampling or Cartesian
expansion is needed. Exact distinct offsets still cost one response each.
These empirical frequencies give no population confidence or continuous
process bound. Earlier midpoint discrepancies remain in study_status.

先声明采集编号及门顺序。残余时差以秒计，叠加于已标定触发时刻。按编号配对，
逐门边缘分布仅取完整事件，原始配对用于逐节点联合门限。缺门及整次缺测均列出，
计划内通过率上下界分别假定缺测全败或全过。示例为合成数据，保留中点误差，
不外推总体置信度。使用实测须声明来源与许可，日志可留在本地。

### Resume an instrument / 仪器断点接续

Pipe `--example resume_transit` or `--example resume_motion` to the workflow
CLI. Each example stops after the first frame and passes just the checkpoint
through the selected spool to the second step. For separate processes, keep
the original job and save the paused checkpoint in JSON. Set resume on the
same solver arguments and remove stop_at. Use transit for individual plane
hits or motion for thermal frame updates. Their checkpoints are distinct.
The contact and support_grid examples use the optional Physics installation.

两个示例分别传递逐面截获的在途复场和逐帧热网状态。跨进程时保留原输入，
取暂停结果中的 checkpoint 原样传给 resume 并移去 stop_at。两种状态不可互换。
contact 与 support_grid 示例需安装 Physics。

### Paired shot uncertainty / 成对样本抽样误差

Pipe `python -BI -m os_photonics.workflow --example clock_confidence` into
`python -BI -m os_photonics.workflow` with SciPy and the clock_log dependencies.
Use film_clocks.confidence only for iid planned shots and fixed nodes, transfer
functions and joint rules selected independently of the offsets. Correlation
within a shot is unrestricted. Invert a binomial tail for definite passes and
another for definite failures among **all** planned shots. A missing gate may
hide either outcome, even under selective loss. Monotonicity encloses the
latent Clopper–Pearson interval. Each tail uses (1−confidence_level)/(2 ×
node count) so the intervals cover all listed nodes simultaneously by the
union bound. No interpolation, classifier calibration, repeated looks or
serial drift is covered. The synthetic example illustrates the calculation
and retains the original midpoint_mismatch.

仅在计划各次采集独立同分布、工艺节点、响应函数与联合规则独立预定时声明
iid_planned_shots_fixed_rules。同次多门可相关。缺门分别按全败、全过取外界，
按节点和双尾均分误差预算，保证离散节点同时覆盖。计划内比例照列。
示例仅演示算法，原中点超差仍在，未计连续网格、模型误差、时漂或重复查看后停采。

## Coupled measurements / 联算与读数

Use the full installation with NumPy, SciPy, Shapely, OS Physics and OS Optics.
Choose one of the following example names. Keep the generated JSON with the
version of each installed peer. The optical and thermal inputs are synthetic.

```sh
python -BI -m os_photonics.workflow --example beat | python -BI -m os_photonics.workflow
```

* [beat](space_beat.md) returns integrated pixel charge with three-valued decisions.
  Call space_beat.calibrate separately with threshold observations at known temperatures.
* [external_return](patch_return.md) returns port phases alongside a heat ledger.
  Use the Python archive interface for subsequent frozen-state drives.
* [carriage](hybrid_dynamic.md) recomputes the loaded guide at each accepted position.
  Use hybrid_dynamic.advance for contact work alone or hybrid_dynamic.transport for
  heat transferred across a window. Check incomplete frequencies before using a trajectory.
* [contour_yield](film_contour.md) uses Shapely and the core installation only.
  Retain unresolved parts and unknown areas in the batch count.

示例名见各链接。用上面的命令替换 beat 即可。保存生成的 JSON 和各依赖版本。
拍频相机的门限判定可未决，有限体改驱须用 Python 场档，惯性滑台缺频须查
覆盖账，全片补采须保留缺面与缺件。工作流 completed 仅指调用完成。

The installed workflow also accepts `tetra_vector.step`, `tetra_vector.junction`
and `tetra_vector.trace` for [PEC junctions](tetra_vector.md),
`space_registration.map_heat` for [layer heat transfer](space_coated.md),
`tetra_transport.step` for [charge transport](tetra_clock.md) and
`supplier_phase.joint` for [coherent passivity](supplier_phase.md).
以上操作可直接使用各 Python 接口的同名 JSON 参数，物理限制与单独调用一致。

### Region and time inputs / 谱角区域与时间输入

    python -BI -m os_photonics.workflow --example side_window > window.json
    python -BI -m os_photonics.workflow < window.json

Use a fresh file. Edit the mesh axes and region labels together, keeping
one label per brick. The second step consumes the first step's labelled
tetrahedra. Vary mode counts and mesh independently before using radiated_W.
For a separate flanged termination use open_guide. See [vector ports](tetra_vector.md).
Both require NumPy and SciPy. Other installed inputs include local_camera
for [local pulses](space_coated.md), supplier_area for [power surfaces](supplier_phase.md),
loaded_bias for [loaded electrodes](tetra_clock.md) and swept_wafer for
a small [instrument scan](film_frozen.md). With an existing flexible order
use film_frozen.amend in a new request. Supply the independently saved
expected_prediction before reading any held target.

用新文件保存输入。侧窗第一步按格生成带标签四面体，第二步引用网格。
同步修改轴坐标与分区，分别核查模数和格距。开放端另用 open_guide。
其余输入为独立工程，扫描仅小网格。改约须另取已冻结摘要，待结不可读盲值。
