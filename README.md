# OS Photonics

**Wave optics and computational electromagnetics for AI agents and engineering software**

[Verification / 数值验证](docs/verification.md) · [Development plan](PLAN.md) · [中文开发计划](PLAN.zh-CN.md) · [Cloud development · Dot 云端研发任务书](CLOUD.md)

Will a dichroic mirror that meets its specification at 45° still separate the two bands in a converging beam? A useful answer needs the coating, the range of incidence angles, the polarization of the light and the uncertainty in the measurements.

OS Photonics computes optical responses offline. Select a model by physical scope below and inspect its conventions and numerical limits before comparing results. Examples are synthetic unless a source is specified. Real instrument data can remain local.

本仓提供离线 Python 和 JSON 命令行入口。各模型的物理假设、单位与精度限制见下方索引，除标明数据来源的案例外，公开算例使用合成输入。独立计算需要 Node.js 18+，可选热学联算另需 OS Physics。

## Local use

Install Node.js 18+ on PATH. The JSON CLI reads stdin and accepts one case or an ordered array. For Python 3.9+ with setuptools >=64 and wheel installed, use `python -m pip install --no-build-isolation .`. Both interfaces run offline. Batch many cases to share one Node process.

```sh
echo '{"task":"capabilities"}' | node os_photonics/cli.cjs
echo '{"task":"film","wavelength_nm":532,"angle_deg":45,"polarization":"s","substrate_n":1.5,"layers":[{"n":[2,0.3],"thickness_nm":80}]}' | python -m os_photonics
node tests/film.cjs
```

```python
from os_photonics import solve
case = dict(task="film", wavelength_nm=532, angle_deg=45, substrate_n=1.5,
            layers=[dict(n=[2,0.3], thickness_nm=80)])
for item in solve([dict(case, polarization=p) for p in ("s","p")]):
    print(item["result"]["A"])  # synthetic example, about 0.31145 and 0.40930
```

[Check published filter readings](docs/paired.md) across two aperture configurations.
用公开历史读数核对测量条件变化时的迁移误差。

The core install supports Python 3.9+. Optional solvers can require newer
runtimes, for example SciPy 1.14+ for sheet_heat. For offline discovery and
staged CSV studies on Python 3.9 run tests/coverage.py, tests/process_protocol.py
and tests/process_files.py after installation. Python 3.9 可用离线指南和工艺分批
采集。全入口解析另需开发依赖，个别可选求解器对版本有更高要求。

Search the [PLAN coverage table / 功能覆盖表](docs/coverage.md) offline
with `python -I -m os_photonics --coverage fiber`. 省略关键词可列出全部入口、验收和限制。

## Reproduce a workflow / 按工程任务复算

After installation, run from the matching checkout with new ZIP names.
The examples are synthetic. Input CSV, fields and recipes can be sensitive.
Keep private archives local.

| Question | Installed interface | Example or limitation |
| --- | --- | --- |
| Can a finite spectral fringe cancel? / 连续谱角复检偏 | [workflow.example supplier_fringe](docs/supplier_phase.md) | tests/supplier_fringe.py |
| What heats a differential detector? / 双端互联与体热 | [workflow.example bridge_bias](docs/tetra_clock.md) | tests/tetra_bridge.py |
| Can a side window feed an open end? / 侧窗与开放端级联 | [workflow.example window_chain](docs/tetra_vector.md) | tests/tetra_vector_chain.py |
| How do finite pulses overlap? / 动膜走离与有限门 | [workflow.example envelope_camera](docs/space_envelope.md) | tests/space_envelope.py |
| Can an unfinished scan be replaced? / 自适应扫描与换单 | [workflow.example adaptive_wafer](docs/film_frozen.md) | tests/film_adaptive.py |
| What exits a guide with a cutoff or a lateral window? / 截止段开放端与侧窗 | [workflow.example open_guide and side_window](docs/tetra_vector.md) | tests/workflow_regions.py |
| When do moving surfaces intercept short pulses? / 局部曲面与分数步截获 | [workflow.example local_camera](docs/space_coated.md) | tests/space_local.py |
| How does a nonuniform sweep affect a frozen order? / 波长扫描与在途改约 | [workflow.example swept_wafer](docs/film_frozen.md) | tests/film_scan.py |
| How does a detector charge an external capacitor? / 自洽电极与负载 | [workflow.example loaded_bias](docs/tetra_clock.md) | tests/tetra_loaded.py |
| How much of a continuous beam is covered? / 连续谱角积分与缺角 | [workflow.example supplier_area](docs/supplier_phase.md) | tests/supplier_area.py |
| Can a gate constrain another exposure? / 分块标定与门电荷反推 | [supplier_blocks.resume](docs/supplier_phase.md) | tests/supplier_blocks.py |
| What work does a biased contact supply? / 注入与自洽电势 | [workflow.example tetra_bias](docs/tetra_clock.md) | tests/tetra_bias.py |
| What escapes an open end? / 非嵌套波导与开放口径 | [tetra_vector.radiate](docs/tetra_vector.md) | tests/tetra_vector_open.py |
| Can a frozen scan change shifts? / 改约、技能交接与参考积分 | [film_frozen.rebook](docs/film_frozen.md) | tests/film_roster.py |
| How much work reaches a moving film? / 跨面热网与轴向功 | [space_spectrum.solve](docs/space_coated.md) | tests/space_moving.py |
| What can a calibrated spectrum predict? / 跨谱角共同增益与整机读数 | [workflow.example supplier_band](docs/supplier_phase.md) | tests/supplier_band.py |
| Does a hot window change a later pulse? / 曝光内热网回馈与在途储能 | [workflow.example event_camera](docs/space_coated.md) | tests/space_events.py |
| What tunnels across a cutoff segment? / 双向级联与逐缝场 | [tetra_vector.cascade](docs/tetra_vector.md) | tests/tetra_vector_cascade.py |
| How does drift split the load? / 外场与逐接触负载 | [tetra_clock.simulate](docs/tetra_clock.md) | tests/tetra_drift.py |
| How does a loaded detector cool after switch-off? / 非等步长载流子、热容与断点 | [workflow.example tetra_clock](docs/tetra_clock.md) | tests/tetra_clock.py, tests/tetra_transport.py |
| Which vector modes return? / 贴体端面双向投影 | [workflow.example tetra_vector](docs/tetra_vector.md) | tests/tetra_vector.py |
| What reaches a polarized pixel through several films? / 偏心多面逐谱逐层热与偏振成像 | [workflow.example spectral_camera](docs/space_coated.md) | tests/space_spectrum.py |
| Can I read local fields without the solver? / 四面体按频、按块及坐标独立读场 | [tetra_store and tetra_reader](docs/tetra_store.md) | tests/tetra_store.py |
| What radiates from a magnetic inclusion? / 张量电磁与外表投影 | [tetra_wave.prepare and tetra_radiation.solve](docs/tetra_radiation.md) | tests/tetra_radiation.py |
| Where does a loaded terminal dissipate power? / 反射端口、载流子与热网 | [workflow.example tetra_network](docs/tetra_network.md) | tests/tetra_network.py |
| How do different end meshes couple? / 异格截面与异频曝光 | [workflow.example tetra_guide](docs/tetra_guide.md) | tests/tetra_guide.py |
| Can imported tetrahedra share optical fields, distributed ports and heat? / 贴体多材料光热与端口 | [tetra](docs/tetra_device.md) | tests/tetra_device.py, NumPy + SciPy |
| Can two spectrometers share a wafer campaign? / 多仪器时谱标定与冻结补采 | [workflow.example instrument_wafer](docs/film_frozen.md) | tests/film_parallel.py, tests/film_frozen.py, examples/read_wafer.py |
| Does distributed heating change a loaded detector? / 外网热回馈与有限负载 | [workflow.example heated_circuit](docs/patch_feedback.md) | tests/patch_feedback.py |
| How does a flowing guide store returning light? / 变质量导波延时与调制 | [workflow.example flowing_guide](docs/hybrid_flow.md) | tests/hybrid_flow.py |
| What do offset pixels see through a coated window? / 倾斜镀膜窗与偏心像元 | [workflow.example coated_camera](docs/space_coated.md) | tests/space_coated.py |
| Which spectral slots fit the budget? / 多轴工艺与时谱联合补采 | [workflow.example scheduled_wafer](docs/film_schedule.md) | tests/film_schedule.py |
| How much charge follows a lossy modal return? / 无源混模沿程热与接收电荷 | [workflow.example modal_circuit](docs/patch_circuit.md) | tests/patch_circuit.py |
| Which camera ghosts return to a vibrating plate? / 上游相干鬼像与振动板 | [workflow.example camera_ghosts](docs/space_cavity.md) | tests/space_cavity.py |
| How do elastic waves change coherent feedback? / 导波弹性波与复场回注 | [workflow.example elastic](docs/hybrid_elastic.md) | tests/hybrid_elastic.py |
| Can a calibration change which witness to buy? / 全片工艺与共享漂移 | [workflow.example drift_wafer](docs/film_drift.md) | tests/film_drift.py |
| How does a receiver scatter back? / 色散回路与近场散射 | [workflow.example link](docs/patch_link.md) | tests/patch_link.py |
| Which modes survive moving contact? / 导波惯性与接触热功 | [workflow.example inertia](docs/hybrid_inertia.md) | tests/hybrid_inertia.py |
| How does a curved sensor collect returns? / 科研相机热弯曲与反射回程 | [workflow.example sensor_plate](docs/space_plate.md) | tests/space_plate.py |
| How much light remains in flight? / 延迟回返、近场与热史复驱 | [workflow.example flight](docs/patch_delay.md) | tests/patch_delay.py |
| Does contact change guided modes? / 法向惯性、滑移和分材输运 | [workflow.example impact](docs/hybrid_impact.md) | tests/hybrid_impact.py |
| Does thermal motion affect finite pixels? / 面积积分与含噪标定 | [workflow.example pixel](docs/space_pixel.md) | tests/space_pixel.py |
| How does a returned vector mode change absorption? / 外部复模双向回扰与热场 | [workflow.example external_return](docs/patch_return.md) | tests/patch_return.py |
| How much heat follows a sliding guide? / 惯性支座与随动热 | [workflow.example carriage](docs/hybrid_dynamic.md) | tests/hybrid_dynamic.py |
| Which camera pixels resolve a beat? / 非共线拍频与门限标定 | [workflow.example beat](docs/space_beat.md) | tests/space_beat.py |
| Can a hot deformed scatterer resume a pulse? / 各向异性热网和场档续算 | [workflow.example conjugate](docs/patch_conjugate.md) | tests/patch_conjugate.py |
| When does the heated guide open? / 导波连续横移与开闭 | [workflow.example track](docs/hybrid_track.md) | tests/hybrid_track.py |
| Do overlapping pulses cross a pixel threshold? / 运动光阑与旋转面逐像元曝光 | [workflow.example shutter](docs/space_shutter.md) | tests/space_shutter.py |
| Does a curved part pass under continuous illumination? / 曲边全片、比值和增益更新 | [workflow.example wafer](docs/film_contour.md) | tests/film_wafer.py |
| Which witness should follow this reading? / 带孔轮廓、分谱角照度与条件补采 | [workflow.example contour_yield](docs/film_contour.md) | tests/film_contour.py, Shapely |
| Which complete parts meet all current limits? / 全片多指标及组合补采 | [workflow.example area_yield](docs/design.md) | tests/film_area.py |
| How does a moving scatterer heat across colors? / 三轴形变与多色场档 | [workflow.example moving_body](docs/rcwa.md) | tests/patch_motion.py |
| Does a repositioned waveguide still couple? / 导波错位再配对 | [workflow.example slide](docs/hybrid_facet.md) | tests/hybrid_slide.py |
| What reaches a moving imaging array? / 多曲面回程与像元电荷 | [workflow.example imaging](docs/space_guide.md) | tests/space_imaging.py |
| Which witness changes product acceptance? / 连续跨批反演及良率 | [workflow.example lot_yield](docs/design.md) | tests/film_yield.py |
| How do buried faces move in a finite scatterer? / 有限体埋面随动 | [workflow.example finite_body](docs/rcwa.md) | tests/patch_body.py |
| What radiates during contact cooling? / 接触冷却与隙口辐射 | [workflow.example cooling](docs/hybrid_facet.md) | tests/hybrid_wedge.py |
| Does mask heating shift later pulses? / 帧内热位移及像元时钟 | [workflow.example exposure_train and resume_exposure_train](docs/space_guide.md) | tests/space_exposure.py |
| What can partial measured scans predict? / 归一化实测与电流 | [mueller_scan.solve](docs/res2.md) | examples/res2_current.py, unknown M11 |
| Which lots match independent raw observations? / 跨批计数与面内补采 | [workflow.example raw_lots](docs/design.md) | tests/film_acquisition.py |
| Which witness site can separate the remaining maps? / 选择面内补测与回填 | [workflow.example mapped_probes and mapped_followup](docs/design.md) | tests/film_map_probes.py |
| Does a spatial batch transfer to a new beam? / 面内分布、谱仪和整机电流 | [workflow.example mapped_batch and mapped_beam](docs/design.md) | tests/film_batch_map.py |
| How uncertain are joint pass rates? / 配对采样误差 | [workflow.example clock_confidence](docs/workflow.md) | tests/film_confidence.py |
| Does thermal bending change optical geometry? / 热弯曲与条带反力 | [workflow.example bent_support](docs/rcwa.md) | tests/patch_bend.py |
| Which contacts open during cooling? / 局部接触与引线回程 | [workflow.example local_contact](docs/hybrid_facet.md) | tests/hybrid_local.py |
| How does a moving shutter alter delayed feedback? / 动态遮挡与热态回送 | [workflow.example sweep and resume_sweep](docs/space_guide.md) | tests/space_sweep.py, tests/workflow_feedback.py |
| Can a receiver change the selected batch? / 整机约束与成品留出 | [workflow.example receiver_batch and witness_batch](docs/design.md) | tests/film_batch_receiver.py, tests/film_selection.py |
| Which paired shots passed? / 配对与缺测 | [workflow.example clock_log](docs/workflow.md) | tests/film_clocks.py |
| How much heat reaches a deeper grid? / 深层热网与约束 | [workflow.example support_grid](docs/rcwa.md) | tests/patch_support.py |
| Do hot contacts reopen? / 导波接触与再分离 | [workflow.example contact](docs/hybrid_facet.md) | tests/hybrid_contact.py |
| Where is the next moving plane? / 旋转、逐面截获与续算 | [workflow.example transit, resume_transit and resume_motion](docs/space_guide.md) | tests/space_transit.py, tests/workflow_resume.py |
| Where does finite illumination heat a lossy support? / 有限照明与局部温变 | [workflow.example finite_beam and hot_beam](docs/rcwa.md) | tests/patch_beam.py, 16.06 nW outside thermal window / 热窗外未映射 |
| Do bonded spacers transmit thermal force? / 多间隙共用固体 | [workflow.example bonded](docs/hybrid_facet.md) | tests/hybrid_shared.py |
| What remains in flight after a path moves? / 光路移动与在途能量 | [workflow.example motion](docs/space_guide.md) | tests/space_motion.py |
| How do paired timing observations constrain charge? / 部分相关约束 | [workflow.example paired_clocks](docs/workflow.md) | tests/film_joint_jitter.py |
| Can parts and witnesses share drifting runs? / 多片共批与速率漂移 | [workflow.example batch_coating](docs/design.md) | tests/film_batch.py |
| Can a plate be deposited within a flip limit? / 受限翻面路径 | [workflow.example routes](docs/design.md) | tests/film_routes.py |
| Do several charge rules pass together? / 多门联合概率 | [workflow.example multi_jitter](docs/workflow.md) | tests/film_joint_jitter.py |
| How does a supported array heat up? / 分层支撑与有限阵列回热 | [workflow.example supported and hot_patch](docs/rcwa.md) | tests/patch_thermal.py with OS Physics |
| Do mounted leads lose guided power? / 约束引线与多间隙 | [workflow.example mounted](docs/hybrid_facet.md) | tests/hybrid_leads.py with OS Physics |
| When does a second hot interface respond? / 多热区逐帧更新 | [workflow.example zones](docs/space_guide.md) | tests/space_network.py with OS Optics |
| Which material sequence costs least? / 可变层序成本界 | [workflow.example recipes](docs/design.md) | tests/film_recipes.py, synthetic costs |
| What changes at real grating edges? / 有限条阵列 | [workflow.example edges](docs/rcwa.md) | tests/workflow_physical.py, grid accuracy open |
| How does a returning pulse see a hot switch? / 动态分支回送 | [workflow.example dynamic](docs/space_guide.md) | tests/space_dynamic.py with OS Optics |
| Can the retained modes survive a cutoff? / 跨模数配准 | [workflow.example regroup](docs/hybrid_facet.md) | tests/hybrid_regroup.py |
| What does a jitter histogram predict? / 离散抖动分布 | [workflow.example jitter](docs/workflow.md) | tests/film_timing.py, late midpoint mismatch |
| How many manufacturable stacks pass? / 共享膜厚组全局计数 | [workflow.example film_grid.solve](docs/design.md#grouped-deposition-grid--分组沉积网格) | tests/film_grid.py, standard library |
| What reaches a finite polarized grating detector? / 锥形级次与分材吸收 | [workflow.example conical](docs/rcwa.md) | tests/rcwa_conical.py and tests/rcwa_receiver.py, check truncation |
| How does delayed recirculation affect the charge? / 分深度遮挡与延迟再注入 | [workflow.example echo_meter](docs/space_guide.md) | tests/space_depth.py and tests/space_echoes.py with OS Optics |
| How does a hot twisted fiber move? / 椭圆弯纤芯包层受约束热回馈 | [workflow.example hot_fiber](docs/hybrid_facet.md) | tests/hybrid_fiber_heat.py with OS Physics |
| Do asynchronous contacts constrain jitter? / 共钟抖动和触点标定 | [workflow.example timing](docs/workflow.md#asynchronous-charge-integration--异步门联合反演) | tests/film_timing.py, late midpoint mismatch |
| Can independently phased modes interfere? / 外模独立配相与非正交曝光 | [stack_templates.spectrum](docs/workflow.md#gated-nonorthogonal-modes--非正交外模曝光) | tests/stack_channels.py |
| How much power is uncovered in a twisted fiber? / 高阶弯扭导模与缺频 | [workflow.example fiber](docs/hybrid_facet.md) | tests/hybrid_fiber.py and tests/hybrid_open.py |
| Do moving scatterers and layers share heat? / 同网异质热与受约束位移 | [workflow.example assembly](docs/yee3d.md) | tests/yee_motion.py with OS Physics |
| How does clipping a curved surface change pulse arrival? / 曲面遮挡与多段角谱延迟 | [space_paths.discover and space_comb.bench](docs/space_guide.md) | tests/space_curve.py and tests/space_train.py with OS Optics |
| Can the same process meet all gates? / 共钟多触点与鬼像截断误差 | [workflow.example contacts and ghost_error](docs/workflow.md#coupled-checks--跨引擎联算) | tests/film_contacts.py and tests/workflow_engines.py |
| How well do spectral modes transfer? / 跨频异格外模与留出 | [stack_templates.spectrum](docs/workflow.md#spectral-reuse-of-external-modes--异格外模跨频复用) | tests/stack_spectral.py |
| Can shared phase drift affect two filtered exposures? / 共用漂移和动态工艺区间 | [workflow.example drift](docs/workflow.md#shared-drift--共用复漂移) | tests/workflow_drift.py with OS Optics |
| Where does each band heat a multilayer? / 分层体热源和多谱温度回馈 | [yee_volume.band](docs/yee3d.md) | tests/yee_band.py with OS Physics |
| Can a template exceed RAM? / 外模分带及整项复算 | [stack_templates.project](docs/workflow.md#stream-external-modes--异格模板流读与工程复算) | tests/stack_templates.py, trusted binary input |
| How do bandwidth and common calibration affect balanced charges? / 共钟多谱差分 | [workflow.example balanced](docs/workflow.md#balanced-comb--共钟多谱差分) | tests/comb_meter.py with OS Optics |
| Can two hot regions share a calibrated detector? / 双区补测至多谱整机 | [workflow.example campaign](docs/workflow.md#two-zone-campaign--双区补测至多谱整机) | tests/workflow_campaign.py and tests/film_comb.py with OS Optics |
| How do reflective leads change depth heating and detector charge? / 引线回扰、分层吸热和多窗电荷 | [stack_experiment](docs/workflow.md#layered-camera-and-thermal-network--分层多窗与热网) | tests/stack_experiment.py and tests/stack_loaded.py with OS Physics |
| Where does a finite terminal return energy? / 双向引线和吸收半空间 | [yee_feedback](docs/yee3d.md) | tests/yee_feedback.py |
| Can several delayed ghosts interfere in a hot instrument? / 多谱热态与双向鬼像 | [space_paths and space_comb](docs/space_guide.md) | tests/space_paths.py and tests/space_comb.py with OS Optics |
| How do calibrated repeats constrain a spatial batch? / 面内漂移与跨仪器补测 | [film_campaign](docs/film_feedback.md) | tests/film_campaign.py, synthetic costs |
| How do calibrated hot lots behave in a folded imaging train? / 多轴热膜、标定与原生延迟回送 | [workflow.example relay](docs/workflow.md#folded-imaging-and-registered-logs--折叠成像与登记读数) | tests/workflow_relay.py, tests/film_axes.py and tests/space_relay.py |
| How do coherent spectral lines interfere in a finite shutter? / 分层多激励谱档与跨频曝光 | [stack_store and stack_reader](docs/workflow.md#layered-spectra-and-time-gates--分层多激励存档和跨频曝光) | tests/stack_store.py and tests/stack_migrate.py |
| What heats a lossy support or reaches a substrate port? / 有损夹层与基底端口 | [yee_stack and yee_layers](docs/yee3d.md) | tests/yee_support.py, weak-loss peaks unresolved |
| What reaches a detector after thermal feedback? / 热膜回馈与曝光 | [workflow.example bench](docs/film_feedback.md#gate-a-returning-instrument--闭环整机曝光) | tests/workflow_bench.py and tests/space_feedback.py |
| How do incidence directions and lens apertures change imaging? / 逐方向偏振与薄透镜 | [space_field.solve](docs/space_guide.md) | tests/space_directional.py with OS Optics |
| Can new coherent drives reuse a layered solve? / 分层全波离线重配 | [yee_stack and workflow.example stratified](docs/yee3d.md#offline-coherent-illumination--离线重配相干激励) | tests/yee_stack.py and tests/stack_bank.py |
| Can two lots share drifting receivers? / 多批热膜与仪器漂移 | [film_lots.solve](docs/film_feedback.md) | tests/film_lots.py, conditional piecewise interpolation |
| Can I add planes after solving a spectrum? / 跨谱存档和离线增窗 | [current_store and workflow.bound](docs/workflow.md#spectral-current-checkpoints--跨谱材料解与离线增窗) | tests/current_store.py, vacuum background |
| Can a pulsed coating drive an oblique splitter? / 脉冲热态与原生偏振分光 | [workflow.example instrument](docs/workflow.md#pulsed-film-to-a-native-splitter--热态膜系接原生分光) | tests/workflow_instrument.py with OS Optics and tests/film_transient.py |
| Can separated finite sources and receivers share a solve? / 分离源、材料与远端接收面 | [yee_remote.prepare](docs/yee3d.md) and [receiver_store](docs/workflow.md#remote-receiver-tiles--远端接收面分块) | tests/yee_remote.py and tests/receiver_store.py |
| How can I illuminate two-sided screens without a dense matrix? / 任意照明与矩阵自由回返 | [space_field.solve](docs/space_guide.md) | tests/space_iterative.py and tests/space_native.py |
| How do I run a hot design, native splitter or gated field? / 热态设计、原生分光与同窗全波 | [workflow.example](docs/workflow.md#integrated-installed-examples--安装后联算) | hot, splitter, gate and tests/workflow_installed.py |
| How can I retrieve large results during a sweep? / 求解分块与选读 | [result_pages](docs/workflow.md#solve-into-pages--求解时分块) | tests/result_pages.py and tests/result_spectrum.py |
| Can a manufactured design pass both channels? / 设计到成品与整机 | [workflow.example](docs/workflow.md) | coating, tests/workflow_select.py and standalone examples/read_coating.py |
| Can two solvers use the same finite current? / 同源张量时频 | [yee_current.solve](docs/yee3d.md) | tests/yee_current.py and tests/yee_tensors.py |
| Do tilted receivers share light? / 多窗矢量互返 | [space_field.solve](docs/space_guide.md) | tests/space_field.py and tests/space_native.py with OS Optics |
| How does local heat change a shared lot? / 分段吸热与共享漂移 | [film_feedback.screen](docs/film_feedback.md) | tests/film_feedback.py and tests/film_conduction.py |
| How can clients chain calls offline? / 离线组合与批量摘要 | [workflow.catalog and solve](docs/workflow.md) | tests/workflow.py, JSONL and study replay |
| Can two coatings couple through glass? / 双面各向异性与见证片转移 | [film_tensor.solve, transfer and current_range](docs/film_tensor.md) | tests/film_tensor.py with NumPy and SciPy |
| How large is interpolation error at the detector? / 复材表留出与相干接收 | [patch_table.reduce, read, receive and expose](docs/patch_table.md) | tests/patch_table.py, detached stdlib reader |
| Can modal fields predict bend coupling? / 矢量模场接头与转角分区 | [space_bend.path and space_grid.partition](docs/space_guide.md) | tests/space_bend.py, tests/space_partition.py with OS Physics |
| Can hot planes be recovered and read again? / 热态续算与流读 | [yee3d.train and project_train](docs/yee3d.md) | tests/yee_train_restart.py with OS Physics |
| Can a native optical path return light to a hot guide? / 原生光路和热态回扰 | [port_load.optics, trace, thermal, validate](docs/port_load.md) | tests/port_load.py with OS Optics and OS Physics, tests/port_validation.py |
| How do ports rotate in space? / 空间弯扭端口与热源 | [space_guide.solve, heat and space_grid.project](docs/space_guide.md) | tests/space_guide.py, tests/space_grid.py with OS Physics |
| How do two incident waves reach a hot plane? / 双向源与热态截面 | [yee3d.sheet_drives and plane_readout](docs/yee3d.md) | tests/yee_plane_source.py, tests/yee_plane_hot.py |
| How do fabrication variants compare with shared calibration? / 共用标定与工艺对比 | [film_instrument.calibrate and compare](docs/film_instrument.md) | tests/film_instrument.py |
| Does a passive return change steady heating? / 带载波导热平衡 | [hybrid_loop.solve modal_return](docs/hybrid_facet.md) and [port_receiver.feedback](docs/touchstone.md) | tests/guide_loaded_heat.py with OS Physics and tests/guide_load.py |
| Where does the fixture force act? / 接触反力回施 | [hybrid_solid.contact_loads](docs/hybrid_facet.md) | tests/guide_reactions.py with OS Physics |
| How much reaches a guide receiver? / 宽带开窗与角谱 | [hybrid_band.solve windows](docs/hybrid_facet.md) | tests/guide_band_windows.py and tests/guide_angles.py. See #1990 for flux discrepancy. |
| What changes when both coatings vary? / 双面膜衍射与扩角窗 | [wedge_lot.solve front_map and rear_map](docs/wedge.md) | tests/wedge_both.py and tests/wedge_window.py |
| Can multiple phase frames recover the field? / 多帧反演 | [order_process.invert_frames](docs/order_bank.md) | tests/order_invert.py |
| How can a repeat prioritize one product? / 加权复测与盲测细分 | [process_files.plan_counts system_weights](docs/processcover.md) | tests/process_decision_counts.py and tests/process_timed_profiles.py |
| What returns from finite deposited strips? / 背膜分区多次衍射 | [wedge_lot.solve rear_map](docs/wedge.md) | tests/wedge_map.py and tests/wedge_strips.py |
| Do both ports share one coating? / 双路共用工艺与检偏 | [film_accept.readout](docs/design.md) | tests/film_shared.py and tests/film_retarders.py |
| Does phase curvature meet the band limit? / 群延迟与色散 | [film_accept.check](docs/design.md) | tests/film_delay_box.py |
| How do guard rings change collection? / 异质阵列扩圈 | [order_process.rings](docs/order_bank.md) | tests/order_rings.py |
| Can a heated guide lose contact? / 波导热脱离 | [hybrid_heat.register_contacts](docs/hybrid_facet.md) | tests/guide_release.py with OS Physics |
| Can external fields register mixed ports? / 外部锚与复混模 | [port_metric.track and port_receiver.gates](docs/touchstone.md) | tests/port_signed_track.py and tests/port_mix.py |
| Can one repeat sort two products? / 分件决策共用复测 | [process_files.plan_counts](docs/processcover.md) | tests/process_decision_counts.py and tests/process_recheck.py |
| Can a second device share process constraints? / 多成品同批联合复测 | [process_files.plan_counts and write](docs/processcover.md) | tests/process_cohort.py and tests/process_decision_counts.py |
| Does retardance survive fabrication? / 连续谱角相位误差 | [film_accept.check](docs/design.md) | tests/film_phase_box.py |
| Can measured ports drive a hot model? / 复端口回耦与层内温变 | [process_table.trace](docs/process_cells.md) | tests/process_ports.py and tests/process_strata.py (synthetic) |
| Can a finite array reuse phase frames? / 有限束相移复用 | [order_process.photocurrent](docs/order_bank.md) | tests/order_frames.py and tests/order_focus.py |
| Where is spacer heat deposited? / 间隔体热与导模 | [sheet_edges.solve](docs/finite_aperture.md) | tests/sheet_volume.py and tests/sheet_modes.py |
| How does mode mixing change exposure? / 连续混模误差 | [port_receiver.gates](docs/touchstone.md) | tests/port_mix.py and tests/port_signed_track.py |
| Do correlated gates pass together? / 跨窗噪声与网格误差 | [focus_volume.assess_joint](docs/focus_loss.md) | tests/focus_joint_limits.py |
| Which measurement distinguishes hot instruments? / 同批复测与热态分歧 | [process_files.plan_counts and process_lots.posterior](docs/processcover.md) | tests/process_decision_counts.py and tests/process_recheck.py |
| Do internal returns change heat? / 腔回耦和横向热扩散 | [process_table.trace and process_feedback.solve](docs/process_cells.md) | tests/process_cavity.py and tests/process_lateral.py |
| Do finite-array contrasts survive holdout? / 有限片差分留出 | [order_process.photocurrent](docs/order_bank.md) | tests/order_holdouts.py |
| Where does a finite beam lose power? / 有限束间隔总损耗 | [sheet_edges.solve and extend](docs/finite_aperture.md) | tests/sheet_beam.py and tests/sheet_budget.py |
| What if the two directions interfere? / 端口双向通量 | [port_metric.signed](docs/touchstone.md) | tests/port_flux.py |
| What uncertainty reaches the gate? / 探测门限 | [focus_volume.assess](docs/focus_loss.md) | tests/focus_limits.py |
| Will a splitter pass after heating? / 分支光路与热态逐盒判定 | [process_table.trace and process_feedback.solve](docs/process_cells.md) | tests/process_branches.py and tests/process_feedback.py |
| What can a later measurement resolve? / 连续线型与同批复测 | [process_files.remeasure](docs/processcover.md) | tests/process_mix.py, tests/process_regions.py and tests/process_files.py |
| How do fabrication and calibration constrain current? / 工艺与标定电流 | [order_process.currents and photocurrent](docs/order_bank.md) | tests/order_currents.py and tests/order_objectives.py |
| Does the spacer absorb or guide? / 间隔损耗与导模发射 | [sheet_edges.solve](docs/finite_aperture.md) | tests/sheet_loss.py, tests/sheet_guided.py and tests/sheet_budget.py |
| Are exposure errors correlated? / 端口锚误差和跨频曝光 | [port_receiver.gates](docs/touchstone.md) | tests/port_ensemble.py |
| How does a contact follow expansion? / 接触随动 | [hybrid_heat.register_contacts](docs/hybrid_facet.md) | tests/guide_moving_contact.py with Physics |
| How do normal heat paths and spectral errors enter? / 法向热阻和带内求积 | [focus_membrane and focus_noise](docs/focus_loss.md) | tests/focus_normal.py with Physics and tests/focus_inband.py |
| How does a new exposure heat each calibrated film? / 分盒相位与离线层热 | [process_film.bind and process_table.reheat](docs/process_cells.md) | tests/process_cells.py |
| What survived follow-up acquisition? / 补采后漂移和整机验收 | [process_lots.posterior](docs/processcover.md) | tests/process_posterior.py and tests/process_joint_scan.py |
| Which manufacturing ranges reach the finite array? / 连续工艺、缺片与标定漂移 | [order_process.continuous, patch and masks](docs/order_bank.md) | tests/order_continuous.py, tests/order_patch.py, tests/order_masks.py |
| How much scattered power enters two pupils? / 双侧孔径与异质间隔 | [sheet_edges.solve](docs/finite_aperture.md) | tests/sheet_background.py and tests/sheet_iterative.py |
| Can port tracking resume after a grid change? / 端口异格与断点 | [port_metric.checkpoint](docs/touchstone.md) | tests/port_anchor.py |
| Can leads conduct through a partial contact? / 引线局部热阻 | [hybrid_heat.axial_contacts](docs/hybrid_facet.md) | tests/guide_contacts.py with Physics |
| What if thermal cells cut the film? / 非对齐热格 | [focus_membrane.thermal_grid](docs/focus_loss.md) | tests/focus_mixed.py with Physics |
| How do I freeze a study before acquisition? / 采集前锁定计划 | [process_files.write and receiver](docs/processcover.md#local-acquisition-batches--本地分批采集) | tests/process_files.py and tests/process_protocol.py |
| How much does each layer absorb under two beams? / 双侧相干与逐层吸收 | [process_film.solve](docs/processcover.md) | tests/process_film.py and tests/process_reference.py |
| Can new calibration reuse array fields? / 光栅新标定与电流复算 | [order_process.reference and replay](docs/order_bank.md) | tests/order_replay.py |
| How do offset open patches interact? / 错位非周期多膜 | [sheet_edges.solve and refine](docs/finite_aperture.md) | tests/sheet_edges.py |
| Can port fields track a changing basis? / 端口场跨频配准 | [port_metric.track](docs/touchstone.md) | tests/port_transport.py |
| How do finite claddings share heat? / 异包层分材热格 | [hybrid_loop.solve](docs/hybrid_facet.md) | tests/guide_finite_clad.py with Physics |
| How does a delayed source affect gate noise? / 共源延迟噪声 | [focus_volume.detect](docs/focus_loss.md) | tests/focus_spectrum.py |
| Which changes explain a shift against held spectra? / 留出误差分项 | [plate_residual.solve](docs/backside.md) | tests/plate_residual.py |
| Do both coated faces meet continuous limits? / 有限基板连续验收 | [film_accept.check](docs/design.md) | tests/film_plate.py |
| How do calibration ranges change current acceptance? / 双侧照明标定误差 | [process_table.read](docs/processcover.md) | tests/process_jones.py |
| Does each fabricated array pass current holdouts? / 制造场景电流留出 | [order_process.arrays](docs/order_bank.md) | tests/order_arrays.py |
| Can measured field bases carry power? / 原始端面场通量 | [port_metric.from_fields](docs/touchstone.md) | tests/port_flux.py (synthetic) |
| Does the etched design pass held readings and receiver limits? / 刻蚀后整机复核 | [order_meter.instrument](docs/order_bank.md) | tests/order_instrument.py |
| How does each detector contact collect current? / 双侧光栅电流 | [order_near.detect](docs/order_bank.md) | tests/order_bilateral.py |
| Can equal heat give different peaks? / 等热量峰温 | [yee3d.train](docs/yee3d.md) | tests/yee_sources.py and tests/yee_poles.py |
| Where do coupled sheets dissipate power? / 多膜互返 | [sheet_heat.stack](docs/finite_aperture.md) | tests/sheet_stack.py |
| How do measured bases affect modal phase? / 端口逐频换基 | [port_receiver.interpolate](docs/touchstone.md) | tests/port_gauges.py (synthetic) |
| How do two receiver bandwidths affect noise? / 分端带宽与噪声 | [focus_volume.detect](docs/focus_loss.md) | tests/focus_noise.py |
| Can training predict held meter counts? / 留出批次盲算计数 | [process_lots.solve](docs/processcover.md) | `python -I tests/process_forecast.py` compares two instruments at three times. |
| How do strained sections share a moving joint? / 多段横移与光弹 | [hybrid_loop.solve](docs/hybrid_facet.md) | `python -I tests/guide_joint_strain.py` with Physics checks material-specific tensors. |
| Can another program use an unrecorded frequency? / 离线端口补频 | [port_receiver.interpolate](docs/touchstone.md) | `python -I tests/port_interpolation.py` tests held matrices before computing conditional ranges. |
| Will a folded detector pair pass? / 非共面双路验收 | [process_table.read](docs/processcover.md) | `python -I tests/process_detectors.py` checks differential current with unknown phase. |
| How does the grating couple two particle groups? / 双侧回扰 | [order_near.bilateral](docs/order_bank.md) | `python -I tests/order_bilateral.py` checks reflection and transmission against a glass interface. |
| How much do reduced orders change a pixel? / 降阶对读数影响 | [order_pixels.validate](docs/order_bank.md) | `python -I tests/order_validation.py` separates interpolation from harmonic changes. |
| Where does a patterned sheet heat up? / 图案膜热化 | [sheet_heat.angular](docs/finite_aperture.md) | `python -I tests/sheet_angular.py` checks Joule work against flux including evanescent interference. |
| How does receiver bandwidth affect gated readings? / 电子带宽与解调 | [focus_volume.detect](docs/focus_loss.md) | `python -I tests/focus_bandwidth.py` compares a transient lock-in with direct time integration. |
| Can an offline receiver reweight the beam? / 离线整机重配光束 | [process_table.read](docs/processcover.md) | `python -I tests/process_table.py` checks a standalone reader and missing angles. |
| Does sharing an instrument change qualification? / 跨批共用仪器 | [process_lots.solve](docs/processcover.md) with raw_csv | `python -I tests/process_csv.py` carries timed counts through a held lot to fresh design limits. |
| Does the thermal clock resolve the peak? / 热时钟能否解析峰值 | [yee3d.train](docs/yee3d.md) | `python -I tests/yee_train.py` with Physics separates interval energy from sampled temperature. |
| Will witness materials transfer to new designs? / 见证材料能否迁移到新设计 | [process_lots.solve](docs/processcover.md) with systems | `python -I tests/process_system.py` separates blind leakage budgets from independent lot rejection. |
| Does constrained motion change both receivers? / 约束形变怎样影响双束读数 | [focus_feedback.run](docs/focus_loss.md) with grid and mechanics | `python -I tests/focus_volume_solid.py` with Physics and NumPy isolates displacement at fixed hot indices. |
| Which designs pass together? / 哪些候选联合通过 | [coating_record](docs/coating_batch.md) or coating_files.run | `python -I examples/plate_lot.py` checks a two-sided plate against separate witness and product spectra. A passing witness alone cannot qualify a receiver. |
| How many parts can pass? / 批中有几件合格 | [coating_lot](docs/coating_lot.md) | Three synthetic units, one missing record. The pass count stays between one and two. |
| Can two parts share a calibration? / 两件能否共用标定 | [coating_manifest](docs/coating_lot.md) | `python -I examples/lot_transfer.py first.zip later.zip` adds independent synthetic meter references and replays both records. |
| How does an open S-bend transmit? / 开放弯曲导模 | [hybrid_bend and hybrid_band](docs/hybrid_facet.md) | Compare axial partitions and transverse projections with one BLAS thread. Export available guided frequencies only. |
| How do tilted films reflect? / 倾斜膜多次反射 | [aperture_return](docs/aperture_return.md) | `python -I tests/aperture_coating.py` checks both finite receivers under a local plane-wave approximation. |
| Where does radiation return? / 辐射怎样回耦 | [hybrid_facet](docs/hybrid_facet.md) | `python -I tests/hybrid_cascade.py` with NumPy. Open guides and a finite air gap. Check term and scale changes. |
| Does a deformed detector pass? / 形变后读数能否通过 | [camera_readout](docs/finite_aperture.md) | `python -I examples/deformed_readout.py moved.zip` with Physics. Replay saved subpixel powers independently. |
| How does constrained strain change cross-polarization? / 波导应变光学 | [hybrid_mechanics](docs/hybrid_facet.md) | `python -I examples/guide_solid.py` with Physics, or `python -I tests/hybrid_mechanics.py` with prescribed faces. |
| Does guide heating change the exit plane? / 导波热反馈 | [hybrid_heat](docs/hybrid_facet.md) | `python -I examples/guide_equilibrium.py` with Physics. Compare a fixed receiver with a following drive. |
| Which camera configurations pass? / 倾斜相机验收 | [aperture_camera](docs/finite_aperture.md) | `python -I examples/image_project.py new.zip --revision "$(git rev-parse HEAD)"` compares nominal, attenuated and missing-response runs. |
| How does an offset change modal power? / 纤轴偏移如何影响导模功率 | [fiber_trace and fiber_lines](docs/touchstone.md) | `python -I examples/aperture_fiber.py` projects a prescribed vector field at two offsets. |
| Where should a line sensor go? / 线阵应放在哪一面 | [screens, screen_power, field_csv](docs/screens.md) | `python -I examples/line_camera.py new-camera.zip` compares three planes. Patterned layers use a local near-axis approximation. |
| How do missing tiles change collection? / 缺片怎样影响收集 | [array_patch and cubepolar](docs/array_patch.md) | `python -I examples/patch_spectrum.py` compares periodic and finite structures. Check solver, missing wavelengths and collection apertures separately. |
| Which modal lines are covered? / 哪些模式和频率可用 | [touchstone, vector_path, port_receiver](docs/touchstone.md) | `python -I examples/touchstone/tracked.py` keeps ambiguous and absent modes unresolved. |
| Can another program reuse the result? / 如何跨程序复用 | [archive and study](#batch-archives--批量场档案) | `python -I -S examples/read_field.py new-camera.zip wide --mode 500 --step 0` exports one complex plane without the solver. |

Run `python -I examples/workflow_archive.py new-workflows.zip` for 30
Python utility examples (requires NumPy) and four kernel examples. Each line reports the
case, selected value and number of replayed numeric leaves. The script
also checks the utility CLIs. Inspect `none_pass` and `partial` results
before drawing conclusions. Exact replay only checks repeatability in
this installation.

按表中命令从对应仓库运行，归档请用新文件名。混合归档示例逐例核对复算值，
并对照 30 个 Python 工具的命令行结果。复算一致仅表示本次安装可重复。
部分覆盖和无合格候选均保留。光谱、配方和场数据涉及隐私时请只在本地使用。

## From coating design to a system model / 从膜系到整机

[Screen deposition records against system limits / 沉积记录与整机筛选](docs/film_screen.md)

[Check the same coating across receiver bands](docs/coating_batch.md) with
`solve({"task":"guide","model":"coating_batch"})`. 从见证片拟合、工艺筛选到成品多波段联合判定。

[Replay the D510 strip allocation tolerance](docs/deposition.md#installed-plate-budget--安装后复算)
with NumPy. 安装后用 plate_report 检验共用玻璃厚度与光斑配对误差。

```sh
python -I -m os_photonics --python-example plate_report | python -I -m os_photonics.plate_report
```

[Check a 4% pump leakage limit](docs/voxfocus.md#pump-leakage)
with a synthetic dipole source. Run `python benchmarks/focused_sphere.py`.
The central ray gives 3.80% transmission, the 40–50° pupil 4.49%.
A short split-reference exposure cannot distinguish them.
合成二向色镜示例同时检查角分布、暗计数和参考通道的不确定度。

[Test published oxide-film constants](docs/oxide_transfer.md) on a hypothetical stack.
[Export lossy ray power bounds](docs/powercells.md) for standalone reading.
Run `python examples/transported_pump.py` for two equal-power spectral
lines and 16 directions. The synthetic pump contributes 2.4755–6.1857%
of transmitted power if all packets share a transported input Stokes state.
This is a power fraction entering the substrate. Detector response,
stray light and intermediate directions remain outside this check.

公开材料数据代入示例区分低透射、反射和吸收，支持离线整机复算。
双色光锥示例另用合成膜系，分子和分母使用同一偏振态。

For the revised 36-layer design, [export pump leakage and detector limits](docs/envelope.md)
with explicit angular gaps, coherence assumptions and process ranges.

After installing, run from the source checkout. Use a new output filename.
The last command uses only the Python standard library and the generated
table. No solver is needed on the receiving side.

```sh
python examples/recipe_challenge.py
python examples/detector_redesign.py --export plate.json
echo '[{"angle_deg":45,"polarization":"p","wavelength_nm":581.375,"power_W":1e-6}]' | python -I examples/read_plate.py plate.json
```

1. [Challenge the design](docs/bandbound.md) with a synthetic source spectrum
   and detector efficiency. Passing a uniform wavelength average can still
   leave less than 66% of the reference photocurrent.
2. [Refine and quantize](docs/refine.md) a 32-layer alternative. Check the
   rounded layers against pump and signal conditions. This local search
   stops at its evaluation budget. No measured production yield is implied.
3. [Export a power table](docs/response.md) for the nominal design on a
   1 mm substrate with incoherent returns and a bare back. This model covers
   s and p at exactly 45° from 532 to 900 nm. Input rays need watts,
   polarization, angle_deg and wavelength_nm. Use power_W for watts.
   Uncovered rays contribute between zero and their full incident power.
   Save the commit with the JSON. The model contains the synthetic recipe.

先检查输入光谱与量子效率变化，再优化并量化膜厚，最后用独立接收程序
读取。表中包含完整合成配方、搜索条件、光谱范围与区间误差。只覆盖标称
膜厚、裸背面、非相干返回的 45° 通道。返回的瓦数范围包含未覆盖光线和
插值误差，未计入材料和测量偏差。相位、吸收位置及其他角度均不能由此表
推断。校准与独立验证另见 [联合反演](docs/jointfit.md) 和
[工艺样品](docs/calibrate.md)。

## Discover and rerun tasks / 离线发现和复算

```python
from os_photonics import solve
examples = solve({"task": "examples"})
print(sorted(examples))
request = examples["focus"]
print(solve(request)["result"]["samples"][0])
```

Use `echo '{"task":"examples"}' | python -m os_photonics` to obtain the same JSON object from outside the checkout. Each value is a complete synthetic request. Select one or pass a list to solve. The installed tests compare the Python and CLI results for every example. Save the echoed input with results and record the checkout commit to reproduce default settings. The examples demonstrate interfaces and do not establish design accuracy.

安装后用 examples 查看每项计算的完整合成输入，可修改参数后单独或批量复算。保留输入、结果和仓库提交号，以追溯默认设置。选择网格和误差容限时请参阅各模型的限制。

Read the installed model guide, conventions and runnable input offline.
The guide accepts a model name from catalog. The Markdown is the text
shipped with your installation. Links to source files, benchmarks and
external references may require the matching checkout or network.

```python
from os_photonics import solve
page = solve({"task": "guide", "model": "piston"})
print(page["markdown"])
print(solve(page["example"])["result"])
```

```sh
echo '{"task":"guide","model":"film"}' | python -m os_photonics
```

安装后可用 guide 离线读取对应版本的模型说明和可运行输入，model
取 catalog 中的名称。说明中的源码和基准链接仍需相应版本的仓库，
外部参考链接可能需要网络。

Selected Python utilities have their own JSON inputs. List them, read
an installed guide or pipe a complete synthetic request directly to
the named module. No checkout is needed.

```sh
python -m os_photonics --python-guide
python -m os_photonics --python-guide count_limits
python -m os_photonics --python-example paired | python -m os_photonics.paired
```

```python
from os_photonics.utilities import guide
from os_photonics.count_limits import solve as count_limits
page = guide("count_limits")
print(count_limits(**page["example"]))
```

Use guide() for the list. The function field identifies the callable
for that example. Check requires_node for its runtime. Embedded guides
can also describe other models, datasets or scripts from a checkout.

部分独立 Python 模块采用各自的输入格式。用 --python-guide 列出已收录模块，
用 --python-example 生成对应命令的标准输入。示例均为合成数据。

Use the installed examples to check [pupil rotation](docs/sector_pupil.md)
or [pixel shifts](docs/pupil_shift.md), [analyzer counts and shared
Stokes state](docs/res2.md), or [complex receiver calibration](docs/radialsphere.md).

```sh
for name in sector_pupil pupil_shift analyzer_counts analyzer_state complex_gain slit_replay shell_study
do
    python -m os_photonics --python-example "$name" | python -m "os_photonics.$name"
done
```

上述合成案例可从安装包直接复算。analyzer_counts 的两行留出各自
满足要求却不能共用标定，预期返回 holdout_mismatch。

For a finite 3D scatterer, see the [mesh comparison](docs/cubewave.md)
and [polarization response export](docs/cubereceiver.md). The latter
includes a standalone Python reader for fixed receiver settings.

有限三维器件可用上面的网格对照检查吸收及相干接收变化。固定工况后，可导出
偏振响应，用单文件 Python 脚本复算相位已知的读数或缺少相位时的范围。

For forces and moments, choose the appropriate input.

* [Opposite forces under the same synthetic observations](docs/radialsphere.md#same-observations-opposite-force--相同观测下的反向力).
  Run `python -m os_photonics --python-example slit_force | python -m os_photonics.slit_force`.
  相同振幅和力读数允许两个径向模型给出反向力。

* `python examples/sphere_momentum.py` compares [finite-cell models](docs/shellgrid.md)
  with a sphere. A coarse model can predict the wrong force direction
  despite power balance. [Internal field samples](docs/mie.md) separate
  integration error from the solved field. See [spatial substitutions](docs/graded_spatial.md) and [open discrepancy #1110](https://github.com/JunLin615/os-photonics/issues/1110).
* `python examples/alignment.py` checks the optical torque of a
  synthetic lossless anisotropic cell and the effect of changing the lever arm.
* `python examples/mirror_couple.py` requires the [pinned Physics installation](docs/mirror_couple.md).
  Two prescribed forces sum to zero but rotate the supported bench.
  Check each mapped load before summing.

散射整体力矩与预设局部力偶分别验证。不能把整体受力当作表面载荷分布，
合力为零也不能保证没有漏映射。

## Select output fields / 只返回指定结果

```python
from os_photonics import solve
case = solve({"task": "examples"})["convergence"]
paths = [["TE", "status"], ["TE", "reasons"], ["TE", "grids", 0, "R"]]
report = solve(dict(task="select", request=case, paths=paths))
print(report["selected"])
```

The same JSON works with the CLI and solve_iter. Paths start inside result.
Use string object keys and zero-based integer array indices. Missing paths
raise an error. Nulls remain null. The response retains common status and balance flags at the top level.
When an ancestor of a selected value has such flags, the selection also
includes context with each ancestor's path and flags. For example, inspect
sphere_static status before using its pole field even when interfacebody
reports computed. Select model-specific diagnostics explicitly. To omit the input provide echo=false and a
nonempty string id linked to your saved request. This reduces transfer size.
The kernel still computes its full response and checks finite numbers.

路径从 result 内部开始。对象键用字符串，数组下标用从零开始的整数。
路径缺失会报错，空值仍为 null。默认回传输入、选中字段以及常见的
顶层状态和守恒标记。路径中间对象的常见标记放入所选值的 context。
例如偶极解计算通过时，球体多极局域场仍可能未收敛。专用误差字段需主动选择。若已保存请求，
可用非空字符串 id 关联并指定 echo=false 省略输入。此操作减少传输量，
仍执行完整计算并检查非有限数。

## Adaptive calculations / 自适应计算

```python
from os_photonics import session
with session() as run:
    case = run({"task":"guide", "model":"film"})["example"]
    first = run(case)
    if first["result"]["A"] < 0.5:
        print(run(dict(case, angle_deg=30))["result"]["A"])
```

Reuse one local Node process for sequential requests chosen from earlier
results. Pass a single request or ordered batch. A failed calculation
raises ValueError. Catch it inside the block to continue. Keep the
session in one thread and finish all calls before leaving the block.
The coupled thermal network uses this interface for repeated optical solves.

当上一步结果决定下一步输入时，可用 session 复用一个本地计算进程。
每次提交一个请求或一批请求。计算失败可在块内捕获 ValueError 后继续。
只在当前线程顺序调用，离开块后不可继续使用。

## Long sweeps / 按行批处理

```python
from os_photonics import solve, solve_iter
base = solve({"task":"examples"})["film"]
for outcome in solve_iter(dict(base, wavelength_nm=w) for w in range(500, 551)):
    if outcome["ok"]:
        print(outcome["line"], outcome["data"]["result"]["R"])
    else:
        print(outcome["line"], outcome["error"])
```

`python -m os_photonics --jsonl` accepts one JSON request per physical line on stdin. Each response carries its one-based line number, ok flag and either data or error. Malformed lines and failed calculations do not discard later cases. Exit status is 1 if any line failed. Python solve_iter expects JSON-serializable requests with finite numbers. It reuses one Node process, submitting the next case when the caller continues iteration. It raises for serialization or worker errors. Individual requests and outputs must fit memory. The original array API remains all-or-error.

每行一个独立 JSON 请求。某行格式或计算失败时，保留行号与错误并继续后续请求，命令最终返回非零状态。Python 迭代器复用一个进程，按需逐项读取，每个请求及结果仍需能放入内存。原数组接口保持整体成功或整体报错的行为。

## Save and compare runs / 保存与复算

Use [screens](docs/screens.md) for cascaded complex masks and Jones planes. 多面复振幅和偏振传播可用 screens。

### Batch archives / 批量场档案

For mixed studies, solve each physical request once and keep the complete
results alongside a small summary. Try these synthetic cases in a new file.

```sh
python -I -m os_photonics.archive run cases.zip --source 'synthetic air interface and periodic slit' <<'JSON'
{"id":"plate","request":{"task":"film","wavelength_nm":532,"polarization":"s","substrate_n":1.5},"paths":[["R"],["T"]]}
{"id":"slit","request":{"task":"waves","wavelength_nm":600,"dx_nm":200,"dy_nm":200,"z_nm":150,"field":[[[1,0],[0,0],[0,0]]]},"paths":[["field",0,0]]}
JSON
python -I -m os_photonics.archive index cases.zip
python -I -m os_photonics.archive read cases.zip slit | python -I -m os_photonics.study replay --atol 0 --rtol 0
```

In Python use `from os_photonics import archive`, then
`archive.write(filename, rows, source=note)` with JSON lines or dictionaries,
`archive.index(filename)` and `archive.read(filename, name)["result"]["field"]`.
Node kernels require Node only for run and replay. The ZIP holds `manifest.json` (archive/1) and
one `<line>.json` per solved case, numbered from one. Check SHA-256 against
the corresponding manifest entry before using the JSON. Use trusted files.
The digest detects accidental changes and provides no authentication.
Memory must fit the index and one case. Keep paths small and relative to
result. A unique ID is reserved even if the solve fails. Keep original
input lines for failed cases. Discard interrupted archives without a manifest.

按行求解并另存到新 ZIP，禁止覆盖。路径从 result 开始，数组从零编号。
清单和单例可离线读取，内核复算需要 Node。清单与单例各需能放入内存。
请保留原始输入和可信归档，摘要校验不能证明来源。若有行失败，run
退出码为 1，后续行仍处理。缺路径时完整结果仍可读。ok 仅表示计算和
提取完成，仍须检查模型状态、单位、适用范围和诊断。

A failed row or missing path sets ok to false and run exits 1 after processing
later rows. Missing paths leave the full record readable. Always inspect
physical status and diagnostics separately from extraction success.

### Python utilities and independent reading / Python 工具和独立读场

```python
from os_photonics import archive
from os_photonics.utilities import guide
from os_photonics.study import replay
rows = [dict(id=name, request=dict(utility=name, arguments=guide(name)["example"]),
             paths=[["status"]]) for name in ("delay_alias", "touchstone")]
archive.write("mixed.zip", rows, source="synthetic examples")
print(replay(archive.read("mixed.zip", "delay_alias"), atol=0, rtol=0)["matches"])
```

Use the same request with study record or alongside kernel requests.
Only named guide entries are callable. Install each utility's dependencies.
A missing dependency or invalid utility input is a row error. See [project environments](docs/project.md) for optional archive pins. Keep build
artifacts separately. 项目环境核对见上述链接。 The engine note includes detected NumPy, SciPy and python-flint
versions and may show null for missing packages or Node.

Run these commands from the checkout. The second needs just the script,
the trusted ZIP and standard Python. It emits complex fields in exp(−iωt)
convention with the first sample at (0,0). Omit --step for the final plane.
Keep the record for provenance and detector coverage.

```sh
python -I examples/screen_study.py new-fields.zip
python -I -S examples/read_field.py new-fields.zip 480 --step 0
```

归档和单例都可指定已收录的 Python 工具及参数。纯 Python 工具按各自依赖运行，
缺依赖或输入有误会记录该行失败。复算时另存依赖锁定信息。第二条命令只用标准库，
按实虚分列输出选面的复场，首点为原点，指定电场标度后输出峰值 V/m，否则保留
输入单位。省略 --step 取末面。请保留原档的来源和覆盖信息。


### Replay a batch / 逐例复算整份归档

```sh
python -I -m os_photonics.archive replay cases.zip --atol 0 --rtol 0
```

Use `archive.replay(filename, atol=0, rtol=0)` to iterate in manifest
order. The CLI emits one JSON line per entry and exits 1 if any row
has ok=false. Optional `--tolerances rules.json` takes an object mapping
saved IDs to study path rules, for example
`{"plate":[{"path":["R"],"atol":1e-12,"rtol":0}]}`.
A missing summary can still yield a full match but keeps ok=false.
Inspect saved_status, outcome and changed_engine_fields separately.
Only use trusted inputs. Each record reruns with the current installation.

按清单顺序逐例输出。原求解失败记 no_record，摘要路径缺失仍复算完整结果，
两种情况均保留失败。容差文件按已存 ID 分组，每个值为单例路径规则列表。
单例损坏、依赖缺失或不一致不妨碍后续复算。原物理状态和数值复现分开判断。

### Single study / 单例复算


```sh
echo '{"task":"film","wavelength_nm":532,"polarization":"s","substrate_n":1.5}' | python -m os_photonics.study record --source 'synthetic interface in air' > study.json
python -m os_photonics.study replay --atol 1e-12 --rtol 1e-10 < study.json
```

Use a new destination for each record. It contains the full input and result, the supplied source note, installed Python and JS file digests, runtime versions and platform. Protect private recipes and measurements. Retain the matching repository commit and dependencies separately. Replay runs one physical request in the current installation and compares the entire result, reporting changed engine fields separately. A numerical difference passes when within the larger of atol and rtol times the larger magnitude. Choose tolerances for your units. A single global tolerance is unsuitable for judging physical accuracy across mixed scales. A mismatch gives exit code 1, input errors give 2. Python exposes `record` and `replay` from `os_photonics.study`.

复算记录包含完整输入、输出、来源、程序文件摘要与运行环境，可能涉及私有配方。请按次另存并保留对应提交。复算时按给定误差容限比较结果，单独列出代码或环境差异。数值一致不能证明物理模型正确，不同量纲还需分别核对。

For mixed units, pass `--tolerances rules.json` to replay or supply the
same list as `tolerances=` in Python. Each entry overrides both defaults
at a single numeric path relative to the saved result. A full rectscan
record can use the following rule for the second delay's balanced watts.

```json
[{"path":["scan",1,"balanced_W"],"atol":1e-18,"rtol":1e-10}]
```

A study of a select request stores the full request and only the compact
response. Use the default echo setting. If that power was the first selected
value, the saved result path becomes `["selected",0,"value"]`. Changes to
unselected quantities will not be compared. Unknown, duplicate and
nonnumeric paths are errors. This checks repeatability. Choose physical
limits independently, including any phase branch choices.

不同量纲可分别设定复算容差。绝对误差 2×10⁻¹² 若直接用于瓦数，
会漏掉示例中约 0.50 pW 的平衡读数变号。按路径指定更小阈值可发现
该差异。精简记录仍会保留原请求，不支持省略输入的 echo=false。

## Task catalog / 计算入口

Run `solve({"task":"catalog"})` for task descriptions and repository-relative guide paths. For a runnable case select the same key from `solve({"task":"examples"})`. 用 catalog 查找任务名称、简介与说明文件路径。用同名键取出 examples 中的完整输入。

### Coatings / 膜系

[Joint phase and power design](docs/phase_design.md) · [Raw calibration and continuous process](docs/processcover.md) · [Lossy focused layers](docs/focus_loss.md)
膜厚量化设计、连续工艺标定和有损聚焦层场。


- [pairband](docs/pairband.md) · Periodic filter band enclosures / 周期膜斜入射范围
- [jonestable](docs/jonestable.md) · Interpolated Jones matrices / 琼斯矩阵响应表
- [oscfit](docs/oscfit.md) · Passive spectral line fitting / 被动色散拟合
- [intermix](docs/intermix.md) · Composition gradients at interfaces / 膜层界面组分过渡
- [etalon](docs/etalon.md) · Finite linewidth and substrate fringes / 有限谱宽与基底干涉
- [polarpulse](docs/polarpulse.md) · Polarized pulse propagation / 双偏振脉冲传播
- [pmd](docs/pmd.md) · Polarization delay extrema / 偏振群延迟极值
- [mueller](docs/mueller.md) · Mueller matrix estimation and physical checks / 穆勒矩阵反演与物理性检查
- [polarimetry](docs/polarimetry.md) · Analyzer readings to Stokes with held-out checks / 检偏器读数拟合斯托克斯矢量
- [pulse](docs/pulse.md) · Spectral pulse envelopes through coatings / 膜系时域脉冲包络
- [filmports](docs/filmports.md) · two-sided coherent excitation / 双侧相干照明
- [film](docs/film.md) · coherent isotropic stack / 相干各向同性膜系
- [materials](docs/materials.md) · Sellmeier, Lorentz or tabulated n,k / 色散及光学常数表
- [criticalbeam](docs/criticalbeam.md) · Finite beam at critical incidence / 临界角有限光束
- [walkoff](docs/walkoff.md) · Finite-beam plate returns / 有限光束平行板回光
- [wedge](docs/wedge.md) · Gaussian beams on nonparallel coated faces / 楔形双面镀膜多相干光斑接收
- [backside](docs/backside.md) · partially coherent substrate / 部分相干基底
- [delay](docs/delay.md) · group delay and dispersion / 群延迟和色散
- [anisotropic](docs/anisotropic.md) · in-plane axes at normal incidence / 法向入射面内光轴
- [oblique](docs/oblique.md) · dispersive, biaxial and biased crystals / 色散、双轴及偏置晶体
- [stokes](docs/stokes.md) · partially polarized power / 部分偏振功率

### Design and data / 设计和数据

- [linepowers](docs/linepowers.md) · Sequential line-power bounds / 顺序曝光谱线功率界
- [lineref](docs/lineref.md) · Two-line reference identifiability / 双谱线参考通道辨识
- [uniformity](docs/uniformity.md) · Spatial coating constraints / 膜厚空间范围反演
- [physicalfit](docs/physicalfit.md) · Passive Mueller fitting / 物理约束穆勒反演
- [dwellcover](docs/dwellcover.md) · Continuous rate-limited exposure bounds / 连续变速沉积曝光包络
- [growthcover](docs/growthcover.md) · Continuous layer endpoint bounds / 多层终点连续包络
- [growth](docs/growth.md) · Sequential layer inference / 多层沉积历程联合反演
- [crossing](docs/crossing.md) · Timed transmission crossing intervals / 曝光与同步误差下的透射阈值区间
- [deposition](docs/deposition.md) · Deposition fringe histories / 沉积干涉历程反演
- [marginbound](docs/marginbound.md) · Continuous fabrication margin / 连续工艺偏差余量
- [feasible](docs/feasible.md) · Continuous witness and product ranges / 见证片与成品连续可行域
- [refine](docs/refine.md) · Analytic thickness gradients and process ticks / 解析厚度梯度与工艺量化
- [spectralbalance](docs/spectralbalance.md) · Power balance with different responses / 异谱响应功率平衡
- [slitbound](docs/slitbound.md) · Calibrated line-shape power bounds / 标定狭缝响应功率界
- [bandwindows](docs/bandwindows.md) · Overlapping spectral measurement windows / 重叠光谱测量窗
- [bandbound](docs/bandbound.md) · Band power and layer absorption bounds / 波段功率与分层吸收范围
- [anglebound](docs/anglebound.md) · Power limits over continuous incidence angles / 连续角度区间功率限值
- [jointfit](docs/jointfit.md) · Joint power and ellipsometry calibration / 功率与椭偏联合校准
- [recipe](docs/recipe.md) · Grouped coating thickness search / 膜层分组厚度搜索
- [ellipsometry](docs/ellipsometry.md) · polarization ratio and phase / 椭偏测量
- [inverse](docs/inverse.md) · joint index and thickness fit / 膜厚与折射率联合拟合
- [cone](docs/cone.md) · polarized angular cones / 偏振光锥
- [design](docs/design.md) · compare constrained candidates / 约束下比较方案
- [tolerance](docs/tolerance.md) · fabrication sensitivity / 制造偏差
- [calibrate](docs/calibrate.md) · fit and holdout scores / 拟合与留出校验
- [profile](docs/profile.md) · alternative thicknesses / 膜厚多解
- [response](docs/response.md) · export sampled powers / 导出功率表
- [beam](docs/beam.md) · incoherent band sums / 光束波段加权

### Free-space fields / 自由空间场

- [pupilmix](docs/pupilmix.md) · Unresolved pupil Mueller mixtures / 未分辨角谱退偏
- [pixelcal](docs/pixelcal.md) · Dark and flat calibration / 暗场与平场校准
- [crystalfocus](docs/crystalfocus.md) · Crystal in a convergent beam / 会聚光中的晶体焦场
- [polarchain](docs/polarchain.md) · Power-normalized polarization cascade / 通量归一的偏振级联
- [polychromatic](docs/polychromatic.md) · Incoherent spectral PSF and OTF / 非相干多色点扩散与传递函数
- [polarpsf](docs/polarpsf.md) · Polarized focal Stokes maps / 偏振焦面斯托克斯分布
- [encircled](docs/encircled.md) · Encircled energy with missing samples / 缺测下的包围能量
- [coatedpupil](docs/coatedpupil.md) · Spatial coating phase and reflected focus / 膜系空间相位与反射焦斑
- [detector](docs/detector.md) · Pixel integration and field coverage / 像元积分与视场覆盖
- [otf](docs/otf.md) · Optical transfer from pupil or PSF / 瞳面或点扩散函数的光学传递函数
- [psf](docs/psf.md) · Point spread and Strehl from sampled OPD / 采样光程差的点扩散函数及斯特列尔比
- [zernike](docs/zernike.md) · Weighted Zernike fit on irregular pupils / 不规则瞳面加权泽尼克拟合
- [retrieval](docs/retrieval.md) · multi-plane phase retrieval / 多平面相位恢复
- [filmbeat](docs/filmbeat.md) · Finite-exposure dissipation / 膜系拍频耗散
- [wavebeat](docs/wavebeat.md) · Gated beat energy / 拍频曝光能量
- [waves](docs/waves.md) · scalar or vector angular spectrum / 标量或矢量角谱
- [pupil](docs/pupil.md) · coherent vector beam through films / 矢量光束过膜
- [farfield](docs/farfield.md) · Fraunhofer pattern / 远场衍射
- [focus](docs/focus.md) · high-NA vector focus / 高数值孔径聚焦
- [coherence](docs/coherence.md) · mutual coherence / 互相干传播

### Scattering / 散射

[Open 3D fields](docs/open3d.md) · [Multilayer time-domain diffraction](docs/yee2d.md) · [Two-sided finite masks](docs/aperture_return.md)
三维非周期场、多层时域及双向薄屏。请分别核对求积、网格与时窗。


[Modal RCWA](docs/rcwa.md) · Unequal-width multilayer cells / 任意分段宽度多材料光栅

[Screen manufactured gratings and export Jones orders](docs/order_bank.md) · 光栅工艺、独立留出和整机复振幅

[Vector shell in Python](docs/vector_shell.md) · Angular material variations and coupled spherical modes / 球壳角向非均匀性与球模耦合

- [subcylinder](docs/subcylinder.md) · Cylinder above a substrate / 基底上方圆柱多极解
- [striplimit](docs/striplimit.md) · Finite-width TM field derivative / 有限宽度 TM 场导数
- [subfocus](docs/subfocus.md) · Coherent focus above a substrate / 基底上方相干线聚焦
- [angularpair](docs/angularpair.md) · Two-line angular response and crosstalk / 双谱线角响应与串扰
- [rayleighband](docs/rayleighband.md) · Spectral integration at diffraction cutoffs / 衍射截止处的光谱积分
- [substrate2d](docs/substrate2d.md) · 2D scatterers above a coated substrate / 镀膜基底上方二维散射
- [dimer](docs/dimer.md) · Coupled sphere multipoles / 双球耦合多极散射
- [spheroid](docs/spheroid.md) · Axial spheroid multipoles / 旋转椭球轴向多极散射
- [crossedgap](docs/crossedgap.md) · Audit propagating diffraction cascades / 周期光栅间距与端口误差
- [crossedports](docs/crossedports.md) · Bidirectional diffraction ports / 双向多级衍射端口
- [crossedlines](docs/crossedlines.md) · Spectral leakage in a finite receiver / 二维光栅谱线接收
- [crossedbeat](docs/crossedbeat.md) · Coherent grating exposure / 周期光栅拍频接收
- [crossed](docs/crossed.md) · Doubly periodic rectangular patterns / 双周期矩形图案
- [interfaceimage](docs/interfaceimage.md) · Substrate collection microscopy / 基底侧散射成像
- [conical](docs/conical.md) · Conical multilayer grating / 锥形入射多层条纹光栅
- [subvoxel](docs/subvoxel.md) · Small voxel bodies above a substrate / 基底上方三维体素散射
- [submie](docs/submie.md) · Sphere above a dielectric plane / 透明基底上方球体多极散射
- [interfacebody](docs/interfacebody.md) · Dipole feedback near a substrate / 基底附近的偶极反馈
- [miefocus](docs/miefocus.md) · Focused sphere multipoles / 聚焦球多极展开
- [voxfocus](docs/voxfocus.md) · Vector focus on finite 3D objects / 三维物体矢量聚焦照明
- [ellipsoid](docs/ellipsoid.md) · Triaxial low-frequency check / 三轴椭球低频对照
- [shellphase](docs/shellphase.md) · Phase-stepped sphere inversion / 相移反演核壳球
- [harmonic](docs/harmonic.md) · Oblique Bloch grid / 斜入射 Bloch 网格
- [ordertable](docs/ordertable.md) · Portable polarized diffraction orders / 可移植偏振衍射级表
- [linefocus](docs/linefocus.md) · Focused line scattering and heat / 线聚焦散射与吸收
- [shellimage](docs/shellimage.md) · Finite-aperture core-shell imaging / 有限孔径核壳球成像
- [shellgrid](docs/shellgrid.md) · Coated sphere voxel mixtures / 核壳球体素混合
- [strips](docs/strips.md) · Finite grating edge response / 有限光栅边缘效应
- [coatedsphere](docs/coatedsphere.md) · Concentric coated sphere / 同心核壳球
- [interferogram](docs/interferogram.md) · Finite-pixel coherent reference measurement / 有限像元相干参考光
- [scatterimage](docs/scatterimage.md) · Coherent scattering to pixels / 相干散射像元成像
- [vectororders](docs/vectororders.md) · Conical diffraction matrices / 锥形入射各级偏振矩阵
- [twobeam](docs/twobeam.md) · Coherent and partial two-beam heating / 双束部分相干吸收
- [open2d](docs/open2d.md) · Open-boundary TE/TM scattering and glass receivers / 二维开放散射与玻璃侧接收
- [cylinder](docs/cylinder.md) · Cylinder scattering by cylindrical harmonics / 介质圆柱柱谐波散射
- [yee3d](docs/yee3d.md) · Vector pulses, open absorbers and voxel loss / 三维脉冲、开放吸收层与逐格耗散
- [yee2d](docs/yee2d.md) · Periodic 2D Maxwell pulses with Lorentz dispersion / 二维周期洛伦兹色散时域求解
- [yee](docs/yee.md) · One-dimensional Yee pulse verification / 一维时域有限差分验证
- [orderbeam](docs/orderbeam.md) · Polarized diffraction orders and collection / 偏振衍射级与收集锥
- [solidangle](docs/solidangle.md) · Finite numerical aperture scattering / 有限数值孔径散射采集
- [voxeliter](docs/voxeliter.md) · Matrix-free iterative dipoles / 无矩阵迭代偶极子求解
- [spherecheck](docs/spherecheck.md) · Voxel sphere against Mie scattering / 体素球与米氏散射对照
- [stackcheck](docs/stackcheck.md) · Uniform grating limit against coherent films / 均匀光栅极限与相干膜系对照
- [collect](docs/collect.md) · diffraction-order collection / 衍射级次收集
- [lattice](docs/lattice.md) · vector square lattice / 方形晶格矢量衍射
- [nearfield](docs/nearfield.md) · external vector fields / 体素外部矢量场
- [grating](docs/grating.md) · periodic TE / TE 光栅
- [tm](docs/tm.md) · periodic TM / TM 光栅
- [convergence](docs/convergence.md) · compare grating grids / 光栅收敛检查
- [finite](docs/finite.md) · 2D TE/TM volume integral / 二维有限结构体积分
- [dipoles](docs/dipoles.md) · small spheres / 电偶极球簇
- [radialsphere](docs/radialsphere.md) · Radially graded sphere / 径向渐变球
- [mie](docs/mie.md) · single sphere / 单球多极散射
- [cubereceiver](docs/cubereceiver.md) · Finite coherent receiver for full cubes / 完整立方格远区相干接收
- [array_patch](docs/array_patch.md) · Finite patch and periodic absorption / 有限阵列与周期单元吸收
- [cubewave](docs/cubewave.md) · Galerkin scattering by complete cubes / 完整立方格体积分散射
- [voxel](docs/voxel.md) · 3D cubic dipoles / 三维立方偶极单元

### Modes and ports / 模式与端口

[Read two Touchstone .s2p files and connect their modes](docs/touchstone.md).
安装后用 touchstone 示例复算复数双端口级联和缺测频点。

- [rectband](docs/rectband.md) · Finite-band modal visibility / 有限谱宽模态可见度
- [rectphase](docs/rectphase.md) · Rectangular waveguide phase and delay / 矩形波导相位与延迟
- [rectbound](docs/rectbound.md) · Open-guide variational bounds / 开放波导变分界
- [crystalports](docs/crystalports.md) · Reverse incidence and biased returns / 晶体双向端口与偏置往返
- [jonesfit](docs/jonesfit.md) · Phase-stepped Jones estimation / 相移法恢复复 Jones 矩阵
- [fringes](docs/fringes.md) · Multicolor mirror displacement intervals / 多波长镜面位移区间
- [modeexposure](docs/modeexposure.md) · Moving mirror and fixed mode receiver / 运动镜面与固定模式接收
- [piston](docs/piston.md) · Signed moving mirror exposure / 带符号镜面运动曝光
- [phasefit](docs/phasefit.md) · Balanced phase-step inversion / 平衡相移反演
- [rectscan](docs/rectscan.md) · Balanced aperture interferometer / 开口平衡干涉仪
- [rectopen](docs/rectopen.md) · Flanged guide radiation and reception / 法兰波导收发
- [rectpupil](docs/rectpupil.md) · Prescribed aperture and matched pupil / 给定端面场与匹配入瞳
- [rectfacet](docs/rectfacet.md) · Vector rectangular guide facets / 矩形波导矢量端面
- [rectvector](docs/rectvector.md) · Fourier vector rectangle modes / 矩形芯矢量谐波模式
- [slabcircuit](docs/slabcircuit.md) · Radiation recoupling in cascaded slabs / 平板级联辐射回耦
- [slabopen](docs/slabopen.md) · Fixed-width guide discontinuity / 定厚平板突变辐射
- [guideopen](docs/guideopen.md) · Open transverse guide radiation / 开放横向导波辐射
- [guidegdd](docs/guidegdd.md) · Guided channel delay and dispersion / 导波通道延迟与色散
- [fibertol](docs/fibertol.md) · Fiber alignment tolerances / 光纤对准容差
- [guideheat](docs/guideheat.md) · Dissipative guide sections / 有损波导段焦耳热
- [portplane](docs/portplane.md) · Two-port reference-plane recovery / 双端口参考面位置辨识
- [portgauge](docs/portgauge.md) · Port phase consistency / 端口相位一致性
- [porttrack](docs/porttrack.md) · Mode assignment under complex field uncertainty / 复场误差下的端口追踪
- [vectortrack](docs/vectortrack.md) · Vector mode subspaces and group index / 矢量模子空间与群折射率
- [portmesh](docs/portmesh.md) · Staggered port field transfer / 交错网格端口传递
- [vectorlaunch](docs/vectorlaunch.md) · Vector mode launch / 全矢量模激励
- [vectorchannel](docs/vectorchannel.md) · Full-vector rectangular box modes / 矩形盒全矢量模式
- [polefit](docs/polefit.md) · Validated single-pole two-port response / 双端口单极点响应校验
- [guidebox](docs/guidebox.md) · [cascade benchmark / 串联验证](docs/guide_pair.md) · All propagating box channels / 全传播盒模与近场截断
- [guide2ds](docs/guide2ds.md) · Guided scattering matrix with width check / 导模散射矩阵与扩窗诊断
- [guide2d](docs/guide2d.md) · Finite slab-guide scattering / 有限平板波导段散射
- [modalport](docs/modalport.md) · Adjacent-plane modal flux / 相邻截面离散模通量
- [stack_modes](docs/stack_modes.md) · Guided multilayer poles and residues / 多层导模与留数
- [fdfdmode](docs/fdfdmode.md) · High-contrast stratified port modes / 高折射率反差分层端口导模
- [circuit](docs/circuit.md) · Connected multiport networks / 多端口连接求解
- [channelcheck](docs/channelcheck.md) · Channel mode mesh and window checks / 波导模式网格与窗口检验
- [bend](docs/bend.md) · Scalar beam propagation along changing channels / 纵向变化波导的标量光束传播
- [fiberlaunch](docs/fiberlaunch.md) · Focal field coupling to LP₀₁ / 焦面复场与光纤基模耦合
- [fiberspectrum](docs/fiberspectrum.md) · Finite-band fiber interference / 有限谱宽光纤干涉
- [fiberbounds](docs/fiberbounds.md) · Partially coherent modal power bounds / 部分相干光纤接收功率界
- [fiberbeat](docs/fiberbeat.md) · Coherent fiber modes at a finite receiver / 有限接收面的光纤模式拍频
- [fiberport](docs/fiberport.md) · Vector focus to fiber port projection / 矢量焦场与光纤端口投影
- [fiberband](docs/fiberband.md) · Temperature and fabrication cutoff bands / 温度与制造公差下的截止波段
- [fiberhigher](docs/fiberhigher.md) · Circular TE01 and TM01 cutoff / 圆光纤首对高阶模截止
- [fiberhe](docs/fiberhe.md) · Vector HE11 fiber mode / 光纤 HE11 矢量模
- [fiber](docs/fiber.md) · Step-index fiber fundamental mode / 阶跃光纤基模
- [portdelay](docs/portdelay.md) · Wigner–Smith delay eigenchannels / 维格纳–史密斯延迟本征通道
- [portfit](docs/portfit.md) · Scattering matrix fit and validation / 散射矩阵拟合与留出验证
- [spectralports](docs/spectralports.md) · Complex film response tables / 膜系复散射矩阵查表
- [portdata](docs/portdata.md) · Port reference planes and de-embedding / 端口参考面与去嵌入
- [aslab](docs/aslab.md) · Asymmetric slab modes and cutoff / 非对称平板导模与截止
- [launch](docs/launch.md) · Gaussian beam coupling to slab modes / 高斯束与平板导模耦合
- [ring](docs/ring.md) · single and add-drop resonators / 微环谐振器
- [radiation](docs/radiation.md) · continuous slab aperture spectrum / 平板孔径连续谱
- [facet](docs/facet.md) · slab facet matching / 波导端面匹配
- [bragg](docs/bragg.md) · Bragg envelope scattering / 布拉格光栅包络
- [taper](docs/taper.md) · forward slice propagation / 正向分段模式传播
- [modes](docs/modes.md) · TE and TM slab modes / 平板模式
- [dispersion](docs/dispersion.md) · slab group index / 平板群折射率
- [channel](docs/channel.md) · weak guidance / 弱导二维模式
- [coupling](docs/coupling.md) · alignment and overlap / 装调与重叠
- [coupler](docs/coupler.md) · symmetric directional coupling / 对称定向耦合
- [ports](docs/ports.md) · cascade a single mode per port / 单模端口级联
- [multiport](docs/multiport.md) · infer modal matrices / 多通道散射拟合
- [network](docs/network.md) · interpolate complex two-ports / 复双端口插值

[Prism gap optimization](docs/prism.md) connects a slab mode to
a lossy coating and checks withheld directions. 棱镜耦合示例区分波导
相位匹配角与考虑间隙误差后的最优吸收。

### Thermal interfaces / 热学接口

- [thermalloop](docs/thermalloop.md) · Thermo-optical branch stability / 光热平衡分支稳定性
- [pairtemp](docs/pairtemp.md) · Two-sphere thermal interaction / 双球稳态互热
- [oscillator_heat](docs/oblique.md#local-thermalization--局部转热比例) · Two local heat fractions / 双组振子局部转热比例
- [crystalheat](docs/crystalheat.md) · Coherent anisotropic deposition / 各向异性膜内相干热源
- [volumegrid](docs/volumegrid.md) · Conservative volumetric heat transfer / 三维体热源守恒映射
- [voxelheat](docs/voxelheat.md) · Voxel absorption and surface projection / 体素吸收与表面投影
- [phaseface](docs/phaseface.md) · Triangular phase screen and Fourier receivers / 三角相位面与傅里叶接收
- [wavefront](docs/wavefront.md) · reflected phase screen / 反射波前
- [cellheat](docs/cellheat.md) · 2D finite device absorption / 有限结构吸收
- [pupilheat](docs/pupilheat.md) · coherent layer absorption map / 相干膜系吸收分布
- [thermo](docs/thermo.md) · surface temperature and motion / 表面温度与位移

### Reflected probe / 反射探测

With both packages installed, `python examples/reflected_probe.py` transfers absorbed pupil power to a clamped plate and evaluates reflected path changes on 15 points. At four optical subdivisions per axis, halving the structural grid spacing changes the plane-removed RMS from 1.77 pm to 3.41 pm. This large relative change rules out using the fine result as an established engineering prediction. Inspect the [model assumptions](docs/wavefront.md).

在这个合成夹持薄片算例中，热源总功率不变，结构网格加密却使反射光程残差的均方根从 1.77 pm 变为 3.41 pm，尚不能据此给出可靠的工程预测。安装方法见下方两仓联算说明。

## Laboratory data / 光谱接入

[Register independent phase and supplier powers / 配准供应商功率与独立相位](docs/supplier_phase.md)

[Bound a detector lifetime](docs/step_decay.md) from three or more
equally spaced step readings with unknown gain and dark offset.
安装后以 step_decay 或 step_train 示例核对独立时基对寿命范围的影响。

[Check a two-color contrast](docs/color_report.md) under a common
reference drift with the installed color_report example.
双色明暗计数示例用精确风险分配和有理端点，基本功能仅需标准库。

After installation replay four synthetic instrument checks offline.

```sh
for name in drift_read ramp_dark port_report port_scan
do
    python -I -m os_photonics --python-example "$name" | python -I -m "os_photonics.$name"
done
```

* [Coating drift](docs/calibrate.md) allows stable calibration despite
  changes of two reference flats. Requires NumPy and SciPy.
* [Paired dark counts](docs/pupil_moments.md) bound a signed difference
  around 300 µW. Requires only the standard library.
* [Coherent ports](docs/port_measurements.md) exclude a single passive
  matrix matching the two observed drives. Requires NumPy.
* [Port scan](docs/port_measurements.md) checks a shared slope limit
  across two vacuum wavelengths. Requires NumPy.

四个合成示例分别复算基准片变化、双端暗场、单频与多频相干端口。最后一个示例
给出与假定无源频率变化上限矛盾的读数。可用 --python-guide 加模块名查阅约定。


Run `python examples/res2.py` for a [five-wavelength public ReS₂ measurement](docs/res2.md)
from Tomasz J. Antosiewicz ([Zenodo](https://doi.org/10.5281/zenodo.6205431),
CC BY 4.0, selected and reformatted). The 30° extract supplies six
Mueller elements. The code checks physical consistency without filling
missing entries. 已公开的六元数据缺少交叉块，且无独立误差界。可复算
不同假设所需的最小读数修正，不能据此判定本征偏振转换。

Run `python examples/partial_analyzer.py` for conditional analyzer and
total return bounds. At 600 nm the exact row is inconsistent under the
assumed normalization. With a hypothetical joint L2 radius 0.001, p input
and a +45° analyzer give 0.40163–0.48060 times the unpolarized return.
No absolute reflectance or measured instrument accuracy is supplied.

运行 `python examples/filter_stops.py` 可用另一篇[历史仪器读数](docs/paired.md)
核对迁移误差。另有合成反例区分逐行相容、联合相容与共同零点偏移。

Run `python examples/res2_holdout.py` for the
[preselected 45° test](https://github.com/JunLin615/os-photonics/issues/7#issuecomment-8216437342).
The 30° benchmark fails to cover four of five M21 readings even
allowing every frame ratio consistent with the training tolerance.
Only the two conditional relations are tested as predictions.
以 30° 约束两端偏振轴，检验同一公开数据集的 45° 留出读数。
训练残差并非仪器误差。六项联合相容性另允许各行重新选取振幅。

Use [bounded point spectra](docs/spectra.md) for hard power errors, shared
calibration and beam ratios. For a coherent return path with a known
lossless coupler, [bound transmission without inventing a phase](docs/power_feedback.md).
仅有功率时，按接收模式与相干条件选择模型。

[Deposition files / 沉积材料与厚度图](docs/deposition.md) link material samples and site thicknesses to process checks. 按实测或合成来源保留批次、原始数据摘要、材料和测点坐标。

Run `python examples/index_witness.py` for [index CSV, witness thickness and beam uncertainty](docs/oscfit.md). 合成折射率和见证片透射数据分别留出验证。

See [CSV import and missing channels](docs/spectra.md). 本地 CSV 导入支持仅有反射或透射的记录，保留原始文件摘要和不确定度。示例均为合成数据。

Use the [instrument band example](examples/instrument_band.py) for boxcar
averages in vacuum wavelength or wavenumber. The [ellipsometry reader](docs/ellipsometry_csv.md)
keeps the phase convention and missing channels. The [port measurement reader](docs/port_measurements.md)
maps complex incident and outgoing waves at declared reference planes.
For coating maps, [project deposition sites](docs/deposition.md) using
their illuminated areas and separate optical path differences.

光谱拟合可用仪器带宽平均。椭偏与复端口输入分别保留相位约定和参考面。
膜厚图投影到瞳面时需单独提供照明面积与外部光程差。

## Validation under new illumination / 新工况校验

Run `python examples/spectral_validation.py`. A separate Airy formula generates synthetic CSV files in a temporary directory. A single 600 nm record supports both 150 and 300 nm thicknesses. Neither 400 nm normal incidence nor 532 nm at 45° enters fitting. The resulting holdout scores distinguish the two candidates. On a fresh 1 W beam split between 40° and 50°, they predict 0.96377 and 0.87391 W transmitted. Directly using only the recorded spectrum at these angles leaves all power uncovered. This example assumes a known refractive index, no instrument blur and no noise draw. A synthetic sigma is used for scoring.

该算例独立生成合成 CSV，按整份文件分开拟合与留出。单条记录允许两个膜厚解。两个候选对新光束的透射功率预测相差约 0.090 W。只有记录的功率谱时，不能把 45° 的数值移到 40° 和 50°。示例使用已知折射率和理想仪器，未证明真实材料参数可唯一识别。

## Dichroic example / 二向色镜

Run `python examples/dichroic.py` after installation. Each JSON pair is [532 nm excitation leakage, 550–900 nm mean signal transmission]. The two bands each carry one watt. This synthetic eight-pair mirror uses lossless constant indices and a semi-infinite substrate. Equal s,p incident power, uniform power per degree over 40–50° and per nm over the signal band are modeling choices. This is a one-dimensional angular distribution. A real pupil needs its own directional and polarization weights.

| Design wavelength (nm) | Pump at 45° | Pump over 40–50° | Signal over 40–50° |
|---|---:|---:|---:|
|480|0.05855|0.06978|0.79551|
|490|0.03145|0.03612|0.77269|
|500|0.01991|0.02209|0.74810|

安装后运行上述脚本。输出按激发泄漏、信号透射排列。合成无损膜系使用 8 对高低折射率层和半无限基底，s、p 等功率，入射角及信号波长均匀加权。设计波长从 480 nm 增到 500 nm 可减少泄漏，也会降低信号透射。490 nm 方案的角度与波长中点网格从 8×100 加密至 16×200 后，两项变化约为 0.000063 和 0.000018。这是网格差，未包含材料色散、制造和测量误差。实际瞳面需要按光线方向和偏振重新赋权。设置 `summary=true` 可省略逐条光线的膜内场。

## Challenge an angular design / 更换角度样本复核设计

Run `python examples/robust_dichroic.py` for a separate synthetic study. Four eight-pair stacks use linearly tabulated dispersion and 50–110 nm process limits. Test nominal and correlated ±1% thickness. Require worst sampled 532 nm leakage ≤0.15 and mean discrete signal transmission ≥0.70 with equal weights per listed wavelength, angle and polarization. These illustrative requirements use a discrete source, unlike the uniform band integral above. The labels D480 to D510 refer to thickness scales derived from the index at 550 nm.

Choose D500 using 42°, 45° and 48° only. Challenge it on disjoint angles including 40° and 50°, with signal samples every 10 nm from 550 through 900. At 50°, p incidence and −1% thickness, D490 leaks 0.20349 despite passing screening. D500 leaks at most 0.10518 on this challenge set, with a minimum mean signal of 0.72857. D510 has only 0.00339 margin on the signal target. The tested points do not guarantee performance between samples.

脚本单独使用合成色散材料、两种偏振与整体膜厚 ±1% 偏差。不同离散波长、角度和偏振样本等权。筛选时先选 D500，再换一组不重叠的角度并增加波长样本。D490 在 50°、p 偏振和膜厚偏薄时漏光升至 20.35%，超过示例限值。D500 在这组条件下仍满足两项目标。该比较不代表连续区间保证或实测结果。

Run `python examples/witness_system.py` to carry all witness-compatible
D500 variants through a polarized cone. [Calibration and product evidence](docs/calibrate.md)
shows how separate low-index thickness errors can violate leakage or
throughput while the high-index witness still agrees.

运行上述脚本，将符合高折射率见证片数据的全部 D500 方案放入偏振光锥。
低折射率层厚度的两种偏差分别导致激发泄漏或信号通量不合格。

## Optional Physics exchange / 可选热学联算

Run `python examples/film_loads.py` with both packages for
[paired heat and force](docs/film_loads.md) from partial coherence.
共同相干度受吸热窗口约束时，力矩极值异号仍可能无法取零。

Before converting optical loss to heat, check time and depth coverage.
Both commands below run on the Photonics installation alone.

```sh
python -m os_photonics.substrate_depth < examples/substrate_depth.json
python examples/pulse_storage.py
```

The [first example](docs/oblique.md) separates
the deeper tail from absorption in the first 500 nm. The [pulse example](docs/polarpulse.md)
separates reversible storage from damping during a fixed shutter.
合成算例分别检查热网格覆盖和短曝光储能。先明确材料热化率，再转交热模型。

[Two-site calorimetry](docs/calorimetry.md) uses separate substitution
heaters and a held cooling reading to distinguish specimen heating,
mount heating and uncollected power. 双节点量热示例区分样品和支架发热，
用冷却读数独立复核。

With [OS Physics at c02eef5](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2) checked out alongside this repository, install both locally with `python -m pip install . ../os-physics` (Python 3.10+). Run `python examples/joint.py`. A synthetic opaque absorber deposits 1 W on a triangle. Two 0.1 W/K links to a 300 K bath set the temperatures of a separate, co-located lossless probe. Physical displacement is prescribed zero. Both models use the same bench origin and axes. The example checks watts, first moment, coverage, distances, bath power, interpolated temperatures and thermal changes in probe properties.

两仓分别安装后可运行上述单向联算。合成热源在三角网格上的节点功率为 0.625、0.375、0 W，两个采样点的温度为 306.25、305 K。探测膜只感受温度变化，未求机械位移、泵浦自热迭代或实际设备性能。独立光学计算不依赖 Physics。


## Spatial exchange / 空间误差

With both packages installed, run `python examples/spatial_heat.py`. Sample one periodic cell with synthetic peak electric amplitudes in V/m. Integrate absorption in a lossy film, collapse depth onto the front plane and map the integrated powers to two triangles. Refining the optical pixel quadrature from 1 to 8 subdivisions per axis leaves 1.402384 mW and the power centroid unchanged within rounding. The upper-right node changes from 0.43858 to 0.37944 mW. The diagonal crosses pixels, so integrating the nodal weight needs more resolution than integrating total power. The example verifies the independent shape function min(x/L,y/W). The finest value remains a numerical approximation.

两仓联算将单周期相干吸收分布投影到两个三角形。像素细分时总功率与质心稳定，右上节点功率却仍有变化。跨越三角形边界的像素需要进一步细分才能准确分配热源。算例单独核对节点形函数、投影距离及总功率，未模拟膜深温差。
For volumetric generation use [volumegrid](docs/volumegrid.md) and run
`python examples/volume_heat.py` with both packages installed. For the
synthetic two-layer absorber the depth moment predicts a 1.636 K rise.
A single receiver cell preserves watts but predicts 1.939 K. Two aligned
cells recover the reference. [Installed comparison](https://github.com/JunLin615/os-photonics/actions/runs/52531763622).

体吸收可用 volumegrid 传入热学规则网格。合成两层吸收体的解析温升约
1.636 K。单格接收功率守恒，却因深度偏移得到 1.939 K。对齐两格后
恢复参考值。此处仅验证合成连续介质模型。

For a pulsed source, [pulse feedback](docs/pulse_feedback.md) maps
integrated layer energies to thermal nodes and recomputes probe drift.
Run `python examples/pulse_drift.py`. 脉冲联算逐段复核光能与热能，
不解析单脉冲内的温度变化。

## Optional steady self-heating / 可选稳态自热迭代

After installing both packages run `python examples/self_heat.py`. The reusable API is `os_photonics.feedback.steady(case)` or `python -m os_photonics.feedback` with the same JSON on stdin. Use the example's input dictionary as a template. Point hits must lie on the specified bench surface within max_distance_m. Within valid_K use linear expansion and either constant index slopes or [temperature-dependent spectra](docs/materials.md). The substrate stays fixed. The linear network uses links in W/K with prescribed-temperature sinks. Supply all sources as incident rays. The solver assumes local thermalization and no shape change.

Convergence uses the maximum unrelaxed temperature difference. A small relaxation cannot hide an unresolved result. Inspect status, history, both temperature arrays, projection distances and heat balance. There is no stability or uniqueness guarantee. The synthetic opaque film is independently checked against 0.1 ΔT = 8 / (4 + (2 + 0.02 ΔT)²), giving ΔT ≈ 9.128643 K.

两仓联合安装后，可用上述脚本测试温度影响吸收、吸收反过来改变温度的稳态问题。线性热网络只含热导与恒温节点，所有光学损耗假设在膜面就地转热，基底和几何保持不变。膜层采用线性热膨胀和给定温区内的折射率、消光系数斜率或温度切片。检查迭代状态、未松弛残差与功率平衡。超过步数返回 unresolved，越出材料范围直接报错。未证明解的唯一性与动态稳定性。

For finite source areas run `python examples/area_heat.py`. The optional `footprints` output in [pupilheat](docs/pupilheat.md) lets Physics integrate the uniform power over each pixel rather than sample its center. 开启有限面积输出后，接收端按像素面积积分热源，仍需检验像素内部的功率密度近似。

For a volumetric loop, run `python examples/volume_feedback.py` with
both packages installed. [Temperature return](docs/volumegrid.md)
uses overlap fractions between the two grids. The example changes
only the extinction coefficient with temperature.

体热源反馈按交叠比例从热网格回读光学体素温度。示例中仅消光系数随温度
变化，保持几何不变，超过材料适用温度会报错。

## Development

The owner authorizes Dot and its assigned teams to choose their checks, review their work and merge their own focused PRs into `main` when Git permits. No coordinator sign-off or green advisory CI is required. Report known failures and respect enforced protections. External contributions receive maintainer review. Developers control technical formats and their versions. Formal release numbers, release tags and publication require separate authorization.

## 中文简介

OS Photonics 是面向智能体和工程软件的波动光学与计算电磁学引擎。目标是从材料、膜系和器件结构算出光场响应，结合实测数据校验，再把响应交给整机设计使用。

例如，一片在 45° 入射时达标的二向色镜，放到会聚光束里还能分开两个波段吗？[中文开发计划](PLAN.zh-CN.md)说明这个问题如何贯穿膜系设计、工艺约束和系统仿真。

已提供离线 Python 和 JSON 命令行入口，运行依赖 Node.js。上方示例使用合成材料，计划中仍有未实现的能力。

[云端任务书](CLOUD.md)包含两个项目的启动、分工和交接说明。Dot 和获授权的实施团队可以自主检验、自审并合并各自的 PR，无需等待协调者批准。正式发版需另行授权。


### Intermediate field strips / 中间面按需传播

For tilted finite paths pass `strip_columns=64` to aperture_tiles.solve,
stream or write. Run `python -I tests/aperture_strips.py` after installation.
Use stream to prepare each intermediate stop once and request final tiles
lazily. Close a partly consumed iterator to release temporary files. Every
observation needs all contributing source pixels. This trades repeated
local reads for bounded intermediate field memory. Two adjacent screened
boundaries may coexist on disk. Original illumination, masks, detector
output and one target tile still need memory. Use a private temporary
directory for sensitive data. For independent archive replay, write
recomputes intermediate stops per tile and accepts share_paths=True but
requires reuse=False.

倾斜有限孔径路径可按行分条暂存中间面，保留所有源点及原求和顺序。
stream 每面生成一次，提前结束需关闭迭代器。每个观测点重读源面，
速度受磁盘影响，临时目录需容纳相邻两面并保护私有数据。输入、掩膜、
探测结果和单块仍需内存。归档按块独立复算，可共享路径，不能再启用整面复用。

Split a large final observation into separate archives using
`aperture_tiles.write(...,tile_rows=[start,stop])`. Count tile rows from
zero, excluding stop. Keep the identical path, including key order, and
reuse setting for all files. Read across files with
`python -I -S examples/read_tiles.py a.zip b.zip --first 1 2 --shape 3 3`.
The window must be covered exactly once. archive_index counts files from
zero in argument order. Readers verify selected records and their path
digests against each trusted manifest.

按块行号的左闭右开区间分档，路径内容、键顺序及复用设置需相同。
可混读 archive/1 与 /2，所选窗口不能重复覆盖或缺块。仅校验选中记录、
相关路径和登记信息，仍需可信清单。

### External illumination and screen files / 外置光场与屏幕

Use `aperture_tiles.external` with open text files as in
`python -I tests/external_field.py`. Supply the path with plane metadata
only, source_shape=[rows,columns], strip_columns, tile_shape, illumination
and optionally screens={0:first_file,1:second_file}. Keys count gaps from
zero. Each file supplies one JSON object per line, in row order. A scalar
source strip might be `{"first":[0,0],"field":[[1,0],[0,1]]}`. Use ex
and ey together with field_unit_v_m in the metadata for vector sources.
A screen file supplies mask or jones in place of field. Supply exactly
strip_columns samples except at the right edge. No row nesting within a
strip. Keep each input open through iteration and close the iterator on
early exit. The temporary screened input and intermediate planes need disk.

输入文件和逐面屏幕均可单次顺序读取。每行记录从零开始的行列位置及一条
复数对或琼斯矩阵，右端允许短条。外置屏幕与同面的内置屏幕互斥。源文件、
路径和暂存文件须妥善保管，外置迭代器不会把原始数据自动写入复算档。

To preserve external files, call `field_archive.write(filename, **inputs)`
with the same inputs and a new ZIP name. Pass binary files for byte-exact
retention including line endings. Each iterable supplies physical JSONL
lines including separators. The writer copies those streams, propagates
from the saved bytes and adds one record per output tile. Keep the trusted
manifest, source and runtime details private as needed. Run
`python -I tests/field_archive.py` for a complete example.

专用格式 os-photonics/field-strips/1 保存源与屏幕原文，可用上述 read_tiles.py
独立读窗。用 `list(field_archive.replay(filename))` 逐块检查 matches，读取全流会
核对原文摘要并精确比较重算结果。选窗读取只校验选中输出与任务描述。
此格式用专用回放器，通用 archive.replay 不适用。中断时丢弃无清单的文件。

### Resume raw fields / 原始场跨机续算

Use the same inputs as field_archive.write. Run
`python -I tests/field_resume.py` to simulate moving a partial job.

```python
from os_photonics import field_resume
field_resume.prepare("run", **inputs)
print(field_resume.resume("run", limit=2))
# Copy the closed directory to a trusted worker with identical solver files.
print(field_resume.resume("run"))
field_resume.assemble("run", "complete.zip")
```

Copy inputs.zip and every committed .tile together after closing the writer.
Keep the original until replay succeeds. Resume checks the raw bytes,
solver file hashes and completed tile registration. It rebuilds upstream
planes once per nonempty batch and skips saved final windows. Use a
filesystem supporting hard links for atomic tile creation. Assemble into
a fresh file after remaining reaches zero. The manifest stores the
preparation environment and per-tile runtime indices. Floating results
can change between machines. Verify with field_archive.replay.

准备后可分次计算。暂停写入再复制原始输入包和所有 .tile，使用相同源码
和支持硬链接的文件系统。每批重新传播中间面，已保存末面不重算。
剩余为零后组装新 ZIP。清单保存准备环境及各块运行环境索引。跨机浮点
可能有差异，复算成功前保留原件。摘要只防误改，使用可信目录。

### Intermediate field checkpoints / 中间场断点

For long paths use `field_resume.resume("run",cache_planes=True,strip_limit=50)`
to compute up to 50 new intermediate strips per call. Omit strip_limit to
finish. The existing limit still counts new final tiles. Copy the closed
directory including .strip files and inputs.zip between workers. A strip
stores the unscreened field, its runtime and registration against the job,
source files and upstream plane values. Resume rereads the raw inputs,
reapplies screens and rebuilds temporary emission files in order. It skips
cached propagation. Budget disk for all saved strips and temporary files.
Use one writer and a trusted directory. The final ZIP includes upstream
runtime records for cached runs and replays from raw data. Keep original
jobs with their original solver installation.

开启 cache_planes 后按中间面逐条保存传播结果，strip_limit 限制新算条数。
连同原始输入、.strip 和 .tile 复制整个已关闭目录，保持求解器源码一致。
重读原文并重新施加屏幕，跳过已有条带的传播。仅剩余末面块数为零才完成。
运行 `python -I tests/field_planes.py` 验证同机不同进程间的两面接续、
错位和损坏拒绝及原始输入复算。跨硬件浮点一致性仍需单独验证。

### Split final tiles / 多机分块

Copy the same closed job to each worker. On copy i call
`field_resume.resume(copy,cache_planes=True,shard=[i,n])` with i from 0
to n−1. Row-major tile indices modulo n assign final windows only.
Check shard_remaining on each worker. remaining counts all missing
windows on that copy. After closing the copies use
`field_resume.collect(original,copies)` and assemble as above. Import
verifies registration and tile digests, skips exact duplicate results,
refuses conflicting ones and preserves already imported windows on error.
Workers may each complete missing intermediate strips. Their runtime
records stay with the final tiles. Use trusted inputs and one writer per copy.

复制已关闭任务，每份按末面行优先序号取模分工。每机检查 shard_remaining，
回收只导入末面和运行记录。中间面缺条各自补算。相同结果跳过，冲突拒绝，
此前导入的块保留。用 `python -I tests/field_workers.py` 本机复算，另加新目录
参数可写出独立的 7 条带断点。tests/field_worker_fixture 记录本次云端生成的
合成断点，异机 smoke 仅在求解器源码相同时续算，变更后应拒绝旧档。

### Replaying sheet currents and fabrication / 多膜电流与光栅制造复算

Run these installed examples with NumPy and SciPy. Use SciPy 1.14+
for the GMRES interface. For study or archive use each name as utility
and its example as arguments. In order_process the biased strip violates
the minimum width, so computed has an empty shortlist. The sheet_heat CLI
uses stack and returns the global residual and per-layer heat.

```sh
for name in sheet_heat order_process
do
    python -I -m os_photonics --python-example "$name" | python -I -m "os_photonics.$name"
done
```

安装后按上例运行。光栅示例偏差后最小线宽不合格，计算成功仍无入选设计。
多膜示例输出整体残差和各层热量。用 python -BI tests/process_installed.py
检查命令行、归档入口和同环境复算，移机后另查依赖和适用性。

### Compare fields on another installation / 跨环境逐场复算

Run the following from a matching checkout after installation.

```sh
python -BI -m os_photonics.field_archive tests/field_vector32.zip
python -BI -m os_photonics.field_archive tests/field_vector32.zip --tolerances '{"plane.ex":[1e-15,1e-12]}'
```

Use field_archive.replay(filename,tolerances={}) for the full audit.
Inspect matches (exact), same_sources, worker and replay_runtime independently
of within_tolerance. CLI exit 1 means at least one tile exceeded its rules.
Each reported channel accepts [absolute,relative] in saved units, applied
componentwise to real and imaginary parts. Use the larger of the absolute
limit and relative times the larger magnitude. Omitted channels, geometry
and diagnostics stay exact. The example tolerance only illustrates syntax.
A digest check requires a trusted manifest. No accuracy claim follows.

在另一安装上可按通道逐块比较，空规则表示精确复算。分列源文件、运行环境、
原值一致性、最大绝对差及路径。横向场按保存数值比较，须另看 field_unit_v_m。
容差按实虚分量分别判断，未给项、几何和诊断保持精确。命令示例仅说明语法。
合成测试档由 Python 3.12.14 生成，另在同机 Python 3.13.5 安装复算。运行
python -BI tests/field_audit.py 可检查容差、错位与退出路径。仅用可信归档。

A separate same-source Linux x86_64 check from Python 3.12.14 to
3.9.25 failed exact equality for nine real components across four field
channels. Flux and four detector quantities matched. See the
[reproduction and unchanged failure](https://github.com/JunLin615/os-photonics/issues/1990#issuecomment-8244885140).
同机同源码跨解释器精确复算仍有失败，保留原判据。通量与探测量逐值相同，
跨架构和实际误差原因尚未核实。

### Budgeted replay / 按读取预算复算

```python
from os_photonics import archive
schedule = archive.plan("cases.zip", max_bytes=10_000_000, max_rows=20)
if schedule["status"] != "planned":
    print(schedule.get("blocked", schedule.get("reason")))
for batch in schedule["batches"]:
    for row in archive.replay("cases.zip", batch=batch, atol=0, rtol=0):
        print(row["line"], row["outcome"], row["ok"])
```

The CLI equivalent is `python -BI -m os_photonics.archive plan cases.zip
--max-bytes 10000000 --max-rows 20`. Supply one returned batch object as
JSON to replay with --batch. Each batch counts the uncompressed manifest,
records and every repeated shared boundary read. Limits exclude central
directory, Python objects, solver memory, runtime and output. Plan uses
the trusted ZIP index without solving or validating payloads. Check for
blocked rows and no_record outcomes even when all available batches match.
Keep the original archive and plan together on each offline worker.

每批按清单和逐条解压读取的字节数统计，共用路径每次重读都计入。
不含目录、解析对象、求解内存、时间和输出。分批对象记录首末行号
（从 1 起，含两端）和清单摘要。分发同一可信原档和计划，逐行复算，
另查超预算、缺失记录和摘要提取失败。运行 python -BI tests/archive_plan.py。

### Find linked guides offline / 离线查阅关联说明

```sh
python -BI -m os_photonics --manual
python -BI -m os_photonics --find process_table.reheat
python -BI -m os_photonics --manual process_cells.md
```

Use coverage.manual(), coverage.manual(query="相干") or
coverage.manual("process_cells.md") in Python. Search returns a line count
and the first matching line number and excerpt per page. The file option
prints Markdown directly. Source tests and external links remain separate.
安装后无需 Node 即可检索所有随包 Markdown，按精确文件名读取专文。
匹配按行，行号从 1 开始。测试和外部链接需另取。

### Stream a field across archives / 大场跨档流式读出

```sh
python -IS examples/read_tiles.py a.zip b.zip --first 0 0 --shape 600 800 --stream --canonical
```

Use trusted archives. The standalone reader emits clipped rectangles
in archive order as JSON lines. Treat them as provisional until exit 0
and a final complete row. In Python exhaust stream() before accepting
the result. Exact signed corner counts detect gaps and overlaps even
when their areas cancel. Budget memory for the manifest, boundary, one
record, clipped field and outstanding corner counts. Optional canonical
mode ignores JSON object key order after verifying each original digest.
It preserves array order, numbers as serialized by Python, and the full
job descriptor including raw stream digests for field-strips/1.

逐块读出指定窗口，不在内存组装整幅场。各块携带原始位置和摘要。
仅当末行 complete 且程序正常退出才能确认完整。清单、边界、单块和
角点计数仍需内存。可选 --canonical 允许跨档对象键重排，仍区分数组顺序
及外置原文摘要。运行 python -BI tests/read_stream.py 验证。

### Page the field manifest / 分片场清单

Pass `page_size=512` to `field_archive.write` or `field_resume.assemble`
to store up to 512 tile summaries per hashed index member (field-strips/2).
Replay and examples/read_tiles.py scan one page at a time. Worker runtime
indices travel with the tile. The default remains field-strips/1.
ZIP directory, page descriptors, unique runtimes and coverage corners
still need memory. Consume the complete audit to verify all pages.

写档或多机合档时可给正整数 page_size，按块数分页并保留各块的执行环境索引。
复算与独立读窗均按页校验，旧档仍可读。ZIP 目录、页摘要、不同运行环境及
覆盖角点仍占内存。须读到末尾才能确认所有页。见 tests/field_archive.py 和
tests/field_workers.py。

### Streaming detector / 流式探测

```sh
echo '[{"id":"A","rows":[1.5,3],"columns":[3,4.25],"A_W":0.45}]' |
  python -IS examples/read_tiles.py a.zip b.zip --canonical --first 1 2 --shape 4 5 --detect -
```

Supply a JSON file or stdin. Contacts may overlap and are evaluated
independently. Use absolute cell-edge coordinates, so column i occupies
[i,i+1] with its stored sample at i+0.5 in these coordinates. The reader
integrates piecewise constant signed normal Poynting flux, preserving
backflow, and applies the stated responsivity. It adds rounded products
exactly and emits only after verifying complete coverage. Refine the
field pitch separately. This does not use the optional subpixel detector
quadrature. See tests/read_stream.py.

按整幅场的格边坐标给矩形触点，允许小数和重叠。格中心样本代表格内常量，
积分带符号法向通量并乘指定 A/W，不裁负值。逐格乘积舍入后精确累加，
覆盖完整才输出。未使用独立子像元求积，须另核场采样误差与响应度。

For a small window add `--seek` to read_tiles.py (Python seek=True in
read, stream or detect). The trusted field-strips/2 manifest counts and
hashed job geometry locate intersecting row-major pages. Skipped pages
are **unchecked**. Omit the flag to verify all page digests. Full tile
and source replay still requires field_archive.replay. Older formats
continue to scan their manifests.

小窗可用 --seek，按可信清单页计数和已校验任务的块行列定位。跳过的页
不校验，默认仍检查全部页摘要。完整原文与逐块复算另用 field_archive.replay。

### Resolve detector subpixels / 流式子像元探测

    job = aperture_tiles.detector_grid(path, pixels=[[0,0],[1,2]], A_W=.52)
    aperture_tiles.write("fine.zip", path=job["path"], tile_shape=[32,32])

Start with a calibrated vector path and a final detector. Save
job["channels"] as JSON for read_tiles.py --detect with first 0 0 and
job["shape"]. This recomputes the field on the detector lattice,
including inactive gaps. Only requested zero-based row,column pairs
contribute. Keep the original specification and use a separate archive
with fine=False to compare samples_per_axis against twice that count.
Each repeated pitch must span an integer number of active subcells.
Use modest contact lists as each tile scans all requested contacts.

末面探测器按有效区中点重算复场，保留倾斜坐标和死区，指定像元按行列从零编号。
细网格每轴加倍，另存 fine=False 作对照。重复节距须与子格整比。保留原始
探测器说明和触点列表。见 tests/field_pixels.py。

For arbitrary pitches use [write_pixels](docs/finite_aperture.md) for one sparse archive or detector_windows for separate files. 非整比多窗共档可用 write_pixels，见 tests/field_sparse.py。

    for job in aperture_tiles.detector_windows(path, pixels=[[0,0],[1,2]], A_W=.52):
        j,i = job["pixel"]
        aperture_tiles.write(f"fine-{j}-{i}.zip", path=job["path"], tile_shape=[3,3])

Use --detect separately on each archive with that job's channels and
local shape. The iterator computes the intermediate plane once. Save
the original path separately to reproduce those intermediate steps.
Dead gaps cost no samples. File count grows with selected pixel count.

非整比节距可用 detector_windows，逐像元以有效区中心重定位，沿用倾斜
坐标轴。中间面只算一次，原光路需单独保留。各档案从局部零点独立流读，
触点编号保留全局行列。档案数随所选像元数增长。
