# PLAN coverage / 功能覆盖

Search with `python -I -m os_photonics --coverage` or add a substring
such as `fiber` or `偏振`. Python modules are under os_photonics.
For kernel names use solve with task, guide and examples. Evidence paths
refer to the matching checkout. Run Python checks after installation with
`python -I tests/name.py` and Node checks with `node tests/name.cjs`.
Implemented applies to the operation in that row. Checks are synthetic
unless marked public. No device qualification follows from a match.

按行列出可调用操作。已实现仅限所列范围。部分表示还有可明确指出的功能缺口，
缺失行列出相邻能力，需外部数据的结论必须用对应来源单独验证。测试路径对应
当前仓库，安装后可按子串离线筛选。复算一致不能证明数值精度。


Run `python -I tests/coverage_entries.py` in a development installation to resolve kernel examples and Python callables. Option names follow a space. Resolution does not execute each calculation. 安装后检查入口与选项分隔，解析成功不代表物理验收。

| PLAN | State / 状态 | Entry / 入口 | Check / 判据 | Limits and next capability / 限制与下一功能 |
| --- | --- | --- | --- | --- |
| Stack / 分层介质 | implemented 已实现 | film, backside, oblique, delay | tests/film.cjs, tests/oblique.cjs, tests/delay.cjs | Match side, phase, coherence and polarization / 统一入射侧、相位、相干性和偏振，下一步做非平行背面相干叠加 |
| Material models / 材料色散 | implemented 已实现 | materials, oscfit | tests/materials.cjs, examples/index_witness.py | Fitted or supplied optical constants / 合成留出，待核多批实沉积材料温变 |
| Polarization and pulse / 偏振与脉冲 | partial 部分 | polarimetry, physicalfit, mueller, polarpulse, pmd | tests/polarimetry.cjs, tests/physicalfit.cjs, tests/mueller.cjs, tests/polarpulse.cjs, tests/pmd.cjs | Jones, Mueller and delay / 偏振测量与色散，待接整机跨频退偏标定 |
| Coherence and substrate / 基底与相干 | partial 部分 | walkoff, etalon, filmports, coherence | tests/walkoff.cjs, tests/filmports.cjs, tests/coherence.cjs | Parallel returns and two-sided drive / 平行返回与双面照明，待楔片有限孔径相干联算 |
| Continuous performance / 连续工况 | partial 部分 | bandbound, anglebound | tests/bandbound.cjs, tests/anglebound.cjs | Separate wavelength or angle enclosures / 谱角分别包络，待联合偏振和相位 |
| Reduced response / 降阶与复用 | partial 部分 | spectralports, network, portfit, circuit | tests/spectralports.cjs, tests/network.cjs, tests/portfit.cjs, tests/circuit.cjs | Sampled complex ports / 复端口与回路，待将全波截断、插值和系统误差分列传播 |
| Spectral phase / 相位工艺敏感性 | implemented 已实现 | delay method=local, film_phase.solve, phase_design.solve | tests/delayjet.cjs, tests/film_phase.py, tests/phase_design.py | Sampled power, phase, GD and GDD / 有损多层联合优化与量化留出，下一步做连续带内相位误差界 |
| Native coating / 原生膜表 | partial 部分 | optics_coating.solve | tests/optics_coating.py, examples/optics_splitter.py | OS Optics edf7a9e two paths / 实际追迹双支路，前向功率，不含相位与回返 |
| Native LC / 液晶复场 | partial 部分 | lc_exchange.mirror, lc_exchange.pack, lc_exchange.outgoing, waves carrier_uv, lc_exchange.subpixel | tests/lc_exchange.py, examples/lc_exchange.py, examples/lc_subpixel.py | OS Optics LC fa6ce19 / 斜入射复包络与三维指向矢子像元，局部柱光学，待补光学横向耦合 |
| Design / 制造设计 | implemented 已实现 | design, refine exchange, tolerance | examples/robust_dichroic.py, tests/design.cjs | Sampled constraints, local search / 离散约束，局部优化可能停滞，下一步做联合工艺约束下的全局候选界 |
| Batch / 双面工艺 | partial 部分 | deposition.import_batch, coating_files.run, coating_record.solve, coating_manifest.solve material_tables.drift and deposition.witnesses | examples/plate_lot.py, tests/deposition_files.py, tests/lot_process.py, examples/lot_process.py, tests/lot_witness.py | Paired witness and part drift / 见证片与成品膜厚及材料配对，待补背面与量产分布 |
| Lot / 逐件验收 | implemented 已实现 | coating_lot.solve, coating_manifest.solve, coating_manifest.supplement, lot_report.export_csv, lot_files.write | tests/coating_lot.py, tests/coating_manifest.py, tests/lot_gain.py, tests/lot_report.py, tests/lot_files.py | Raw CSV and shared gain / 逐件原文复算与共同倍率，连续漂移另见下行，下一步做跨批供应商交叉标定 |
| Material transfer / 材料与标定 | partial 部分 | coating_manifest.solve continuous.shared_rows and continuous.unit_weights and endpoint_groups and continuous.unit_references, detector_csv.transfer_gain | tests/lot_reference.py, tests/lot_deposition.py, tests/lot_shapes.py, tests/lot_blend.py, tests/lot_ranges.py, examples/lot_transfer.py, tests/lot_joint.py, tests/lot_endpoints.py, tests/lot_inverse.py | Inferred unit weights / 逐件反演未知混合，共用暗漂移，待联合未知端点 |
| Independent raw lot / 批次独立复核 | partial 部分 | lot_receiver.read, lot_receiver.compare | tests/lot_receiver.py | Matrix and meter replay / 正面膜功率、电流与端点计数，已核联合标定见证点，待证连续域极值 |
| Lot operating points / 批次端点读数 | implemented 已实现 | lot_report.export_csv view=operating | tests/lot_operating.py, examples/lot_process.py | Feasible count witnesses / 合格件数界对应的可行电流，非逐电流极值，下一步做逐件极值导出 |
| Follow-up measurements / 补测选择 | partial 部分 | lot_probes.plan, lot_probes.compare, coating_manifest.solve decision, lot_probes.decide | tests/lot_probes.py, tests/lot_profiles.py, tests/lot_decision.py | Cross-unit decisions / 预列方案按整批等级选补测，连续工艺见下一行，待接真实原始标定 |
| Continuous process / 连续工艺补测 | partial 部分 | processcover, processcover instruments, process_receiver.solve | tests/processcover.py, tests/process_meter.py, tests/process_receiver.py | Common raw calibration and receiver extrema / 原始暗场、增益和工艺联合外包络，独立核验见证点，待证任意膜系全局极值 |
| Inference / 多解 | implemented 已实现 | profile, jointfit, calibrate | examples/spectral_validation.py, tests/jointfit.cjs | Held spectra discriminate candidates only / 留出仅区分给定候选，下一步做连续候选域判别 |
| Receiver / 接收机 | partial 部分 | detector_csv.calibrate, coating_batch, coating_record.solve | tests/detector_csv.py, tests/receiver_holdout.py, tests/receiver_scale.py | Exact wavelength, signed angle, polarization. Missing response is unknown / 逐光线匹配，饱和与缺测分列，下一步做跨谱角联合标定 |
| Power only / 供应商功率谱 | partial 部分 | supplier_receiver | tests/supplier_receiver.py, tests/response_intervals.py, tests/converted_power.py | Incoherent s/p conversion, no phase / 非相干偏振转换，不能恢复相位，下一步做独立复相位输入与功率记录配对 |
| Validation / 实测 | external 需外部数据 | docs/res2.md, docs/paired.md | examples/res2_holdout.py, examples/filter_stops.py (public 公开) | Four of five M21 transfers fail. Need independent lot and instrument data / 需独立批次和仪器标定 |
| Beam / 整机光束 | implemented 已实现 | beam, response, cone, spectra.read_spectrum | examples/dichroic.py, examples/witness_system.py | No phase from power alone / 功率谱不能推断相位，下一步做联合谱角偏振误差传播 |
| Fields / 衍射聚焦 | implemented 已实现 | waves, focus, farfield, coherence, screens | tests/waves.cjs, tests/screens.py | Check sampling and periodic window / 检查采样及周期窗，下一步做非周期斜面双向衍射 |
| Nonperiodic aperture / 非周期孔径 | implemented 已实现 | finite_aperture.solve | tests/finite_aperture.py, tests/vector_aperture.py, tests/finite_pixels.py | Parallel planes, prescribed tangential fields / 平行面、给定切向场，下一步做双向有限源边界 |
| Oriented stops / 倾斜光阑 | partial 部分 | aperture_path.solve, aperture_sampling.solve | tests/aperture_path.py, tests/aperture_masks.py, tests/aperture_sampling.py | Scalar and Jones masks, finite one-way propagation / 任意取向单向续算，反射另见下行，下一步做多级遮挡 |
| Multiple reflections / 多面反散射 | partial 部分 | aperture_return.solve screen.angular_coating and screens[].coupling, radiation, aperture_patches.solve | tests/aperture_return.py, tests/aperture_coating.py, tests/angular_sheet.py, tests/nonlocal_sheet.py, tests/aperture_radiation.py, tests/aperture_patches.py | Open patches and two drives / 全对薄屏差场与双向复探测，待补边缘电流和非平面屏 |
| Registered camera / 图像面验收 | implemented 已实现 | aperture_camera.solve, aperture_camera.assess, camera_csv.parse | examples/image_project.py, tests/image_project.py, tests/read_image.py, tests/camera_csv.py, tests/camera_shared.py | Declared DN holdouts, true sensor data needed / 合成留出，实机需独立标定，下一步做真实留出数据接入 |
| Sensor heat / 探测面热源 | partial 部分 | camera_heat.convert, camera_heat.return_pose, camera_heat.return_surface, camera_heat.steady, camera_heat.return_surface blocker | examples/sensor_equilibrium.py, tests/camera_heat.py, tests/camera_subpixels.py, examples/image_heat.py, examples/camera_pose.py, examples/camera_shadow.py, tests/blocker.py | Blocker heat / 末程几何遮挡与挡体沉积，待补边缘衍射和反散射 |
| Deformed readout / 形变读数 | partial 部分 | camera_readout.extract, camera_readout.solve, camera_readout.solve instrument | tests/camera_readout.py, examples/deformed_readout.py, tests/camera_drift.py, examples/sensor_equilibrium.py, examples/return_camera.py, examples/read_thermal_camera.py | Thermal CSV scores / 固定屏多次反射，需独立标定与探测器回返 |
| Two arms / 双臂接收 | implemented 已实现 | aperture_fringe.solve, aperture_fringe.read | tests/aperture_fringe.py | Matched planes and frequency / 同频同面，逐像元交叉项，下一步做异频有限曝光 |
| Relay / 跨网格复场 | partial 部分 | field_relay.solve, field_coupler.solve, field_csv.solve, screen_power.solve | tests/registered_field.py, tests/relay_modes.py | Ideal magnification, retained flux, periodic extension opt-in / 理想倍率，裁切改变通量，扩窗需明确允许重复，下一步做实测成像传递 |
| Modal RCWA / 条纹本征模 | implemented 已实现 | rcwa.solve | tests/rcwa.py, tests/order_install.py | Unequal segments and internal fields / 任意分段多层，限面内入射，待补锥形耦合 |
| Time domain / 时域全波 | partial 部分 | yee, yee2d, yee2d layers | tests/yee.cjs, tests/yee2d.cjs, tests/rcwa.py, tests/yee_layers.py | Layered pulse and independent RCWA / 真空正入射多层分段，双偏振仍未决，待扩斜入射 |
| Frequency domain / 频域网格 | partial 部分 | harmonic, open2d, finite, open3d.solve probes, open3d.detect | tests/harmonic.cjs, tests/rcwa.py, tests/open2d.cjs, tests/finite.cjs, tests/open3d.py, tests/open3d_receiver.py, tests/open3d_detector.py | Open 2D and 3D / 无限三维 Yee 格点、完整立方格与外部近场，有限接收体共解，空间及弱回扰符号未决，待接热反馈 |
| Fabricated cells / 微纳工艺 | partial 部分 | order_process.solve, crossed widths_x_nm and widths_y_nm, order_domain.solve | tests/order_process.py, examples/grating_process.py, tests/order_etch.py, tests/order_domain.py | Continuous rectangular boundaries / 二维刻蚀与连续仿射线宽公差，待补连续光学范围 |
| Portable orders / 离线衍射级 | implemented 已实现 | ordertable, order_bank.solve include_layer_absorption, order_meter.read | tests/ordertable.cjs, tests/order_bank.py | Dispersive exact Jones nodes / 一维及双周期单元，缺失与未决分列，下一步做跨角相干接收 |
| Reduced orders / 复衍射谱降阶 | partial 部分 | order_spectrum.reduce, order_spectrum.read, order_spectrum.receive | tests/order_spectrum.py | Held matrix and new receiver wavelength / 固定外介质与角度，分列谐波和插值差，待接多角度与连续误差界 |
| Native grating / 原生衍射追迹 | partial 部分 | optics_grating.convert, optics_grating.budgets | tests/optics_grating.py, examples/optics_grating.py | OS Optics edf7a9e / 一维空气端口双侧分别追迹，逐层吸收，原生合同待支持交叉偏振和相位 |
| Grating / 周期全波 | implemented 已实现 | crossed, conical, ordertable, convergence | tests/convergence.cjs, tests/crossed.cjs | Check orders per refinement / 逐级次核对加密，下一步做有限光斑与逐级次接收联算 |
| Patch / 有限全波 | partial 部分 | array_patch, subvoxel, cubepolar.build, cubepolar.read_spectrum, cubepolar.read_beam, cubepolar.read_bank | tests/support_spectrum.py, tests/patch_bank.py, tests/array_patch.cjs | Zero gap for cubic dipoles, separate grid and feedback errors / 方块贴合限偶极近似，见 #1990，下一步做贴体积元近场 |
| Focused patch / 聚焦有限阵列 | partial 部分 | cubepolar.build, cubepolar.read_focus, cubepolar.check_focus, voxelheat, volumegrid | tests/patch_focus.py, tests/patch_focus_heat.py, tests/chromatic_focus.py, tests/focus_holdout.py | Total, empty, interference per receiver / 多谱线逐体元、逐接收机，支持 phase_program，待补相移标定误差 |
| Immersed multilayers / 浸没多层 | partial 部分 | stack_modes, array_patch support_layers, cubepolar.build, cubepolar.focus_far, cubepolar.focus_guided, focus_loss.solve | tests/focus_stack.py, tests/focus_slab.py, tests/stack_modes.py, tests/stack_asymmetric.py, tests/focus_loss.py | Lossy background and transparent poles / 有损单轴背景自洽耗尽，有限散射体仍限透明支撑，待接有损回返 |
| Focus far field / 聚焦远场 | partial 部分 | cubepolar.focus_far | tests/focus_far.py | Complex pupil and saved dipoles / 非均匀复入瞳，需保存偶极矩，下一步做分块远场接收 |
| Focus near field / 聚焦复近场 | partial 部分 | cubepolar.focus_near, cubepolar.focus_layer_heat, focus_loss.solve | tests/focus_near.py, tests/focus_glass.py, tests/focus_inside.py, tests/focus_magnetic.py, tests/focus_loss.py | E,H and local loss / 有损背景自洽热密度，含散射体时仍用弱吸收估计，待接联合耗尽 |
| Focus feedback / 聚焦热平衡 | partial 部分 | cubepolar.return_focus, cubepolar.steady_focus, cubepolar.curved_focus, cubepolar.curved_power, focus_solid.return_focus | tests/focus_temperature.py, examples/focus_feedback.py, tests/focus_support.py, tests/focus_curved.py, examples/focus_solid.py, examples/focus_bow_loop.py | Finite bent dipole support / 有限曲板非贴体位移，已接约束自热，待扩容与移动热边界 |
| Torque / 力矩 | partial 部分 | voxel, mie | benchmarks/graded_spin.py | #1110 sign unresolved, exclude from design / 旧判据 0/24，另有 2/10，不能用于设计，留给精度组做独立旋转对照 |
| Grid eigenmodes / 网格本征模 | implemented 已实现 | fdfdmode, vectorchannel | tests/fdfdmode.cjs, tests/vectorchannel.cjs | Stratified and boxed vector modes / 分层端口与有限盒本征模，下一步对照开放边界 |
| Modes / 开放导模 | partial 部分 | fiberport, fiber_lines.solve, fiber_trace.solve, fiber_path.solve, slab_path.solve, vector_path.solve | tests/fiber_path.py, tests/fiber_trace.py, tests/aperture_fiber.py, tests/vector_path.py | Straight fibers HE11, TE01, TM01. PEC is confined / 直纤固定轴，PEC 非开放导模，下一步做弯曲光纤高阶模 |
| Open hybrid / 开放矩形导模 | partial 部分 | open_path.solve, path_ports.solve | tests/open_path.py, tests/rectbound.cjs | Leading Ex or Ey, no PEC. Check basis and frequency steps / 分段追踪，待补高阶模简并 |
| Mode conversion / 模式转换 | partial 部分 | open_facet.solve | tests/open_facet.py | Scalar weak guidance, even-even radiation projection / 弱导双偶扇区，非矢量端口，下一步做全矢量辐射端口 |
| Vector junction / 矢量端面 | partial 部分 | hybrid_facet.solve | tests/hybrid_facet.py | Centered, one symmetry. Radiation unresolved under refinement / 居中单扇区，辐射未收敛，下一步做连续谱功率接收 |
| Offset junction / 错位端面 | partial 部分 | hybrid_facet.solve | tests/hybrid_offset.py | Full parity, port count unstable / 错位全扇区，通道数未决，下一步做加密时稳定子空间接收 |
| Degenerate facets / 简并端面 | partial 部分 | hybrid_facet.solve, hybrid_facet.drive, hybrid_band.solve, hybrid_band.solve retain and project_waves, port_receiver.heat | tests/hybrid_drive.py, tests/hybrid_band.py, tests/hybrid_crossing.py, tests/guide_retained.py, tests/guide_projection.py | Complex subspace projection / 变维复正交接收，固定参考面，秩不足或加密不稳仍未决，待接移动参考面 |
| Open cascade / 开放级联 | partial 部分 | hybrid_facet.solve layers | tests/hybrid_cascade.py | Projected continuum and decay, long path returns unresolved / 长距离回返待核 |
| Absorbing junction / 吸收端面 | partial 部分 | hybrid_facet.solve, hybrid_facet.drive, hybrid_heat.grid, hybrid_heat.band | tests/hybrid_spectrum.py, tests/hybrid_absorption.py, tests/hybrid_heat.py, examples/hybrid_heat.py, tests/hybrid_clad.py, examples/hybrid_clad.py | Finite cladding thermal window / 芯包层导热，窗外热量未映射，下一步做热窗外补域 |
| Bends / 弯曲导波 | partial 部分 | hybrid_bend.solve, hybrid_bend.sections | tests/hybrid_bend.py | Open sampled S-bends / 阶梯分段，平面轨迹见下行，下一步做空间曲线 |
| Bend heat / 弯曲热源 | partial 部分 | hybrid_heat.assemble | tests/hybrid_assemble.py, examples/bend_heat.py | Common bench grid / 错位分段共同热网格，混合材料需另给，下一步做异质导热映射 |
| Curved sections / 法向截面 | partial 部分 | hybrid_bend.normal_sections | tests/hybrid_normal.py | Planar cubic Hermite / 平面曲线法向等宽，仍需分段加密，下一步做三维法向截面 |
| Twisted guides / 扭转波导 | partial 部分 | hybrid_facet.solve, hybrid_bend.solve | tests/hybrid_twist.py | Fixed projection twist / 端口数未决，待核扭转多模接收 |
| Rotated heat / 旋转热网格 | partial 部分 | hybrid_heat.assemble | tests/hybrid_rotated_heat.py | Polygon overlap / 横向多边形交叠，轴向积分见 #1990，下一步做任意轴旋转 |
| Guide feedback / 波导热反馈 | partial 部分 | hybrid_heat.return_band, hybrid_heat.steady materials[].clad and transverse=True, hybrid_loop.solve transverse=True mechanics.clip=True laws[].clad | examples/bend_heat.py, examples/guide_equilibrium.py, tests/guide_local.py, tests/guide_mask.py, tests/guide_gradient.py, tests/guide_column_motion.py, tests/guide_clad_motion.py | Column strain and temperature / 芯区和有限包层逐列温变与局部光弹共解，分段共用几何，待补局部边界翘曲 |
| Guide materials / 导波材料 | partial 部分 | hybrid_band.solve, hybrid_heat.return_band | tests/hybrid_materials.py | Temperature spectra / 芯区及包层温变表，待补有损外部端口 |
| Guide expansion / 波导热膨胀 | partial 部分 | hybrid_heat.return_band, hybrid_heat.steady | tests/hybrid_expansion.py, examples/guide_equilibrium.py | Free expansion / 给定自由膨胀，未求约束应力，下一步做局部膨胀与夹持联算 |
| Guide mechanics / 波导应变光学 | partial 部分 | hybrid_mechanics.solve, hybrid_heat.assemble, hybrid_facet.drive | tests/hybrid_mechanics.py, tests/guide_shear.py | Full directional tensor / 纵横光弹耦合，损耗仍为标量，下一步做各向异性耗散 |
| Solid guide / 导波固体联算 | partial 部分 | hybrid_solid.project, hybrid_solid.return_band, hybrid_solid.slices, hybrid_loop.solve axial_slices | examples/guide_solid.py, tests/guide_overlap.py, tests/guide_warp.py, tests/guide_pattern_motion.py | Masked cores with clip=True / 非矩形芯区统一截面移动，待补局部翘曲与高阶单元 |
| Constrained feedback / 约束自热 | partial 部分 | hybrid_heat.steady mechanics, hybrid_solid.thermal_return | examples/guide_clamp_loop.py | Fixed thermal grid / 固定热网格，形变后热边界未更新，下一步做随动热边界 |
| Coupled archive / 联算归档 | implemented 已实现 | hybrid_loop.solve, examples/read_guide_loop.py --audit | tests/guide_loop_archive.py, tests/guide_local.py | Independent residual and heat audit / 约束联算需存上轮热格，待核热传导方程 |
| Portable heat / 独立热源 | implemented 已实现 | port_receiver.heat | tests/read_guide_heat.py | Saved section matrices / 需完整体积分矩阵，旋转网格需另配准，下一步做跨网格热源独立读回 |
| Fiber fields / 纤内复场 | implemented 已实现 | fiber_trace.solve, fiber_lines.solve, examples/read_fiber.py | tests/fiber_lines.py, tests/read_fiber.py, tests/tilted_fiber.py | Fixed guided subset, prescribed traces / 给定端面场，限指定导模，下一步做实测近场与模式匹配 |
| Ports / 多端口 | implemented 已实现 | path_ports.solve, touchstone.solve, touchstone.export_snp, port_receiver.solve | tests/path_ports.py, tests/touchstone_fixture.py | Exact frequencies, W or W/m / 缺频不插值，瓦和瓦每米分开，下一步做带证据频率插值 |
| Exchange / 热学交换 | partial 部分 | voxelheat, volumegrid, feedback.steady, pupilheat | examples/joint.py, examples/receiver_exchange.py, examples/volume_heat.py, tests/voxelheat.cjs | OS Physics required for coupled runs. Bench m, integrated W / 核对坐标、功率、质心及覆盖，见 #7，下一步做跨引擎动态场反馈 |
| Local access / 离线批量 | implemented 已实现 | solve_iter, archive.write, archive.read, archive.replay, study.replay | tests/archive.py, examples/workflow_archive.py | Trusted ZIP, manifest and one case in memory / 可信归档，清单和单例需放入内存，下一步做按字段分块复算 |
| Project replay / 项目环境 | partial 部分 | archive.write, project.compare | tests/project.py | Optional native binary hashes / 提交自报，可核对原生包，需另存构建参数，下一步做构建参数自动核对 |
| Field windows / 大场分块 | partial 部分 | aperture_tiles.solve, aperture_tiles.stream, aperture_tiles.write, archive.read, aperture_tiles.external, field_archive.write, field_archive.replay, field_resume.prepare, field_resume.resume, field_resume.assemble | tests/aperture_tiles.py, tests/aperture_strips.py, tests/external_field.py, tests/field_archive.py, tests/field_resume.py | Raw checkpoints / 同源码复制目录续算，待跨硬件验证和中间面续算 |
| External field windows / 独立读窗 | implemented 已实现 | examples/read_tiles.py, aperture_tiles.write tile_rows | tests/read_tiles.py | Cross-file archive/1 and /2 / 跨档要求相同序列化路径，仅校验所选窗口，下一步做多档路径语义比对 |
