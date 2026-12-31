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

| PLAN | State / 状态 | Entry / 入口 | Check / 判据 | Limits and inputs / 限制与数据 |
| --- | --- | --- | --- | --- |
| Stack / 分层介质 | implemented 已实现 | film, backside, oblique, delay | tests/film.cjs, tests/oblique.cjs, tests/delay.cjs | Match side, phase, coherence and polarization / 统一入射侧、相位、相干性和偏振 |
| Design / 制造设计 | implemented 已实现 | design, refine, exchange, tolerance | examples/robust_dichroic.py, tests/design.cjs | Sampled constraints, local search / 离散约束，局部优化可能停滞 |
| Batch / 双面工艺 | partial 部分 | deposition.import_batch, coating_files.run, coating_record.solve, coating_manifest.solve material_tables.drift | examples/plate_lot.py, tests/deposition_files.py, tests/lot_process.py, examples/lot_process.py | Paired thickness and index scenarios / 指定厚度和材料漂移情形，见证片固定，非量产良率 |
| Lot / 逐件验收 | implemented 已实现 | coating_lot.solve, coating_manifest.solve, coating_manifest.supplement, lot_report.export_csv, lot_files.write | tests/coating_lot.py, tests/coating_manifest.py, tests/lot_gain.py, tests/lot_report.py, tests/lot_files.py | Raw CSV and shared gain / 逐件原文复算与共同倍率，连续漂移另见下行 |
| Material transfer / 材料与标定 | partial 部分 | coating_manifest.solve continuous.shared_rows, detector_csv.transfer_gain | tests/lot_reference.py, tests/lot_deposition.py, tests/lot_shapes.py, tests/lot_blend.py, tests/lot_ranges.py, examples/lot_transfer.py, tests/lot_joint.py | Multiple shapes and shared rows / 跨曝光共用标定，限小批，跨谱形端点仍独立 |
| Lot operating points / 批次端点读数 | implemented 已实现 | lot_report.export_csv view=operating | tests/lot_operating.py, examples/lot_process.py | Feasible count witnesses / 合格件数界对应的可行电流，非逐电流极值 |
| Follow-up measurements / 补测选择 | partial 部分 | lot_probes.plan, lot_probes.compare | tests/lot_probes.py, tests/lot_profiles.py | Nonuniform spectral-angular weights and greedy probe sets / 非均匀谱角与联合补测，未保证选点全局最优 |
| Inference / 多解 | implemented 已实现 | profile, jointfit, calibrate | examples/spectral_validation.py, tests/jointfit.cjs | Held spectra discriminate candidates only / 留出仅区分给定候选 |
| Receiver / 接收机 | partial 部分 | detector_csv.calibrate, coating_batch, coating_record.solve | tests/detector_csv.py, tests/receiver_holdout.py, tests/receiver_scale.py | Exact wavelength, signed angle, polarization. Missing response is unknown / 逐光线匹配，饱和与缺测分列 |
| Power only / 供应商功率谱 | partial 部分 | supplier_receiver | tests/supplier_receiver.py, tests/response_intervals.py, tests/converted_power.py | Incoherent s/p conversion, no phase / 非相干偏振转换，不能恢复相位 |
| Validation / 实测 | external 需外部数据 | docs/res2.md, docs/paired.md | examples/res2_holdout.py, examples/filter_stops.py (public 公开) | Four of five M21 transfers fail. Need independent lot and instrument data / 需独立批次和仪器标定 |
| Beam / 整机光束 | implemented 已实现 | beam, response, cone, spectra | examples/dichroic.py, examples/witness_system.py | No phase from power alone / 功率谱不能推断相位 |
| Fields / 衍射聚焦 | implemented 已实现 | waves, focus, farfield, coherence, screens | tests/waves.cjs, tests/screens.py | Check sampling and periodic window / 检查采样及周期窗 |
| Nonperiodic aperture / 非周期孔径 | implemented 已实现 | finite_aperture.solve | tests/finite_aperture.py, tests/vector_aperture.py, tests/finite_pixels.py | Parallel planes, prescribed tangential fields / 平行面、给定切向场 |
| Oriented stops / 倾斜光阑 | partial 部分 | aperture_path.solve, aperture_sampling.solve | tests/aperture_path.py, tests/aperture_masks.py, tests/aperture_sampling.py | Scalar and Jones masks, finite one-way propagation / 任意取向单向续算，反射另见下行 |
| Multiple reflections / 多面反散射 | partial 部分 | aperture_return.solve screen.angular_coating | tests/aperture_return.py, tests/aperture_coating.py, tests/angular_sheet.py | Two-sided propagating spectra / 倾斜角谱膜反射，未计倏逝及全空间功率 |
| Registered camera / 图像面验收 | implemented 已实现 | aperture_camera.solve, aperture_camera.assess, camera_csv.parse | examples/image_project.py, tests/image_project.py, tests/read_image.py, tests/camera_csv.py, tests/camera_shared.py | Declared DN holdouts, true sensor data needed / 合成留出，实机需独立标定 |
| Sensor heat / 探测面热源 | partial 部分 | camera_heat.convert, camera_heat.return_pose, camera_heat.return_surface, camera_heat.steady | examples/sensor_equilibrium.py, tests/camera_heat.py, tests/camera_subpixels.py, examples/image_heat.py, examples/camera_pose.py, examples/camera_shadow.py | Last-gap triangle shadows / 末程几何遮挡，未计边缘衍射及挡体发热 |
| Deformed readout / 形变读数 | partial 部分 | camera_readout.extract, camera_readout.solve | tests/camera_readout.py, examples/deformed_readout.py, tests/camera_drift.py, examples/sensor_equilibrium.py | Thermal and areal gain slopes / 温度和面积应变增益，暗场固定，需独立标定 |
| Two arms / 双臂接收 | implemented 已实现 | aperture_fringe.solve, aperture_fringe.read | tests/aperture_fringe.py | Matched planes and frequency / 同频同面，逐像元交叉项 |
| Relay / 跨网格复场 | partial 部分 | field_relay.solve, field_coupler.solve, field_csv.solve, screen_power.solve | tests/registered_field.py, tests/relay_modes.py | Ideal magnification, retained flux, periodic extension opt-in / 理想倍率，裁切改变通量，扩窗需明确允许重复 |
| Grating / 周期全波 | implemented 已实现 | crossed, conical, ordertable, convergence | tests/convergence.cjs, tests/crossed.cjs | Check orders per refinement / 逐级次核对加密 |
| Patch / 有限全波 | partial 部分 | array_patch, subvoxel, cubepolar.build, cubepolar.read_spectrum, cubepolar.read_beam, cubepolar.read_bank | tests/support_spectrum.py, tests/patch_bank.py, tests/array_patch.cjs | Zero gap for cubic dipoles, separate grid and feedback errors / 方块贴合限偶极近似，见 #1990 |
| Focused patch / 聚焦有限阵列 | partial 部分 | cubepolar.build, cubepolar.read_focus, cubepolar.check_focus, voxelheat, volumegrid | tests/patch_focus.py, tests/patch_focus_heat.py, tests/chromatic_focus.py, tests/focus_holdout.py | Total, empty, interference per receiver / 多谱线逐体元、逐接收机，待补通道独立相移 |
| Immersed multilayers / 浸没多层 | partial 部分 | array_patch support_layers, cubepolar.build, cubepolar.focus_far | tests/focus_stack.py | Lossless immersion / 透明浸没与背反，未计空气中高折射率板导模 |
| Focus far field / 聚焦远场 | partial 部分 | cubepolar.focus_far | tests/focus_far.py | Complex pupil and saved dipoles / 非均匀复入瞳，需保存偶极矩 |
| Focus near field / 聚焦复近场 | partial 部分 | cubepolar.focus_near | tests/focus_near.py, tests/focus_glass.py, tests/focus_inside.py | Electric fields through transparent layers / 透明层内外复电场，待补局部磁场与通量 |
| Focus feedback / 聚焦热平衡 | partial 部分 | cubepolar.return_focus, cubepolar.steady_focus | tests/focus_temperature.py, examples/focus_feedback.py, tests/focus_support.py | Temperature and uniaxial substrate strain / 热形变与光弹，前面固定，待补基底弯曲 |
| Torque / 力矩 | partial 部分 | voxel, mie | benchmarks/graded_spin.py | #1110 sign unresolved, exclude from design / 旧判据 0/24，另有 2/10，不能用于设计 |
| Modes / 开放导模 | partial 部分 | fiberport, fiber_lines.solve, fiber_trace.solve, fiber_path.solve, slab_path.solve, vector_path.solve | tests/fiber_path.py, tests/fiber_trace.py, tests/aperture_fiber.py, tests/vector_path.py | Straight fibers HE11, TE01, TM01. PEC is confined / 直纤固定轴，PEC 非开放导模 |
| Open hybrid / 开放矩形导模 | partial 部分 | open_path.solve, path_ports.solve | tests/open_path.py, tests/rectbound.cjs | Leading Ex or Ey, no PEC. Check basis and frequency steps / 分段追踪，待补高阶模简并 |
| Mode conversion / 模式转换 | partial 部分 | open_facet.solve | tests/open_facet.py | Scalar weak guidance, even-even radiation projection / 弱导双偶扇区，非矢量端口 |
| Vector junction / 矢量端面 | partial 部分 | hybrid_facet.solve | tests/hybrid_facet.py | Centered, one symmetry. Radiation unresolved under refinement / 居中单扇区，辐射未收敛 |
| Offset junction / 错位端面 | partial 部分 | hybrid_facet.solve | tests/hybrid_offset.py | Full parity, port count unstable / 错位全扇区，通道数未决 |
| Degenerate facets / 简并端面 | partial 部分 | hybrid_facet.solve, hybrid_facet.drive, hybrid_band.solve | tests/hybrid_drive.py, tests/hybrid_band.py, tests/hybrid_crossing.py | Optional branch assignment / 允许重排和简并拆合，端口数变化仍未决 |
| Open cascade / 开放级联 | partial 部分 | hybrid_facet.solve layers | tests/hybrid_cascade.py | Projected continuum and decay, long path returns unresolved / 长距离回返待核 |
| Absorbing junction / 吸收端面 | partial 部分 | hybrid_facet.solve, hybrid_facet.drive, hybrid_heat.grid, hybrid_heat.band | tests/hybrid_spectrum.py, tests/hybrid_absorption.py, tests/hybrid_heat.py, examples/hybrid_heat.py, tests/hybrid_clad.py, examples/hybrid_clad.py | Finite cladding thermal window / 芯包层导热，窗外热量未映射 |
| Bends / 弯曲导波 | partial 部分 | hybrid_bend.solve, hybrid_bend.sections | tests/hybrid_bend.py | Open sampled S-bends / 阶梯分段，平面轨迹见下行 |
| Bend heat / 弯曲热源 | partial 部分 | hybrid_heat.assemble | tests/hybrid_assemble.py, examples/bend_heat.py | Common bench grid / 错位分段共同热网格，混合材料需另给 |
| Curved sections / 法向截面 | partial 部分 | hybrid_bend.normal_sections | tests/hybrid_normal.py | Planar cubic Hermite / 平面曲线法向等宽，仍需分段加密 |
| Twisted guides / 扭转波导 | partial 部分 | hybrid_facet.solve, hybrid_bend.solve | tests/hybrid_twist.py | Fixed projection twist / 端口数未决，待接热源 |
| Rotated heat / 旋转热网格 | partial 部分 | hybrid_heat.assemble | tests/hybrid_rotated_heat.py | Polygon overlap / 横向多边形交叠，轴向积分见 #1990 |
| Guide feedback / 波导热反馈 | partial 部分 | hybrid_heat.return_band, hybrid_heat.steady | examples/bend_heat.py, examples/guide_equilibrium.py | Section means / 芯区均温，包层温度固定 |
| Guide materials / 导波材料 | partial 部分 | hybrid_band.solve, hybrid_heat.return_band | tests/hybrid_materials.py | Temperature spectra / 芯区温变表，外部导模需无损 |
| Guide expansion / 波导热膨胀 | partial 部分 | hybrid_heat.return_band, hybrid_heat.steady | tests/hybrid_expansion.py, examples/guide_equilibrium.py | Free expansion / 给定自由膨胀，未求约束应力 |
| Guide mechanics / 波导应变光学 | partial 部分 | hybrid_mechanics.solve, hybrid_heat.assemble | tests/hybrid_mechanics.py | Prescribed faces and transverse photoelastic block / 给定位移和光弹表，待接空间场及纵横耦合 |
| Solid guide / 导波固体联算 | partial 部分 | hybrid_solid.project, hybrid_solid.return_band | examples/guide_solid.py, tests/guide_overlap.py | Linear host intersections / 线性宿主单元裁剪，待补二阶与翘曲 |
| Constrained feedback / 约束自热 | partial 部分 | hybrid_heat.steady mechanics, hybrid_solid.thermal_return | examples/guide_clamp_loop.py | Fixed thermal grid / 固定热网格，形变后热边界未更新 |
| Coupled archive / 联算归档 | implemented 已实现 | hybrid_loop.solve, examples/read_guide_loop.py | tests/guide_loop_archive.py | Trusted converged state / 可信收敛档案，复算需 Physics |
| Portable heat / 独立热源 | implemented 已实现 | port_receiver.heat | tests/read_guide_heat.py | Saved section matrices / 需完整体积分矩阵，旋转网格需另配准 |
| Fiber fields / 纤内复场 | implemented 已实现 | fiber_trace.solve, fiber_lines.solve, examples/read_fiber.py | tests/fiber_lines.py, tests/read_fiber.py, tests/tilted_fiber.py | Fixed guided subset, prescribed traces / 给定端面场，限指定导模 |
| Ports / 多端口 | implemented 已实现 | path_ports.solve, touchstone.solve, touchstone.export_snp, port_receiver.solve | tests/path_ports.py, tests/touchstone_fixture.py | Exact frequencies, W or W/m / 缺频不插值，瓦和瓦每米分开 |
| Exchange / 热学交换 | partial 部分 | voxelheat, volumegrid, feedback.steady, pupilheat | examples/joint.py, examples/receiver_exchange.py, examples/volume_heat.py, tests/voxelheat.cjs | OS Physics required for coupled runs. Bench m, integrated W / 核对坐标、功率、质心及覆盖，见 #7 |
| Local access / 离线批量 | implemented 已实现 | solve_iter, archive.write, archive.read, archive.replay, study.replay | tests/archive.py, examples/workflow_archive.py | Trusted ZIP, manifest and one case in memory / 可信归档，清单和单例需放入内存 |
| Project replay / 项目环境 | partial 部分 | archive.write, project.compare | tests/project.py | Optional native binary hashes / 提交自报，可核对原生包，需另存构建参数 |
| Field windows / 大场分块 | partial 部分 | aperture_tiles.solve, aperture_tiles.stream, aperture_tiles.write, archive.read | tests/aperture_tiles.py, tests/aperture_strips.py | Disk strips and archive/2 / 中间面按条暂存，输入掩膜仍需内存 |
| External field windows / 独立读窗 | implemented 已实现 | examples/read_tiles.py | tests/read_tiles.py | Trusted archive/1 and /2 / 可信清单，仅校验所选窗口 |
