# Sliding guides with distributed inertia / 分布惯性与滑移导波

Install OS Photonics, NumPy, SciPy, Shapely and OS Physics. From outside the checkout
use the installed module. For other Physics revisions replace `physics_source` with
the revision actually installed. Physics is called locally. This synthetic example
uses OS Physics e9cf20f7f88c7a686d5ab54d9f195a32586a1c78.

安装上述依赖后在仓外运行。合成示例的 Physics 来源是指定提交，其他安装请改成所用版本。
仅调用本地求解器。输入输出采用 JSON，Python 可调用 `solve(**example())`。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -BI -c 'import json, os_photonics.hybrid_inertia as m; print(json.dumps(m.example()))' > guide.json
python -BI -m os_photonics.hybrid_inertia < guide.json > result.json
```

## Forces and heat / 力与热

Use [impact](hybrid_impact.md) inputs, replacing normal_mount by axial. Each
disconnected block along +z has its own mass_kg, x_m, velocity_m_s, zero-based
thermal cell in cells, force_N_K and interval normal_N. Set symmetric positive
semidefinite stiffness_N_m and damping_Ns_m matrices, scalar neutral_K and
loss_s_m. The transverse carriage retains one coordinate. `advance` can
be called separately with the initial free gaps and their matrix of derivatives
gap_slopes. It uses midpoint inertia. The contact gradient integrates unilateral
node loads by Simpson's rule and corrects the component parallel to the gap
increment to match the change of condensed elastic energy. The uncorrected
compressions set friction bounds and compressive loss. An unresolved momentum
or contact solve stops the run.

沿 +z 每个分体各有质量、轴向位移、速度、热格索引（从零起）、温度载荷系数和每段法向力。
刚度、阻尼矩阵对称半正定，横向仍为单自由度。独立 advance 接受初始自由间隙与导数矩阵。
中点积分配合单边节点反力的辛普森平均，沿间隙增量修正接触功，使之匹配凝聚弹性能变化。
摩擦限值与冲击损耗使用修正前的压紧力。动量或接触未决时停止。

Both axial and transverse thermal drives b(T−T0) use interval-start cell temperatures.
The cell receives −bT Δx J and the ledger includes bT0 Δx J in reference_change_J.
After OS Physics evolution and transverse advection, reload recomputes the P1
contact potential at the new offsets with the old temperature field. Its change
from the predicted normal endpoint is geometry_work_J, supplied by an ideal
external positioning mechanism. At fixed new geometry, the potential change due
to the updated temperature is paid back by a common temperature correction on
the two planes adjoining each stop. The capacity-weighted exchange is iterated
up to ten times to contact_tolerance_J. Use reload.temperature_K for the final
temperature and transport.temperature_K for the pre-correction field.

轴向和横向温度力 b(T−T0) 取步初温度，热格得 −bT Δx，另列内能项 bT0 Δx。
Physics 热演化与横向输运后，先以旧温场、新位置重算 P1 接触势。
相对预测法向终点的差值列作外部定位机构功。固定新几何后，温度变化导致的接触势差
由各接触面两侧格层共同补偿，按热容分配，最多迭代十次到指定焦耳容差。
transport 为修正前场，reload 才是下一步温度。

Ledger inputs are external work, mapped optical heat and net advected enthalpy.
Subtract mechanical, reference and thermal changes, bath export, unmapped
contact losses and suspension damping. Optical power accounting stays separate
in port_power. The split model retains small-strain quasistatic internal solids,
frozen optical loads and a prescribed thermal correction profile. It omits
distributed internal elastic waves, transverse force from changing overlap,
optical modulation work, Doppler shifts and axial material advection.

总账输入为外力功、映射光热、净流入焓，扣除机械能、参考项、热储能变化、浴流出、
未映射接触损耗和悬挂阻尼。光功率另见 port_power。分体内部仍按小应变准静态，
步内冻结光载荷，热补偿分布预设。未算内部弹性波、重叠变化产生的横向反力、
光调制功、多普勒和轴向材料平流。

## Temporal phase / 跨时相位

For each driven frequency and side, wave_history reconstructs **all** outgoing
native channels in √W at the moving exterior planes, including other_guided.
As in hybrid_band, use transverse H traces, exp(−iωt) and positive propagation
phase. `follow` takes complex [real,imag] trace rows in a common transverse
basis. Symmetric orthogonalization and a rectangular polar map transport the
previous amplitudes across principal directions meeting min_cosine. phase_rad
is the argument of the transported previous wave's Hermitian product with the
current wave, null for zero overlap. This compares local phasors and includes
plane motion. It does not propagate a carrier in time. Lost dimensions and
unmatched_previous_W describe identification, never deposited heat.

按频率和端口重建移动外参考面全部出射原生通道（含未保留导模），单位 √W。
采用 exp(−iωt)、正传播相位、公共横向基底中的 H 迹，各行复数为实虚对。
对称正交化后以矩形极分解输运主余弦达到 min_cosine 的分量。
phase_rad 是输运后旧波与新波厄米内积的辐角，零重叠为空，含参考面运动，
不积分载频。丢失维度和未匹配功率只表示辨识缺口，不能作为热源。

Run `python -BI tests/hybrid_inertia.py` after installation. The closed two-mass
trajectory is compared with a matrix exponential. In the synthetic guide at
330 THz the left side changes from four channels to two. About 55.73 nW of
the previous outgoing wave is unmatched. A missing 195 THz input leaves
9 µW uncovered and stops advancement. No measured validation or convergence
claim is implied.

测试以矩阵指数独立核对闭合双质量轨迹。合成导波 330 THz 左侧四模变两模，
旧出射波约 55.73 nW 无对应。195 THz 缺 9 µW，保留部分热并停止推进。
尚无实测验证或收敛结论。
