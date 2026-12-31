# Loaded detector histories / 贴体探测器跨步联算

Install with NumPy and SciPy. From a clean directory run the synthetic two-line example.
在空目录用安装包复算合成双色照明、关光和余热。文件仅写入指定的本地路径。

```sh
python -I -m os_photonics.tetra_clock --example > job.json
python -I -m os_photonics.tetra_clock < job.json
python -I - <<'PY'
import json, shutil
from os_photonics import tetra_clock, tetra_clock_reader
job = json.load(open('job.json'))
print(tetra_clock.solve(**job, filename='history.db', stop_at=2)['status'])
print(tetra_clock.solve(**job, filename='history.db', resume=True)['summary'])
shutil.copyfile(tetra_clock_reader.__file__, 'reader.py')
PY
echo '{"step":2,"cells":[12,4],"nodes":[1]}' | python -IS reader.py history.db
```

Give a [loaded network](tetra_network.md) with detector and uniform initial_K.
Use strictly increasing times_s and one nonnegative amplitude_scale per interval,
multiplying all fixed complex source waves (power scales quadratically).
The returns are solved again on every thermal iterate. Optical fields are
quasistatic peak exp(−iωt), per line, with no inter-line beats. Give positive
capacity_J_K as total heat capacity per tetrahedron, distributed equally to
its vertices, and positive capacitance_F across the shared load resistor.
Start with zero excess carrier charge and voltage. Local collection by default. No saturation.

沿用端口热网的网格、材料、光学与热边界。初温均匀，初始过剩电荷和电压为零。
任意递增秒轴，每段给一个非负场幅倍率，所有谱线共用，功率按平方变化。每轮保持
该段外加复源不变，重算回返。逐线准静态峰值场，不含拍频和饱和，默认局部抽取。
每体总热容 J/K 四节点均分，负载并联电容 F。单独调用 tetra_heat.solve 时
同时给 previous_K 节点温度、capacity_J_K 和 dt_s 即为隐式单步，支持全绝热。

For interval length h, backward Euler uses endpoint generation G (A) and
charge Q per cell, total collected current I and voltage V.

    ΔQ/h = G − Q/τcollection − Q/τrecombination
    I = Σ Q/τcollection
    C ΔV/h = I − V/R
    M ΔT/h + K T = heat + ambient load

Recombination and conversion heat stay local. V²/R goes to load_cell.
The system balance subtracts bath, escape, unmapped external power integrated
over h, changes in thermal, carrier and capacitor energy, and implicit_loss_J
from source, bias and background energy. The last loss C(ΔV)²/2 follows from
endpoint work V C ΔV. It is time discretization error, never deposited as heat.
Compare separate clock refinements even when the residual is tiny.

按段末值隐式求解，复合与转换热留在原体，电阻热送至指定体。源、偏置和背景
输入扣除外逸、未映射、热浴及三项储能变化，另列电容端点功产生的数值耗散，
不当作实热。非线性迭代未收敛返回 unresolved 并保留前一步，不写入失败步。
步内平衡不代表时间精度。合成例与绝热解析对照见 tests/tetra_clock.py。

Archive only trusted files, one writer. Each converged step commits atomically.
Resume requires identical JSON data including key order and the same solver
environment. Keep the installation separately. No automatic binary provenance
check. Read one-based step ends and zero-based cell/node windows, optionally
include_job for the original mesh and drives. Fields are centroid complex pairs
in lab xyz at optical_K, which can differ from final cell_K by iteration tolerance.
The reader verifies only requested rows against local digests. This catches
accidental damage, not malicious edits. One complete step must fit in memory.

单写者，每个收敛步独立提交，续算需相同安装与相同输入含键序，不自动核对软件。
步号从一开始，体和节点从零开始，include_job 可取原网格。体重心电磁场为实验室
xyz 实虚对，求场温度与最终体温可相差迭代容差。只核所读行的本地校验值，
需可信文件和完整单步内存。默认未保存全边自由度，不可据此还原体内任意点。

## Contact transport and hot fields / 接触抽取与热态复场

Run in a fresh directory. Use a scalar per interval or one amplitude per
network line in input order. The source phase within each line stays fixed.
每段可给共用场幅或按 lines 顺序逐线给定。沿用原复相位，功率按幅值平方变化。

```python
from os_photonics import tetra_clock as clock, tetra_clock_reader as reader
job = clock.example()
job["network"]["detector"]["collection_s"] = None
job.update(amplitude_scale=[[1,0],[0,.7],0,0],
           transport=dict(diffusivity_m2_s=[2e-6]*48, contacts_m_s=dict(zmax=40,zmin=5)))
print(clock.solve(**job, filename="contacts.db", edge_block=11)["summary"])
print(reader.read("contacts.db", step=2, cells=[5], edge_blocks=[[1,0]]))
```

With transport enabled replace bulk collection by labelled surface sinks.
Use null collection_s and positive recombination_s or null for no recombination.
Unlisted boundaries have zero flux. For cell density ρ = Q/V, the implicit
outward current to a neighbour is A(ρᵢ−ρⱼ)/(dᵢ/Dᵢ+dⱼ/Dⱼ). A is face area,
d is normal centroid distance, D the cell diffusivity. Either D zero blocks
that link. Contact current is A v ρ at the adjacent cell density, including
when D is zero. Contacts share the load. Energy per charge is uniform.
No field drift, junction potential or correction for skew meshes. This
two-point model conserves charge but can be inaccurate on general tetrahedra.
Use tetra_transport.step with mesh, dt_s, previous_C, generated_A,
recombination_s and both transport keys for a standalone update. prepare
takes the same inputs except previous_C and generated_A, returning a callable
that accepts those two keywords for repeated solves.

启用后使用逐体扩散系数 m²/s 和外表面组的抽取速率 m/s，取消体抽取寿命，
复合寿命留空表示不复合。共享面按两侧法向距离与扩散系数串联计算，任一侧为零
即阻断。未列边界无流，接触按邻体密度直接抽取，共用负载，单位电荷储能一致。
两点近似在斜网格上有误差，未含电场漂移及结势。可单独按步给旧电荷 C 和
产生率 A，查逐体净扩散流出、复合、抽取及全局电荷差。

Optional edge_block sets the maximum number of edges per archive row.
Select zero-based [line, block] pairs. edge_V stores complex E integrals
in V along increasing vertex IDs at optical_K. For each cell, edge_ids
follow pairs of sorted vertices in lexicographic order. Divide each ID
by edge_block for the block and remainder. The summary gives edge_count.
New options use tetra-clock-2. Legacy files remain readable. See
tests/tetra_transport.py for analytic exchange, storage, restart and
Whitney field reconstruction. Results use synthetic parameters.

可选 edge_block 指定每行最大边数。按从零开始的谱线号和块号点选。
edge_V 是沿小编号到大编号顶点的电场复线积分 V。体内六条边按升序顶点对
字典序排列，edge_ids 除块长的商和余数给出块号与块内位置。新选项用第二版
档案，旧档仍可读。合成验证含绝热无流、断点续算与重心复场独立重建。

## Prescribed drift and independent loads / 外场漂移和分路负载

Use the non-editable install with tests/tetra_drift.py for a complete
synthetic request. In tetra_transport.step or prepare pass drift with
one field_V_m Cartesian vector and one nonnegative mobility_m2_Vs per
tetrahedron and a common sign (+1 or −1). In tetra_clock.simulate or
solve put drift under transport. Positive stored charge represents the
magnitude for either carrier. The velocity is sign × mobility × field.
Average velocities across each interior triangle, use the upstream
density and solve implicitly with diffusion and recombination. Exterior
extraction remains entirely in contacts_m_s. Inspect drift_out_A apart
from diffusion_out_A. This fixed field steers transport only. No Poisson
solve, field work, velocity saturation or independent Joule heating.
The electrical ledger uses the supplied total bias per extracted charge.

For separate parallel RC branches set detector.resistance_ohm,
detector.load_cell and top-level capacitance_F to dictionaries keyed
exactly like transport.contacts_m_s. Scalar inputs retain a common load.
Each branch has zero initial voltage, the same bias and its own conversion
heat in the collecting cells. Resistive heat goes to its assigned cell.
Inspect summary.branches and voltage_V by contact, and the aggregate
capacitor change and implicit loss. Drift or branch jobs use tetra-clock-3.
Earlier files remain readable with the same reader.

按 tests/tetra_drift.py 给每体电场和迁移率，统一载流子符号。电荷按绝对值记账，
内面平均速度取上游密度，边界只按接触速度抽取。场仅用于输运，未解自洽电势，
不另加电场功及焦耳热，偏置为每库仑总输入。各支路电阻、负载单元和电容按
接触同名给字典，共偏置、独立电压、分别沉积电阻热。标量参数仍共用负载。

## Electrode-driven exposure / 自洽电极曝光

    python -I -m os_photonics.workflow --example tetra_bias | python -I -m os_photonics.workflow

With NumPy and SciPy, use tetra_bias.expose for fixed-voltage contacts
and frames of mutually incoherent absorbed_W and quantum_yield per cell
and wavelength_nm. Use explicit dark frames. Pass carrier_C as previous_C
to continue. For an independent interval call tetra_bias.step with the
device keywords, previous_C, dt_s and nonnegative generated_A per cell.
Use tetra_mesh labels, cell arrays in tetrahedron order, signed fixed_C,
positive relative epsilon_r, sign ±1 and the transport parameters above.
Electrodes specify voltage_V, speed_m_s and reservoir_C_m3. Exchange is
speed times area times the difference of cell and reservoir unsigned
densities. Unnamed exterior groups insulate. Ground each connected component
through at least one voltage contact.

The cell Poisson graph uses two normal half-cell distances in series.
Backward Euler diffusion and upwind drift use the potential difference
and harmonic mobility. Iterate with relaxation until the maximum potential
update before damping meets tolerance_V. Inspect residual_V and gauss_error_C.
An exhausted iteration budget returns unresolved and no new usable state.
This two-point approximation omits tangential corrections on skew meshes.
Check mesh and time convergence. Synthetic discrete checks in tests/tetra_bias.py.

transport reports gross collection and includes reservoir injection in
the source. terminals.net_out_A subtracts injection (unsigned carrier
convention). Supply charge equals electrode displacement minus signed net
carrier collection. supply_J sums this times electrode voltage. creation_J
uses midpoint potential times signed generation less recombination.
field_work_J uses midpoint voltage drops along interior and contact flows,
including diffusion. It can be negative. balance_J subtracts this work and
field_change_J from supply plus creation. This is an electrostatic ledger.
Do not add the separate prescribed bias of tetra_clock or turn the entire
work into heat. No paired species, chemical potentials, RC feedback or
thermal closure. Avoid subtracting nearly equal energies, see #1990.

上例依赖 NumPy 与 SciPy。逐帧输入各波长逐体吸收瓦数和量子产额，暗帧显式
给零。末态 carrier_C 可续作 previous_C。单步 step 将 device 展开并给秒数和
逐体生成电流。单种载流子，固定背景带符号，电荷存量及库密度按绝对值。
电极给电压、交换速度和库密度，净抽取等于速度乘面积乘体与库的密度差，
其余面绝缘。每连通块需电压参考。两点法向串联电容解泊松方程，隐式扩散与
迎风漂移迭代到松弛前电势差达标，超限报未决。斜网格未校正切向误差。

transport 给毛抽取，terminals 给扣注入后净流出。供电量为极板电荷变化减带符号
净收集，乘电压得供能。供能加生成减复合的中点电势能，减去内面与接触流的
中点场功和逐边储能变化得余额。场功可负，不能直接作热或再叠加时钟偏置。
未解双载流子、化学势、负载反馈或热闭合。近等储能相减问题见 #1990。

### External RC and displacement / 外接 RC 与位移电流

    python -BI -m os_photonics.workflow --example loaded_bias | python -BI -m os_photonics.workflow

In tetra_bias.step or expose, add load to any electrode. voltage_V then
sets its **initial** voltage. load supplies capacitance_F to ground,
conductance_S to a constant source_V, both passive. Set both coefficients
to zero for an open lead. Omit load for an ideal clamp (equal voltage
clamps for a short). Each connected circuit needs a clamp, capacitance
or conductance to a reference. To resume, restore each electrode's
voltage_V from electrode_V as well as the carrier state.

The sparse increment solve joins Poisson to charge balance at every
loaded electrode. With V the final voltage, the source delivers
Q = dt G (Vs − V) = C ΔV + displacement_C − sign dt net_out_A.
Inspect kcl_error_C. The displacement includes motion of the electrode
potential itself. supply_J remains the device input at midpoint voltages.
For the combined balance replace this input with source_J (clamps plus
Vs Q), subtract resistor_J = dt G (Vs − V)², capacitor_change_J and the
signed endpoint_correction_J = ΔV Q/2 for each branch. This last term
converts endpoint to midpoint work. It is numerical and cannot be used
as heat. No other bias term. This is first order in time. In the dark
1 ns synthetic test, eight steps give 0.31431 V against 0.32686 V
continuously, even with small balance residuals. See tests/tetra_loaded.py.

电极可选 load，原电压改作初值。对地电容和到恒压源的电导均须非负，
同时为零代表开路，省略 load 为钳位，同压钳位作短路。每连通网至少一个
钳位、对地电容或接源电导。续算同时恢复电极电压和载流子。增量泊松方程
与电极电荷平衡共解，位移电流计入极板电势变化。器件中点供能与外源供能
不可叠加。总余额另扣电阻耗散、外电容储能变化和末点转中点的有符号数值项，
后者不能作热。暗态解析对照显示步长误差，见 #1990。仍限单种电荷和独立支路。

### Differential bridges and volume heat / 差分互联与体热网

    from os_photonics import tetra_bias
    job = tetra_bias.bridge_example()
    result = tetra_bias.expose(**job)

Device branches each connect two loaded electrodes in between order.
For D = Va − Vb, add out_C = C ΔD + dt G D to the first node's demand
and subtract it at the second. The endpoint correction adds −ΔD dt G D/2.
Each frame may replace selected source_V values until changed. For a
restart restore these values, terminal voltages, carrier charges and
thermal.node_K as previous_K. Keep capacitances and topology fixed.

Optional thermal uses tetra_heat.solve on the device mesh. Assign every
load and bridge resistor to one zero-based cell through shunt_cells
and branch_cells in input order. Heat includes prompt photon excess,
recombination at fixed carrier_J_C and resistor dissipation. Carrier energy
leaves with net extraction (negative for injection). total_balance_J
adds optical absorption, source and signed electrostatic creation, less
signed field work, changes in field, external capacitors, carriers and
thermal storage, endpoint correction, carrier export and bath heat.
Single-species field work and creation remain explicit external exchanges.
No temperature feedback or microscopic prediction of thermalization.
tests/tetra_bridge.py compares a dark equal-shunt pair with the discrete
antisymmetric circuit and insulated calorimeter. Time error remains.

跨电极并联电阻电容按 between 从首端至次端计正，端点须各设 load。
逐帧 source_V 局部改写并保留。续算同步恢复源、极板电压、电荷和节点温度。
体热网接光子余热、复合热及按输入顺序指定体号的电阻热，载流子净流出
携带给定单位电荷能量。逐步查 charge_balance_C、端点 kcl_error_C、
combined_balance_J、total_balance_J 及热网残差。场功和电荷生成的静电能
为独立有符号交换，未假设直接发热。未做双载流子、温度反馈或连续时间保证。
