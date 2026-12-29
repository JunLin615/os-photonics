# Open TE slab circuit / 开放平板导模级联

```js
const slabcircuit=require('./os_photonics/slabcircuit.cjs');
const input={wavelength_nm:1000,n_core:1.6,n_clad:1,n_defect:1.8,thickness_nm:300,
  length_nm:200,core_cells:3,length_cells:3,gap_cells:2,padding_cells:[]};
const r=slabcircuit(input);
const pair=r.pair.mesh;
console.log([r.component.S,pair.guided.T,pair.propagating.T,pair.full.T]);
```

## English

Use the [slabopen](slabopen.md) geometry, limits, physical units (nm) and optional box checks.
The three indices may also be lossless [materials](materials.md) specifications at this vacuum wavelength.
The returned component retains their inputs, evaluated values and numerical diagnostics.
For the exp(−iωt) convention take the same real, core-positive TE0 electric field on both leads.
With unit incident power per width (1 W/m), rows are outgoing and columns incoming waves
at the two physical faces [0, length_nm]. Mirror symmetry fixes S = [[r,t],[t,r]].
Pass component directly to [circuit](circuit.md) in components, giving each port a unique
channels label and translating reference_planes_nm to its physical position.
Connect only identical lead bases and wavelengths. A uniform gap g requires the complex
through factor exp(i g guided_phase_rad_nm), which uses the **discrete** propagation constant.

radiation_single is the independently integrated continuum power fraction. For normalized
symmetric and antisymmetric drives the missing powers are 1 − |r ± t|². This is radiated
energy in lossless media. It cannot be booked as heat. An unresolved single solve or
power gain above 1 + tolerance suppresses component. Resolution checks quadrature and
balance, without certifying mesh accuracy. Retain single.comparison when sweeping wavelength.

Optional gap_cells (integer 0–64) compares identical segments separated by that many
base axial steps. Mesh doubling preserves gap and segment lengths. Check pair.status
separately. Both levels expose three calculations.

* guided connects two components with all guided round trips. Its radiation is the sum of
  local coherent power deficits assuming escaping continua never interact again.
* propagating keeps each full self interaction and transfers both TE0 and propagating
  radiation between the two sets of perturbed cells. Only the intersegment evanescent
  Green blocks are omitted. Radiation at infinity includes interference.
* full uses the entire outgoing Green function over both sets, with distances spanning
  the uniform gap. There is no internal port projection.

radiation_feedback subtracts guided from propagating, evanescent_feedback subtracts
propagating from full. These signed changes depend on the order of inclusion and include
multiple scattering. They do not measure independently transported powers.
mesh_change compares full solutions, feedback_mesh_change compares the two T corrections.
In the synthetic example mesh T is 0.913138, 0.918895 and 0.923013 respectively.
Full T changes by +0.010093 under refinement, comparable to the total correction.
The respective corrections change by −0.000253 and −0.000523. Refine before predicting
physical tolerances. Tests check the scalar geometric series, an unsplit double length and
the independent single-site guideopen formulation with explicit gap cells.

## 中文

沿用 [slabopen](slabopen.md) 的无损对称单模 TE 平板、网格范围、纳米单位和可选硬壁对照。
三个折射率可用材料表或色散模型，保留原始输入、真空波长处的取值和误差。
时间因子 exp(−iωt)，两端 TE0 电场在芯区同取实正，单位宽度入射功率 1 W/m。
两物理端面位于 0 和 length_nm，S 行出列入，镜面对称给出 [[r,t],[t,r]]。
将 component 放进 circuit 的 components，端口名须唯一，平移参考面到实际位置。
相连端口的引线模基与波长必须相同。均匀间隔 g 使用离散传播因子 exp(i g guided_phase_rad_nm)。

单侧辐射由连续谱积分，等功率归一的同相、反相双端入射损失为 1 − |r ± t|²，
均为逃逸辐射，不能当作热。单段积分未通过或最大功率增益超过 1 + tolerance 时不导出组件。
resolved 只检验积分、残差与守恒，扫波长时仍须保留 single.comparison 的空间离散差。

可选 gap_cells 为 0 至 64 个粗网格轴向步长，加密后保持实际间隔。单独检查 pair.status。
guided 由两段导模全反馈连接，局部辐射逸出后不再参与。
propagating 保留每一段完整自作用，段间只传导模和传播辐射，远场仍有相干干涉。
full 直接在整段开放格林函数中计入跨间隔的倏逝项，不在内部截断模基。
radiation_feedback 与 evanescent_feedback 依次给出后者减前者的变化，
包含多次散射且依赖加入顺序，不能解释为两个独立的能流。
合成例中三种细网格透射率依次为 0.913138、0.918895、0.923013。
整段网格变化约 +0.010093，与总修正同量级。两项修正自身的网格变化分别约 −0.000253 和
−0.000523，实际预测前仍须加密。测试覆盖解析几何级数、零间隔未切分器件和显式保留间隔格的独立单芯格解。
