# Partially coherent fiber reception / 部分相干光纤接收

```js
const fiberbounds=require('./os_photonics/fiberbounds.cjs');
const p={wavelength_nm:1550,radius_nm:500,n_core:1.8,n_clad:1,source:'synthetic',
  mode_power_W:{HE11_x:1,TM01:1},length_nm:1000,
  sector:{radius_nm:500,center_rad:0,span_rad:Math.PI},
  coherence_caps:[{modes:['HE11_x','TM01'],max_abs:0.5}]};
const r=fiberbounds(p);
console.log(r.incoherent_W,r.interval_W,r.maximum.gap_W);
```

## English

Use the monochromatic [fiberbeat](fiberbeat.md) straight guide, modal
conventions, integration panels and circular sector. Provide length_nm,
optional half_range_nm and positive **mean** mode_power_W. Omit unexcited
members. The source should identify the basis, reference plane and the
evidence for the powers and coherence limits. For each optional pair,
max_abs in [0,1] limits |⟨aᵢ aⱼ*⟩|/√(PᵢPⱼ). The default is 1.
A zero cap forces mutual incoherence. The modal intensities can fluctuate
between realizations. The interval does not assume a fixed-amplitude
phase-only source or any probability law for phase.

The output is the ensemble mean signed axial flux inside the sector.
incoherent_W sets all off-diagonal correlations to zero. interval_W
encloses the minimum and maximum for the specified second moments,
up to numerical error. independent_pair_interval_W ignores joint
feasibility and can be wider. minimum and maximum each give a feasible_W
value and a remaining optimization gap_W on that side. A large gap
means the feasible example may be far from the extremum. The returned
launch_ensemble is a list of equally probable coherent launches at z=0.
Pass each as forward to fiberbeat with lengths_nm set to [length_nm]
and average mean_sector_net_W. Average the powers after the separate
solves. A realization need not have the ensemble's average power.

**Joint feasibility.** Absorb exp(+iβᵢL) into each launch amplitude.
This preserves magnitude caps. For uniform length averaging independent
of the launch, let sᵢⱼ = sinc((βᵢ−βⱼ) half_range_nm), otherwise 1.
For the real matrix G in fiberbeat and normalized receiver correlation X
at the nominal plane, the flux is

    Σᵢ Pᵢ Gᵢᵢ + Σᵢ<ⱼ √(PᵢPⱼ) (Gᵢⱼ+Gⱼᵢ) sᵢⱼ Re Xᵢⱼ .

X must be positive semidefinite with unit diagonal. Its real part is
also feasible and leaves the flux unchanged. Thus an optimization over
real matrices is exact for these constraints. The nominal length changes
the launch witnesses but not the extrema because no phase is prescribed.
Even degenerate HE11 members must use the declared Cartesian power basis.

We optimize both signs of cross power divided by total launch power,
with Xᵢⱼ = uᵢⱼ yᵢⱼ for positive caps u. Zero caps are fixed. A damped
Newton iteration uses log det X and log(1−y²) barriers. Each feasible X
also supplies an upper gap estimate for maximizing c·y. For any positive
semidefinite W and feasible Y, tr(WY) ≥ 0, giving the gap bound

    tr(WX) + Σ ( |hᵢⱼ| − hᵢⱼ yᵢⱼ ),   hᵢⱼ = cᵢⱼ + 2 uᵢⱼ Wᵢⱼ .

Use W = μ RᵀR with R the inverse lower Cholesky factor of X, or the
independent box bound if tighter. A Cholesky factor also constructs the
witness ensemble after undoing the nominal propagation phase.
The gap excludes roundoff and model errors. radial_change_bound_W
bounds the power change from the two computed radial grids using their
largest matrix entry change times (Σ√Pᵢ)². It cannot bound continuum
quadrature error. Refine separately. Missing modes, reflection, bending,
source bandwidth and uncertain material data remain outside this result.

The example gives 0.633055 W for incoherent modes and approximately
[0.478378,0.787732] W under the cap. Run `node tests/fiberbounds.cjs`
for two-mode limits, length averaging, replay and a four-mode half disk
at 45°. With 1 W in each mode the independent upper estimate is
2.562152 W. The joint maximum is about 2.249935 W, independently
verified by an orthogonal sum-and-difference construction.

## 中文

沿用 fiberbeat 单色直光纤、模式相位约定和扇形接收区域。指定 length_nm、
可选 half_range_nm 和各模正的平均功率 mode_power_W。未激励成员省略。
source 应记录功率及相干约束的来源、参考面与偏振基。coherence_caps
中 max_abs 为归一化互相干模的上限，默认 1，零表示互不相干。不同实现
可有不同模态功率，不要求每次振幅固定，也不假定相位的概率分布。

incoherent_W 表示全部互不相干时的扇区净功率。interval_W 同时约束各对
相干性，independent_pair_interval_W 忽略联合可行性。minimum 与 maximum
各给出可行功率 feasible_W 和相应一侧距最优值的上界 gap_W。将
launch_ensemble 各成员分别作为 fiberbeat 的 forward，令 lengths_nm 仅含
指定长度，对 mean_sector_net_W 等权平均即可复算。不同实现之间按功率平均。

吸收名义传播相位后，接收面归一化相干矩阵 X 必须半正定且对角元为 1。
取实部保持半正定并满足相干模上限。上述实矩阵目标只依赖此实部，因此
不损失最优性。若长度均匀变化且与入射场统计独立，交叉项乘 sinc 因子。
未约束初相位时名义长度只改变可行入射场，不改变上下界。即使 HE11 简并，
也应在指定笛卡尔基上输入各自功率。

采用对数行列式与区间障碍函数、阻尼牛顿迭代，并由上式的非负迹不等式
计算优化间隙。间隙不含浮点与模型误差。radial_change_bound_W 仅约束
已计算两级网格之间的读数差异，仍需独立加密。未纳入遗漏模式、反射、
弯曲、谱宽和材料不确定度。

合成例互不相干时为 0.633055 W，给定相干上限后约为 [0.478378,0.787732] W。
四模各 1 W、半圆接收区旋转 45° 的例子中，逐对独立上限 2.562152 W
不可达，联合最大值约为 2.249935 W。测试用正交和差向量的解析解及
逐个入射场复算核验。
