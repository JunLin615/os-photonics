# Vector port overlap / 全矢量端口重叠

```js
const vectorlaunch=require('./os_photonics/vectorlaunch.cjs');
const input={wavelength_nm:1000,spacing_nm:250,source:'synthetic focus',
  index_grid:Array.from({length:4},()=>Array(6).fill(1.5)),
  focus:{na:0.3,focal_length_nm:10000,ex:[Array(8).fill([0,0])],ey:[Array(8).fill([1,0])]}};
const r=vectorlaunch(input);
console.log([r.forward_W,r.backward_W,r.input_net_W,r.residual_net_W,r.balance_error_W]);
```

This synthetic pupil is deliberately coarse. Expect forward and backward
projection powers around 1.09×10⁻¹⁴ W and 3.85×10⁻¹⁶ W. The focal field
is prescribed in a homogeneous medium. Its backward projection is **not**
a computed facet reflection. Matching the fields across a discontinuity
requires a separate scattering solution.

此合成入瞳采样较粗，前后向投影功率约为 1.09×10⁻¹⁴ W 和 3.85×10⁻¹⁶ W。
焦场由均匀介质中的已知入瞳给定。后向投影不能当作端面反射，界面场匹配
还需独立的散射求解。

## Inputs / 输入

Supply the [vectorchannel](vectorchannel.md) guide request, a source
identifier and one of the following. All quantities share the same axes,
vacuum wavelength and exp(−iωt) phase. z_nm defaults to zero and labels
the sampled reference plane. No extra propagation phase is applied.

- `fields` accepts the original mode.fields object or four transverse
  peak-phasor grids in its layout. Ex_V_m and Hy_A_m have Ny+1 rows
  by Nx columns. Ey_V_m and Hx_A_m have Ny rows by Nx+1 columns.
  Both magnetic grids are mandatory even for explicit zero fields.
  Axial components do not enter the axial power integral.
- `focus` accepts [focus](focus.md) pupil data without points_nm.
  The routine samples E and H on both edge families at z_nm centered
  on the focal axis. The pupil may have its own incident-medium index.
  Inspect illumination diagnostics, refine angular sampling and retain
  the original source reference. Pupil power and signed window flux are
  distinct quantities.

提供 vectorchannel 截面、来源及以下一种复场输入。使用同一坐标轴、真空波长
及负时间指数。z_nm 为采样参考面，默认零，不额外施加传播相位。

- fields 可直接传入 vectorchannel 的单模 fields，也可传四个横向交错网格。
  Ex、Hy 为 Ny+1 行 Nx 列；Ey、Hx 为 Ny 行 Nx+1 列。必须显式给出磁场，
  即使恰为零。纵向分量不参与轴向功率积分。
- focus 输入不带 points_nm 的入瞳参数。自动在两族交错边的物理位置采样
  电磁场，光轴通过窗口中心。请检查入瞳采样诊断并加密角度。入瞳功率与窗口
  有符号通量含义不同。

## Decomposition / 分解

For the real 1 W forward transverse eigenfields write eᵢ = (Ex,Ey) and
wᵢ = (Hy,−Hx). A backward wave has the same eᵢ and opposite wᵢ. Define
B(u,v) = h² Σ u·v / 2 in metres, with half weight on each outer edge
of the corresponding staggered integration grid. Use Re B(E,conj W)
for net power. The real power matrix Gᵢⱼ = B(eᵢ,wⱼ) can differ from
identity, particularly for clustered modes. Solve

    Gᵀ cE = [B(E,wⱼ)]ⱼ
    G  cW = [B(eᵢ,W)]ᵢ
    forward = (cE+cW)/2,   backward = (cE−cW)/2.

Modal amplitudes are in √W at the specified plane. Full directional
powers use coherent field sums. Check power_gram, condition_inf and
interference_W before adding individual modal powers. The projected
net flux equals forward_W − backward_W + interference_W. A singular
or ill-conditioned basis is rejected. Keep the original basis and signs
to exchange phases. An unresolved order can truncate the basis.

取正向 1 W 实横向电场基 e 和旋转磁场基 w，反向传播只反转横向磁场。
按米制步长积分，交错网格最外边取半权。按上式分别求解电场和磁场投影，
振幅单位 √W。功率矩阵在近简并时可能偏离单位阵。方向总功率由相干场重建，
不能直接假定各阶功率可加。奇异或严重病态的基底会被拒绝。交换相位须保留
基底及符号。未解析的高阶模可能截断投影。

## Residual and evidence / 残余与证据

residual_fields retains the transverse difference on the original grid.
residual_E_fraction and residual_H_fraction give weighted squared residual
norms divided by the respective input norms (null for zero denominator).
These ratios can exceed one for oblique projections. Signed residual_net_W
may vanish despite substantial fields. balance_error_W subtracts the
projected and residual net fluxes from input_net_W. It checks algebra,
not completeness, mesh accuracy or open-space confinement.

Run `node tests/vectorlaunch.cjs`. A uniform TE10 scalar limit recovers
1 W forward and 0.25 W backward. The tests also isolate an omitted mode,
reproject its residual, check standing waves and compare automatic pupil
sampling with independent calls on both edge families.

输出保留原网格上的横向残余复场。两类场分别报告加权残余模方与输入模方之比，
零分母返回空值。斜投影时比值可大于一。残余净功率为零仍可能存在强场。
平衡误差检查代数一致性，不能证明模式完备、网格收敛或开放空间束缚。
测试含 TE10 标量极限、遗漏阶次及残余再投影、驻波和两族边独立焦场采样。
