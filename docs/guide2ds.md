# Guided scattering matrices / 多导模散射矩阵

```js
const guide2ds=require('./os_photonics/guide2ds.cjs');
const p=[1,1,1,3,3,1,1,1],q=p.slice();
q[5]=2;
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,dz_nm:50,
  index_grid:[p,q,q,p],padding_cells:4};
const r=guide2ds(input);
console.log([r.channels,r.reciprocity_error,r.columns[0],r.comparison.changes[8]]);
const weak=[1,1,1,1.2,1.2,1,1,1];
const lost=guide2ds({...input,index_grid:[weak,weak]});
console.log([lost.status,lost.wide.channels,lost.comparison.added]);
```

Synthetic TE example at 1000 nm. The four-channel narrow box appears
unitary. After adding four cladding cells on each side, 0.000662 of
the first excitation's power leaves in other propagating box channels.
The worst coherent deficit reaches 0.00854. For fundamental transmission
the power changes by −0.000552 and phase by −0.000338 rad. In the weak
example narrowing the box removes both bound channels.

合成 TE 算例的窄盒四通道矩阵看似酉。两侧各加四格包层后，首个激励有
0.000662 的功率通过其他传播盒模出射，最坏相干激励的缺额达到 0.00854。
基模透射功率变化 −0.000552，相位变化 −0.000338 rad。第二个弱束缚算例
缩窄窗口后两端导模均消失。

## Exchange / 交换

Use the [guide2d](guide2d.md) real lossless grid, polarization, vacuum
wavelength and pitches. The same transverse zero-field walls and complete
outgoing axial terminations apply. All bound candidates on both ends
are driven separately, independent of any single-launch order, count
or side. Maximum 32 guided channels total. Keep both grids within
40 transverse cells. Compute cost scales with the number of drives.

- Time dependence exp(−iωt). The left then right channel lists follow
  decreasing effective index within each lead. For S the outgoing index
  is first. Incident travels inward and outgoing outward. Reference planes
  are the first and last row centers, repeated per channel. Mode signs
  follow [fdfdmode](fdfdmode.md) with discrete [modalport](modalport.md)
  normalization in √(W/m).
- Pass a solved result directly to [multiport](multiport.md) to refit
  the unit-basis trials. The matrix, channel names, reference planes,
  wavelength and source are also suitable for [circuit](circuit.md)
  after assigning globally distinct names. Retain the original grid
  and mode conventions when connecting devices.
- The status no_guided_channels returns null S. An unresolved basis
  or direction separation also prevents constructing a complete S.
  A missing guided wave cannot be assigned zero transmission by default.

沿用 guide2d 的无损实折射率网格、偏振、真空波长、间距及横向零场壁和纵向
全谱出射条件。两端全部束缚候选模分别激励，单次激励的阶次、数目与方向不参与
筛选。总导模通道最多 32，加宽前后每行均不超过 40 格。成本随激励数增长。
按左端、右端排列，每端按有效折射率降序。矩阵行出列入，入射向内，出射向外。
参考面为首末行中心。约定负时间指数，模式符号与离散功率波沿用上述求解器。
求解结果可直接交给 multiport 重拟合；分配全局唯一通道名后可作为 circuit
的组件。保留原始网格与模式约定。无导模、基底或方向分离未解析时不补零矩阵。

## Missing power and alignment / 遗漏功率与相位对齐

For each unit drive, columns records guided power and outward residual
flux on each side from the sampled fields. Check flux_error against
1 − guided − omitted. The worst guided deficit is 1 − σmin² over
coherent unit inputs. Inspect reciprocity_error = max |Sᵢⱼ−Sⱼᵢ|,
passivity and unitarity with tolerance (default 1e−9). Roundoff is retained.
Residual flux describes omitted box channels. It cannot establish
open-space radiation or material absorption. A small residual and a
reciprocal matrix can coexist with a strong wall dependence.

每个单位激励的导模功率与两端剩余向外通量分别保存。检查 1 减导模和剩余通量
所得的误差。最坏相干缺额为 1 − σmin²。互易性用转置差的最大元素模衡量，
默认容差 1e−9。保留舍入误差。剩余通量对应遗漏盒模，不能解释为开放空间
辐射或材料吸收。互易和能量平衡均不能排除盒壁的影响。

The wide solve extends each row's two extreme indices by padding_cells
(default 2) at unchanged pitch. Compare common orders by weighted real
overlap after zero-extending narrow fields (weight 1 for TE and 1/n²
for TM). Apply the sign to both S axes. Below min_overlap (default
0.9 in power) suppress changes. Report wide minus base power, complex
distance and wrapped phase difference, omitting phase below phase_floor
(default 1e−8 in amplitude). Inspect added, missing and lead_checks before
interpreting differences. Clusters can rotate beyond simple sign changes.
Repeat with larger windows and refined pitches before drawing conclusions.

扩窗时保持间距，逐行将两侧边缘折射率各延伸 padding_cells 格（默认 2）。
窄窗模场补零后按 TE 权重 1 或 TM 权重 1/n² 计算同阶实重叠，符号修正同时
作用于 S 的两轴。重叠功率低于默认 0.9 时暂停比较。给出宽窗减窄窗的功率
差、复振幅距离及主值相位差，振幅低于默认 1e−8 时省略相位。先检查通道增减
及引线诊断，近简并基底可发生符号以外的旋转。还需独立扩大窗口和细化网格。

Run `node tests/guide2ds.cjs` for independent padding, straight-guide
phase, trial exchange, TE/TM reciprocity and changing channel sets.
