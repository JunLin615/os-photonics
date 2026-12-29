# Slab dispersion / 平板波导色散

```js
const dispersion = require('./os_photonics/dispersion.cjs');
const result = dispersion({wavelengths_nm:[950,1000,1050], thickness_nm:500,
  n_core:2, n_clad:1.45, polarization:'TE', order:0});
console.log(result.samples.map(s => [s.wavelength_nm,s.n_eff,s.n_group]));
```

For these synthetic constants at 1000 nm, expect n_eff ≈ 1.882890
and n_group ≈ 2.040735. Run `node tests/dispersion.cjs` for the TE
field-integral comparison, constant-β limit, TE/TM derivative refinement
and cutoff tests.

合成算例在 1000 nm 处的有效折射率约为 1.882890，群折射率约为 2.040735。
上述测试检查 TE 场积分恒等式、恒定传播常数极限、TE/TM 差分细化与截止。

## Inputs / 输入

Use the [symmetric slab model](modes.md) with exp(iβz − iωt), full
thickness and vacuum wavelengths in nm. Select TE or TM and one order
(default 0, the fundamental). The transverse node count identifies the
same branch at every sample, even after a gap in guidance. Output
retains the requested order of wavelengths.

Each real, lossless n_core and n_clad may instead use a table such as
`{"source":"synthetic","samples":[[900,2.01,0],[1100,1.99,0]]}`.
Supply at least two rows of strictly increasing vacuum wavelengths,
with n > 0 and k zero or omitted. Interpolation is linear in wavelength.
No extrapolation. The returned core and clad record index value and
slope per nm. A knot also reports left and right slopes. Table ends or
unequal adjacent slopes yield a null group index even when the modal
index exists.

采用[对称平板模型](modes.md)，相位约定 exp(iβz − iωt)，厚度为全厚，
长度及真空波长均用 nm。指定 TE 或 TM 和一个阶次，默认基模 0。
横向节点数确定分支，即使中途失去导引也不改用其他模式，按输入波长顺序返回。

芯层和包层实折射率均可用带来源的表格。至少两行，波长严格递增，
折射率为正，消光系数只能为零或省略。按波长线性插值，禁止外推。
core、clad 给出折射率和斜率（每 nm），表格节点另给左右斜率。
端点或左右斜率不同时保留可解的有效折射率，但群折射率为空。

## Evidence and limits / 证据与局限

Differentiate the slab angle equation F(θ,λ) = 0 implicitly with
θ′ = −Fλ/Fθ, including the TM index ratio. Differentiate
n_eff² = n_clad² + (n_core² − n_clad²) sin² θ and report
n_group = n_eff − λ dn_eff/dλ. Both indices are dimensionless.
beta_rad_m is the forward propagation constant. checks compares
central differences at step_nm (default 0.001λ) and half that step.
abs_delta measures disagreement with the implicit result.
It excludes material uncertainty. Check sensitivity to input tables.
A missing neighbor, intervening table knot or unrepresentable step
leaves that check unavailable.

cutoff_margin = V − order π/2. Nonpositive values indicate cutoff.
A missing positive-margin root is unresolved, distinct from cutoff,
no_index_guidance and outside_material_domain. Read warnings near
index precision limits. The calculation excludes lossy modes, asymmetric
guides, mode conversion and avoided crossings.

对角度方程隐式求导，包含 TM 折射率比的变化，按上式计算无量纲群折射率。
beta_rad_m 为正向传播常数。checks 在 step_nm（默认波长的千分之一）及半步长
处用中心差分核对。abs_delta 是与隐式结果之差的绝对值，不含材料不确定度。
应另查材料表敏感性。缺少相邻解、跨过其他材料节点或步长无法表示时，
对应检查不可用。

cutoff_margin 为 V 减阶次乘 π/2，非正表示截止。裕量为正但找不到根时标记
unresolved，与截止、无折射率导引和材料表范围外分别记录。接近精度极限时查看
warnings。本模型不涵盖有损模式、非对称波导、模式转换及避免交叉。
