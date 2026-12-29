# Adjacent-plane modal flux / 相邻截面离散模通量

```js
const modalport = require('./os_photonics/modalport.cjs');
const input={wavelength_nm:1000,polarization:'TE',spacing_nm:100,
  index_profile:[1,1,2,2,1,1],z_nm:0,dz_nm:50,
  planes:[Array(6).fill([1,0]),Array(6).fill([0,1])]};
const result=modalport(input);
console.log([result.net_W_m,result.forward_W_m,result.backward_W_m,
  result.residual_net_W_m,result.balance_error_W_m]);
```

This synthetic projection example gives 2.534783×10⁻⁹ W/m of net flux,
including 8.467278×10⁻¹⁰ W/m in the residual. The samples illustrate
the bookkeeping only. Run `node tests/modalport.cjs` for exact discrete
traveling waves, reference shifts, standing waves, excluded modes,
a decaying field and conditioning failures.

此合成示例仅展示分解记账。净通量为 2.534783×10⁻⁹ W/m，其中剩余场
贡献 8.467278×10⁻¹⁰ W/m。测试还含离散行波、参考面移动、驻波、遗漏导模、
衰减场及病态分离。

## Sampling contract / 采样约定

Supply the same physical grid, material, polarization, count and wavelength
as [fdfdmode](fdfdmode.md). Use a z-invariant lossless port section without
a source or absorber between samples, with the same transverse walls and a
three-point centered longitudinal second difference. `planes` contains two
**adjacent** cell-center rows at z_nm and z_nm + dz_nm, each ordered by
increasing x. Supply peak phasors [real, imaginary], TE Ey in V/m or TM Hy
in A/m, with exp(−iωt). An arbitrary spacing between distant snapshots
does not identify the actual stencil pitch. A PML or change of medium on
the sampled link invalidates this model.

沿用 fdfdmode 的横向网格、材料、偏振、阶数和真空波长。端口沿 z 均匀、
无损，横向边界一致，纵向用三点中心二阶差分。两行必须是相邻单元中心，
依次位于 z_nm 与 z_nm + dz_nm，行内沿 +x 排列。输入峰值相量 [实部,虚部]，
TE 为 Ey（V/m），TM 为 Hy（A/m），时间约定 exp(−iωt)。跨越多个网格的
两张快照不能代替相邻采样。连接处不得有源、吸收层或截面突变。

## Discrete power and phase / 离散功率与相位

Let h and d be the x and z pitches in metres, k the vacuum wavenumber
in rad/m, and β the continuous-z modal propagation constant. Set
(q,C) = (1, 1/Z₀) for TE or (1/n², Z₀) for TM. With primary field F,

    P = C h Σ q Im(conj(F₀) F₁) / (2 k d)
    θ = 2 asin(βd/2),   discrete_beta_rad_m = θ/d
    R = sin(θ)/(βd) = sqrt(1 − (βd/2)²)

Project each plane onto the real 1 W/m continuous-z profile f using
cⱼ = Σ q f Fⱼ / Σ q f². Solve c₀ = a+b and c₁ = a exp(iθ)+b exp(−iθ).
At reference_z_nm (default z_nm), Δz from the first plane, return

    forward  = sqrt(R) a exp(+iθ Δz/d)
    backward = sqrt(R) b exp(−iθ Δz/d)

in √(W/m). These refer to +z and −z respectively, using the same signed
primary profile. Map to incident/outgoing according to the device side.
Only shift within a uniform extension of this port. Flux normalization
depends on the spatial stencil, even when the transverse mode is unchanged.

公式中 h、d 以米计，k 为真空波数，β 为纵向连续的传播常数。TE 取 q = 1、
C = 1/Z₀，TM 取 q = 1/n²、C = Z₀。按 q 加权投影两个截面，再按纵向离散色散
分离行波。功率波需要乘 √R，其单位为 √(W/m)。前后行波分别沿 +z、−z，
共用主场符号基准，需按器件所在侧确定入射与出射。参考面默认第一截面，仅能
沿相同均匀端口平移。

## Resolution and residuals / 可分辨性及残差

The two-column separation matrix has condition number
(1+|cos θ|)/|sin θ|. Modes above condition_limit (default 10⁸), outside
0 < βd < 2 or with unresolved reference phase stay in the residual.
Inspect resolved_count, mode status, transverse diagnostics and warnings.
At large forward/backward cancellation the individual powers can be
much more uncertain than net_W_m.

Only resolved primary profiles are subtracted from the two planes.
residual_norm_fraction is the remaining q-weighted sum of squared fields
on both planes divided by the original sum (null for zero input).
residual_net_W_m is signed and may vanish for a standing or evanescent
field. It can include radiation, unrequested guided orders, grid error
and unresolved content. Two planes do not classify these separately.
balance_error_W_m checks total net minus guided net minus residual net.

分离矩阵条件数见上式。超出 condition_limit（默认 10⁸）、不满足
0 < βd < 2 或参考相位不可分辨的模式留在残差中。请检查实际分离阶数、
各阶状态和横向诊断。前后波强烈抵消时，单向功率可能比净通量更不确定。
只扣除可分辨模式。剩余场模方占比按 q 加权统计两截面，零输入时为空。
剩余净通量带符号，倏逝场和驻波可有非零场但净通量为零。遗漏导模、辐射、
数值误差等无法仅凭两个截面单独辨认。平衡误差为总净通量减导模净通量及
剩余净通量。
