# Open vector bound-mode test / 开放矩形芯矢量导模检验

```js
const rectbound=require('./os_photonics/rectbound.cjs');
const input={wavelength_nm:1550,n_core:3.48,n_clad:1.44,core_nm:[500,220],
  box_nm:[1100,820],polarization:'Ex'};
const r=rectbound(input);
console.log(r.status,r.fine.n_eff,r.slab_upper_n_eff,r.basis_delta,r.scale_delta,r.box.n_eff);
const thin=rectbound({...input,n_core:1.8,polarization:'Ey',degree:6,box_nm:[1800,260]});
console.log(thin.status,thin.box.n_eff,thin.slab_upper_n_eff,thin.box.exceeds_slab_bound);
```

## English

Centered rectangular core of full dimensions core_nm=[width,height] in
infinite uniform cladding. Use positive real nondispersive indices at the
specified vacuum wavelength, n_core ≥ n_clad, μᵣ=1. Choose Ex or Ey
reflection symmetry as in [rectvector](rectvector.md). box_nm optionally
runs that PEC sector for comparison only. No wall enters the open trial.

For the synthetic high-index example the degree 8 estimate is 2.236422.
Increasing degree from 6 changes it by +0.017100. Subtracting the result
with 35% wider basis functions gives +0.055517. Despite the close PEC
value 2.234751 this is not an accurate decimal prediction. In the second
example the PEC result 1.560609 exceeds cladding 1.44 and even the open
enclosing slab bound 1.510635. Reject this box index for the isolated core.

### Interpretation

* bound_witness means the square-integrable trial gives a Rayleigh
  ratio below one at witness_n_eff > n_clad. In exact arithmetic this
  puts a mode below the cladding continuum at that fixed β. Continuity
  toward β = k₀ n_core gives at least one crossing of the requested
  frequency above the witness. This numerical test does not certify
  uniqueness, error bars, or an exact modal label.
* no_witness means the selected finite trial space failed the threshold
  test. A weakly bound mode may extend too far. marginal means the
  numerical margin was insufficient. Neither proves absence.
* slab_upper_n_eff uses the [aslab](aslab.md) fundamental TE mode of
  the thinner enclosing slab. Extending the core in one transverse
  direction lowers the magnetic curl form pointwise in the coefficient
  1/ε. The bottom of the slab spectrum occurs at zero lateral propagation,
  on its TE fundamental. This bounds the open rectangle from above.
  A box index below this limit can still be inaccurate.

### Variational calculation

Use exp(iβz−iωt), b=β/k₀ and derivatives in units of k₀. Set

    H = (b A, b B, i C),  C = ∂x A + ∂y B
    curl H / k₀ = (i(∂y C − b² B), i(b² A − ∂x C), b(∂x B − ∂y A)).

This enforces divergence exactly. A and B use products of normalized
Hermite functions on the whole line in coordinates x/sx and y/sy,
with even-even or odd-odd orders per sector. scale_nm defaults per axis
to max(0.4 core size, λ₀/(4 n_core)). degree is the largest order per
axis, even 4–12, default 8. Weighted core integrals use endpoint
Wronskians. Total integrals use orthogonality. Bisect the loss of a
negative direction of ∫ |curl H/k₀|²/n² − ∫ |H|² between cladding and
core. Recompute the quotient at b lowered by 0.1% of its separation
from cladding. Require a margin of 10⁻¹⁰ below unity. residual measures
only the projected matrix equation.

H_series_A_m gives transverse real coefficients at the fine estimate.
The normalized 1D functions use h₀(u)=π^(−1/4) exp(−u²/2) with no
additional dimensional prefactor. The series is scaled to 1 W axial
flux using E=i Z₀ curl H/(k₀ n²). decay_length_nm is the exterior
asymptotic length inferred from b. Gaussian basis tails do not give a
reliable far-field amplitude. No leakage, gain, or open radiation modes
are computed. Run node tests/rectbound.cjs for independent spatial
integration of the quotient and power, axis exchange and box rejection.

## 中文

矩形芯位于无限均匀包层中，core_nm 为横向全宽 [x,y]，波长与尺度均用 nm。
采用实正折射率、无损非磁介质，芯层折射率不低于包层。Ex、Ey 为镜面对称
扇区。可选 box_nm 仅作 PEC 盒对照。上式构造无散磁场，用全实轴归一
Hermite 函数展开两横向分量。degree 为每轴最高阶，默认 8，可取 4 至 12
的偶数。scale_nm 每轴默认取芯宽的 0.4 倍和芯内四分之一波长的较大者。
矩形内积分由边界 Wronskian 和递推求出，全空间积分用正交性。

在有效折射率估计与包层的间距内向下移动 0.1%，重新计算旋度能量商。
bound_witness 表示此处仍在包层光线以上，能量商低于 1 且有数值余量。
固定传播常数下该方向低于包层连续谱，再由连续性判断存在频率交点。
这不能确定唯一模态或误差界。no_witness 和 marginal 均不足以证明无导模。
取短边为厚度、另一方向无限延长介质芯，磁场旋度能量不会增加，
该平板的基阶 TE 模给出开放矩形芯的上限。盒模超过上限时应排除。

首例开放估计 2.236422，加阶差 +0.017100，基函数加宽 35% 前后差
+0.055517。与盒模数值相近也不能据此宣称收敛。第二例盒模 1.560609，
高于包层 1.44，也超过开放平板上限 1.510635。输出磁场按轴向功率 1 W
归一，衰减长度从传播常数推算，高斯尾部不适于预测远处幅值。
测试独立积分能量商和功率，并核验轴交换、均匀极限及盒模误判。

For the nondispersive 1 W trial, energy_J_m integrates the time-averaged
electric plus magnetic energy per length. energy_group_index is cU/P.
energy_mismatch is (electric − magnetic)/(electric + magnetic). See
[rectphase](rectphase.md) for an independent frequency-slope check.
无色散条件下，单位功率试探场的 energy_J_m 为单位长度时均电磁总能量，
energy_group_index 为 cU/P。energy_mismatch 为电磁储能之差与总和的比值。
