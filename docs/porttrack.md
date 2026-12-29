# Port labels under field error / 场误差下的端口标签

```js
const vectorchannel=require('./os_photonics/vectorchannel.cjs');
const porttrack=require('./os_photonics/porttrack.cjs');
function sample(wavelength_nm) {
  const r=vectorchannel({wavelength_nm,spacing_nm:250,count:2,
    index_grid:Array.from({length:3},()=>Array(4).fill(1.5))});
  return {wavelength_nm,spacing_nm:250,source:'synthetic PEC',channels:['a','b'],
    port_ids:['end','end'],reference_planes_nm:[0,0],
    modes:r.modes.map(m=>({...m,relative_error:0.01,n_eff_error:0.001}))};
}
const reference=sample(1000),target=sample(1010);
target.modes.reverse();
target.S=[[[0,1],[0,0]],[[0,0],[1,0]]];
const r=porttrack({reference,target,error_source:'synthetic norm and index bounds'});
console.log(r.status,r.S,r.matches.map(m=>m.margin_lower));
```

## English

Compare two lists of 1–8 incident unit-power modes. Use the same
registered local coordinates on each physical port, +z into the device,
exp(−iωt). Each basis supplies a source, vacuum wavelength_nm, common
spacing_nm, distinct channels, physical port_ids, reference_planes_nm
and modes in that order. Require equal counts per port, one plane and
one grid per port, and matching planes across the two lists. Supply
complex transverse edge arrays as in [vectorchannel](vectorchannel.md).
The check uses the Hermitian time-averaged power product of the peak
fields. Reject deviations from its identity matrix above 10⁻⁶ within
each port. Sampled power is in W. The shape metric below has no power
interpretation. No mesh interpolation, axial shift or unit conversion
between W and W/m is performed.

**Required deterministic bounds.** Supply error_source. Each mode has
positive n_eff with absolute n_eff_error and a relative_error e in [0,1)
for its raw complex field vector v = (Ex,Ey,Z₀Hx,Z₀Hy) on the common
grid. Assume ‖δv‖₂ ≤ e ‖v‖₂. The factor h in the common spatial norm
cancels. These are user-provided bounds on fields in the stated gauge,
including registration and numerical error if relevant. Neither the
eigenproblem residual nor one mesh comparison alone proves such a bound.
A different arbitrary overall phase between the two nominal modes is
allowed. Index intervals overlapping within a port, including a relative
10⁻¹² numerical guard, suppress individual labeling even if the input
fields agree. No attempt is made to split a degenerate subspace.

Normalize each vector. For c = ⟨v_ref,v_target⟩ and θ = acos |c|,
a ball of relative radius e subtends angle at most asin(e). Bound θ
by adding and subtracting the two angular radii and clipping to [0,π/2].
The cosines squared give min and max for each pair. Choose the assignment
maximizing the nominal sum of squared overlaps within physical ports.
For each channel compare that choice against every permutation changing
its partner. Cancel shared terms exactly and subtract rival upper from
chosen lower scores on changed terms. margin_lower is the smallest
difference, null for a forced pairing. Require a difference above 10⁻¹²
and lower overlap at least min_overlap (default 0.8). A failed bound
means the label is unresolved. The enclosure can be conservative.
No check detects missing modes or hidden crossings between samples.

**Reciprocal phase convention.** If target.S is supplied, its columns
are incident and rows outgoing in the target order, at the same planes.
Each outgoing basis must be the time reverse of its incident partner,
with E conjugated and H negative conjugated. Multiply each reordered
incident field by u = c*/|c| to give a real positive reference overlap.
Multiply its outgoing partner by u*. The returned target matrix in the
reference channel order is

    S′ᵢⱼ = uᵢ uⱼ S_target[π(i),π(j)] .

This preserves reciprocity and singular values. The unnormalized overlap
perturbation in nominal unit norms is at most
d = e_ref + e_target + e_ref e_target. If |c| ≤ d, phase is unresolved.
Otherwise its error is at most asin(d/|c|). phase_only_error gives
2 |S′ᵢⱼ| sin((δᵢ+δⱼ)/2) for those angular bounds. This excludes errors
in S itself and all mode mixing beyond permutation and phase. S is null
when absent or any label is unresolved. The returned phase is a local
overlap convention. It cannot recover unknown physical reference planes
or establish a calibrated delay across a wavelength sweep.

The synthetic PEC example restores diagonal entries 1 and i with margin
above 1.99. Run `node tests/porttrack.cjs` for independent rectangular
dispersion, arbitrary rephasing of a reciprocal splitter and two feasible
field orientations (40° and 46°) that swap optimal assignments.

## 中文

比较两组各 1–8 个单位功率入射模式。每个物理端口使用同一配准局部坐标、
+z 指向器件，时间约定 exp(−iωt)。两组分别给出来源、真空波长、网格间距、
唯一通道标签、物理端口标识、参考面与对应模式。端口内网格与参考面须一致，
各端口模数不变。横向复峰值场采用 vectorchannel 的交错边数组。按时均
功率内积检查正交与 1 W 归一，单位阵最大元素偏差超过 10⁻⁶ 则拒绝。
不做重采样、参考面移动或 W 与 W/m 的转换。

用 error_source 记录确定性误差来源。每模 n_eff_error 是有效折射率绝对
误差上限，relative_error 是上述四个原始复场分量联合欧氏范数的相对误差
上限。若误差需要覆盖配准与网格效应，应在输入中计入。单次网格变化量或
本征残差不能直接充当上限。允许两组标称模态的整体相位不同。端口内折射率
区间相交时，含相对 10⁻¹² 数值保护量，暂停单模标记。

场形匹配采用归一化内积模方，不能视为传输功率。用两个误差球的最大张角
限制场形夹角，得到各模对的上下界。端口内枚举全部一对一分配，按标称总分
择优。逐通道和所有改派方案比较，消去相同项，取剩余项中己方下界减对方
上界的最小值 margin_lower。若无其他可选通道则为 null。要求此差大于
10⁻¹² 且重叠下界至少为 min_overlap（默认 0.8）。无法证明时保守拒绝，
不能排除未列出的模式或采样点之间的隐蔽交叉。

可选 target.S 按目标顺序以列表示入射、行表示出射，每个出射基必须是入射基
的时间反演。按上式对入射基乘 u，出射基乘其共轭。通过核验时输出目标波长、
参考标签顺序下的 S。phase_only_error 只限制由场相位对准引起的逐项变化，
不含 S 本身的误差或模式混合。缺少输入矩阵或任一通道未通过时返回 null。
此相位约定依赖局部重叠，不能替代物理参考面标定或直接证明群延迟准确。

合成矩形盒例恢复对角元 1 和 i，余量大于 1.99。测试另含解析色散、
互易分束器任意相位，以及在误差内由 40° 转到 46° 导致最佳配对翻转的反例。
