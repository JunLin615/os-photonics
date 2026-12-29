# Fixed-width open TE slab / 固定厚度开放平板

```js
const slabopen=require('./os_photonics/slabopen.cjs');
const input={wavelength_nm:1000,n_core:1.6,n_clad:1,n_defect:1.8,thickness_nm:300,
  length_nm:200,core_cells:3,length_cells:3,padding_cells:[3,6,10]};
const r=slabopen(input);
console.log([r.status,r.base.radiation,r.mesh.radiation,r.boxes.map(b=>b.radiation)]);
```

A lossless symmetric slab of thickness H = thickness_nm has real core
index n_core above a common n_clad on both sides. Over the finite length
D = length_nm the entire core changes to n_defect. The exterior remains
unchanged. Input is the even fundamental TE wave from −z, unit power per
unit y width and exp(−iωt). Complex r and t refer to z = 0 and D. R and T
are guided powers. radiation_left and radiation_right integrate outgoing
continuum flux by axial direction. All lengths, including the vacuum
wavelength, use nm.

无损对称平板两侧包层折射率相同，芯层厚度 H 固定。仅在长度 D 内将整个
芯层折射率换为 n_defect，包层不变。从负 z 侧入射偶对称 TE 基模，按单位
y 宽度的单位功率归一，采用负时间指数。复反射和透射振幅参考面为 z = 0
及 D。R、T 为导模功率，连续谱辐射按轴向出射方向分组。长度单位 nm。

## Three different checks / 三类不同的核验

- **Integration.** For each open solve compare panels and panels/2
  per continuum interval, check the core spectral identity, the defect
  equation and energy balance. Default panels = 256, divisible by four
  in 16–2048. The default absolute tolerance is 10⁻⁶. An unresolved run
  retains diagnostic values and suppresses the affected comparisons.
- **Mesh.** The base grid has M = core_cells and L = length_cells.
  Pitches are h = H/M and d = D/L. mesh doubles both counts at fixed H
  and D. comparison gives mesh minus base power changes and absolute
  complex differences. analytic_n_eff is the continuous [aslab](aslab.md)
  reference for the lead. transverse_n_eff excludes the axial difference
  dispersion. longitudinal_n_eff includes it.
- **Wall.** At the base pitch each [guidebox](guidebox.md) comparison
  independently adds padding_cells of cladding per side and a single
  lead row at each end. Remove a half-step phase at each reference face.
  The box changes are box minus open base. Set padding_cells to [] to
  skip. Box channels are radiation proxies only.

积分检验对每个开放网格比较两级连续谱采样，另查谱完备性、缺陷方程残差
和能量闭合。未解析时保留诊断并暂停相关差值。空间加密在固定 H、D 下将
芯厚与有限段格数同时加倍，报告加密减基线的功率变化及复振幅差值模。
解析引线有效折射率由 aslab 独立计算；横向数值折射率不含轴向差分色散，
纵向数值折射率含该项。有限盒在基线间距上独立加包层，两端各补一行引线，
各扣除半格传播相位，报告盒解减开放基线的差异。盒模只能作为辐射对照。

## Open discrete operator / 开放离散算子

The aperture and excitation preserve even parity. Fold mirrored core
cells into one coordinate multiplied by √2, leaving a central singleton
unchanged. Write k = 2π/λ₀, a = (d/h)², K = (kd n_clad)², U = (kd n_core)².
For transverse eigenvalue λ, generate the regular even profile inside
the core by

    u[j+1] = (2 + (λ−U)/a) u[j] − u[j−1].

For odd M start at a central value 1 and use symmetry. For even M the
central pair has value 1 each. A decaying exterior matches the last
core value e to the next value b = e exp(−η), where
λ = K + 4a sinh²(η/2). Include both geometric tails in normalization.

At continuum parameter t in (0,π), λ = K − 4a sin²(t/2). The exterior
cosine and sine coefficients are e and (b−e cos t)/sin t. Divide by
their Euclidean norm to give the exterior unit amplitude. The folded
bound projector plus the integral of folded continuum projectors with
measure dt/π must reproduce the identity on the even core coordinates.

For each spectral component, γ + 1/γ = 2 − λ with outgoing or decaying
root. Weight each folded projector by γ^|m|/(γ − 1/γ) for separation
m rows. This gives a dense Green matrix G on the perturbed core cells.
Solve [I + (kd)²(n_defect²−n_core²)G]u = u_inc. Compute outgoing
continuum power from the coherent projection of those cell sources,
independently of 1−R−T. The axial phase between outermost changed centers
is one step shorter than D. Multiply both amplitudes by the incident
step phasor before comparing grids.

对称结构和入射仅激励偶子空间。镜像芯格合并后乘 √2，单独中心格不变。
由上式从中心递推；奇数格取中心值 1，偶数格取中心两格各为 1。对束缚态
匹配两侧指数尾，归一时计入无限尾和。连续谱按外侧正弦与余弦系数归一，
其投影积分加束缚投影在折叠芯格空间应为单位阵。各谱分量选轴向出射或衰减
根，构造缺陷区域格林矩阵。求解后将各单元源相干投影到传播连续谱，独立
求辐射功率。两端各补半格相位，使不同网格的复振幅参考面一致。

## Verification and limits / 验证及限制

Run `node tests/slabopen.cjs`. The synthetic example gives

| M × L | transverse n_eff | radiation |
| --- | ---: | ---: |
| 3 × 3 | 1.363614 | 0.0160653 |
| 6 × 6 | 1.352719 | 0.0148205 |
| 12 × 12 | 1.349920 | 0.0145175 |

The analytic lead index is 1.348980. On the 3 × 3 grid the box
radiation values for 3, 6, 10 cladding cells are approximately 0,
0.01847 and 0.04123. The tests include the [single-site](guideopen.md)
limit with phase conversion, uniform propagation and insufficient
quadrature. These changes are empirical sensitivities, not rigorous
error bounds. Keep M ≤ 12, L ≤ 16, M L ≤ 48 for the base solve. Require
kH√(n_core²−n_clad²) < 2.8 to stay in the single-mode lead regime,
kh n_clad < 2 and kd max(n_core,n_defect) < 2. This does not support
TM, asymmetric defects, arbitrary transverse shapes or absorption.

解析引线折射率为 1.348980。3 × 3 基线网格的有限盒每侧补 3、6、10 格时，
辐射代理值约 0、0.01847 和 0.04123。测试另含单芯格极限、直通相位和积分
不足。差异仅为经验敏感性。按上述限制保持小规模及引线单模，暂不适用 TM、
非对称缺陷、任意横向形状或吸收。
