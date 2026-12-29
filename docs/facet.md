# TE slab facet / TE 平板端面

```js
const facet = require('./os_photonics/facet.cjs');
const result = facet({
  wavelength_nm:1000,width_nm:6000,terms:24,refine:true,
  left:{n_core:1.6,n_clad:1.45,thickness_nm:800},
  right:{n_core:1.55,n_clad:1.45,thickness_nm:700}
});
console.log(result.R,result.guided_T,result.box_power);
```

For this synthetic step R ≈ 0.000325, transmitted guided fraction ≈ 0.98934,
and total power in propagating box channels ≈ 0.01039.
Run `node tests/facet.cjs` to check homogeneous Fresnel coefficients,
total reflection, identical guides, reciprocity and discretization.

合成端面算例的反射率约 0.000325，透射导模功率比例约 0.98934，
两侧传播箱模总功率比例约 0.01039。运行上述测试可复核均匀介质菲涅耳系数、
全反射、相同波导、互易性与离散误差。

## Boundary problem / 边界问题

Two lossless nonmagnetic planar slabs centered at x = 0 meet at z = 0.
Take exp(−iωt), +z incidence from the left, invariant y and TE electric
field along y. Lengths are in nm. Use real n_core ≥ n_clad > 0 and
positive full thickness below the box width W. Set equal indices for
a homogeneous region. order (default 0) selects a guided mode of the
left slab, or a propagating box harmonic for homogeneous incidence.
Swap slabs for the reverse direction. All amplitudes refer to z = 0.

两侧为无损、非磁、关于 x = 0 对称的平板波导，在 z = 0 相接。时间因子
exp(−iωt)，从左沿 +z 入射，y 方向不变，TE 电场沿 y。长度均为 nm。
取实折射率 n_core ≥ n_clad > 0，全厚度为正且小于窗口宽度 W。
两折射率相等代表均匀介质。order 默认 0，选取左侧导模，均匀入射侧则选
可传播箱模。交换波导可计算反向入射。所有振幅均以 z = 0 为参考面。

Set Ey = 0 at x = ±W/2. In the incident parity sector use orthonormal
cosines with odd harmonics of π/W or sines with even harmonics.
The Galerkin matrix of n² + ∂x²/k₀² uses analytic core integrals.
Each eigenvalue is q² with q = β/k₀ on the positive real or positive
imaginary branch. The central field or its derivative fixes modal sign.
Matching Ey and ∂z Ey yields the complex linear system

    Σj (qLi + qRj) Oij tj = 2 qLi ai
    ri = Σj Oij tj − ai

Oij is the transverse overlap of the two box eigenbases and a selects
one incident field coefficient. All retained propagating and evanescent
modes participate. The other parity decouples by symmetry. This model
excludes offset guides, TM, absorption and finite gaps.

窗口边界取零电场。根据入射奇偶性选用 π/W 的奇次余弦或偶次正弦谐波。
采用解析芯区积分构造横向算子的伽辽金矩阵，特征值为 q²，q 取正实或正虚分支。
模态中心值或导数取正以固定符号。上式由电场和法向导数连续性得到，
O 为两侧本征基的重叠矩阵。保留的传播与倏逝模均参与匹配，另一奇偶子空间因对称性
解耦。不支持横向错位、TM、吸收及有限间隙。

## Reading the results / 结果判读

field is the complex transverse expansion coefficient [real, imaginary].
amplitude multiplies field by √(Re q / q_in) for propagating channels
and is null for evanescent waves. power is relative to incident flux.
R and T include propagating box channels. guided_R + guided_T + box_power
should be one. Box power represents radiation in the artificial enclosure.
No heat can be inferred from missing guided power.

Use 2–64 terms per parity, enough to include evanescent harmonics.
With refine:true (up to 32 starting terms), checks first doubles terms
at fixed W, then doubles both W and terms relative to the original.
The latter keeps approximately the same transverse bandwidth.
For the example the changes in R are 1.91e−7 and 2.34e−4 respectively.
The open-domain reflection is still window sensitive despite a power
balance error below 1e−12. Repeat at other widths and bandwidths.
Watch nearest_cutoff_q for grazing channels. residual_relative is the
relative linear-system residual, not an open-boundary error bound.

field 为复电场展开系数 [实部,虚部]。传播通道的 amplitude 按法向导纳平方根
归一化，倏逝模该项为空。功率相对于入射能流。R 和 T 包含传播箱模。
两侧导模与传播箱模的功率比例之和应为一。箱模描述人工边界内的辐射，
导模功率差额不能当作热源。

每种奇偶性保留 2 至 64 项，需覆盖倏逝谐波。refine:true 时初始最多 32 项。
第一次仅加倍项数，第二次相对原值同时加倍窗口和项数，近似保持横向带宽。
示例中反射率变化分别为 1.91e−7 和 2.34e−4。即使功率收支误差低于 1e−12，
开放域反射仍对窗口敏感。应继续改变窗口和带宽。nearest_cutoff_q 提示掠射通道，
residual_relative 仅为线性方程相对残差。

approximate_fresnel separately uses [open slab modes](modes.md) of the
same order, a normal-incidence effective-index reflection and normalized
profile overlap η. T ≈ (1−R)|η|². overlap_delta compares 512 and 1024
midpoint panels plus analytic exterior tails. unassigned is the estimate's
unallocated fraction. This approximation does not match boundary fields.
It is null if either open mode is unavailable.

approximate_fresnel 独立使用同阶[开放平板模](modes.md)，以有效折射率正入射
反射和归一化场重叠估算透射。overlap_delta 比较 512 与 1024 个中点区间，
外侧指数尾部解析积分。unassigned 为估计中未分配的比例。此近似未匹配端面场，
任一开放导模缺失时结果为空。


## Window sweep / 窗口扫描

Add `window_widths_nm:[11950,12000,12050]` to the opening example.
Supply at least three strictly increasing widths, each wider than both
cores. For each W the primary solve rounds the term count upward to
retain approximately the original maximum transverse spatial frequency.
The refined solve adds 25% more terms, rounded up. Both counts must fit
the 64-term limit. The requested incident order must fit each basis.
The original width is evaluated independently and is included in the
sweep only when listed.

window_sweep.rows keeps both solves at every width. Inspect the counts
of propagating box modes, nearest_cutoff_q, power balance and matching
residual. If a solve is unresolved, the row records its reason and
summary is null. Otherwise summary reports the primary minimum, maximum,
their locations, full span and maximum absolute change on increasing the
basis at fixed width. No oscillations are averaged out.

在开头示例加入 `window_widths_nm:[11950,12000,12050]`。提供至少三个严格
递增且大于两侧芯层厚度的宽度。每个窗口按原最大横向空间频率向上取整确定
基函数数目，再增加 25% 并向上取整，两次均不得超过 64 项且须包含入射阶次。
原窗口单独求解，只有列入序列时才纳入扫描。

window_sweep.rows 保留每个宽度下的两次结果，便于检查传播箱模数、截止距离、
功率收支及匹配残差。任一点未解则保留原因且 summary 为空。全部可解时报告
主扫描极值、位置、全幅及各窗口增加基函数后的最大绝对变化，不作平均。

An independent analytic check locates same-parity box channels at β=0.
At the right core edge let f = Ey and g = (∂x Ey)/k₀ from the core cosine
or sine at transverse wavenumber k₀ n_core. For cladding index s, core
thickness d and v = πs(W−d)/λ, the wall requires
g sin(v) + s f cos(v) = 0. left_cutoffs_nm and right_cutoffs_nm list
these widths in the scan interval. They are exact for the continuous
transverse box model. Truncated basis thresholds can shift slightly.

| W (nm) | Left / right propagating box counts | R (48 terms) | R (60 terms) |
| ---: | ---: | ---: | ---: |
| 11950 | 16 / 16 | 0.00030457 | 0.00030468 |
| 12000 | 17 / 16 | 0.00055871 | 0.00055939 |
| 12050 | 17 / 17 | 0.00038122 | 0.00038149 |

The left and right cutoffs at 11975.71 and 12016.86 nm bracket the
central sample. Its elevated reflection persists with the larger basis.
The observed R span of 2.54e−4 exceeds the maximum basis change of
6.79e−7. A finite sweep cannot bound an unsampled peak or establish
the open-domain answer. Check additional widths around cutoffs.

独立解析检查取 β=0，在芯区右边界用芯层余弦或正弦解求场值 f 和归一化
导数 g，按上述包层零场条件求出左右同奇偶性箱模的截止宽度。解析值对应横向
连续的有限窗口模型，基函数截断会使数值截止点略有位移。示例左右截止宽度
11975.71 和 12016.86 nm 夹住中间采样点。反射率全幅 2.54e−4 明显大于
固定窗口加密的最大变化 6.79e−7。有限扫描不能约束未采样峰值，也不能证明
开放边界已收敛。应在截止附近追加宽度点。
