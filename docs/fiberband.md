# Fiber cutoff uncertainty / 光纤截止区间

```js
const fiberband=require('./os_photonics/fiberband.cjs');
const p={source:'synthetic',wavelength_nm:[1500,1600],temperature_K:[280,320],
  valid_nm:[1400,1700],valid_K:[270,330],reference_K:300,n_core:1.8,n_clad:1,
  dn_core_dK:0.0001,dn_clad_dK:0,expansion_per_K:0.00001,radius_nm:396.38};
const r=fiberband(p);
console.log(r.bands.map(b=>[b.wavelength_nm,b.status]));
```

## English

Use the infinite-cladding lossless circular guide in
[fiberhigher](fiberhigher.md). This task classifies availability of
higher modes in a straight uniform guide. Excitation and loss need
separate information. Supply a source for geometry, thermal coefficients
and tolerances. All intervals are closed [low,high] including singletons.
wavelength_nm is vacuum wavelength. valid_nm and valid_K bound the joint
model, including reference_K. At this reference use real indices or
sourced [materials](materials.md) tables with at most 256 rows each.
No extrapolation or loss in the operating band. Analytic dispersions
require independent tabulation with interpolation errors bounded by
the caller.

For a shared uniform temperature T and d=T−reference_K, apply

    n = n_core(λ) + dn_core_dK d + δn
    m = n_clad(λ) + dn_clad_dK d + δm
    a = (radius_nm + δa)(1 + expansion_per_K d).

The optional independent symmetric bounds core_index_error,
clad_index_error and radius_error_nm default to zero. The first two
are absolute index errors. Use explicit inverse kelvin coefficients and
fractional expansion per kelvin, including zeros. The whole box must
have positive radius and n>m>0. No stress, thermal gradients or stochastic
model are included. Bounds apply separately at each wavelength.

With j the first J₀ zero and V=2πa√(n²−m²)/λ, single_mode means the
entire cell stays below j and higher_modes means it stays above.
mixed proves both regimes possible at every wavelength of the cell.
unresolved retains threshold proximity or inadequate subdivision. It
does not prove that a transition occurs. Adjacent cells share boundaries.
V_bounds are conservative model envelopes in real arithmetic. The
numerical_guard_V comparison allows for index cancellation and roundoff
but is not directed rounding. resolution_nm (default 0.01) sets the
target splitting width. Adjacent equal labels merge, so unresolved runs
may be wider. More than 4096 splits raises an error.

**Continuous bounds.** The sign corners (+δa,+δn,−δm) and their opposite
maximize and minimize V at fixed T and λ. Split at every index knot.
D=(n−m)/λ and S=(n+m)/λ are affine in 1/λ at fixed T, and affine in T
at fixed λ. The logarithm of a²DS is separately concave, so the minimum
occurs at a corner. For the upper bound, take D and S from all four
wavelength endpoint combinations. Maximize each product with the same
T throughout, using the monotone logarithmic derivative and bounding
the final temperature bracket. To prove mixed, require a cold or hot
low-index-contrast scenario below cutoff throughout the cell, and
a second scenario above cutoff throughout, using the high-contrast
temperature optimum at its center. Otherwise subdivide as needed.

midpoint_min and midpoint_max are representative input tuples for the
merged band center. Use them directly in fiberhigher if V ≤ 5. They
need not realize the envelope over the entire band. The example above
finds mixed conditions from 1547.205 to 1552.802 nm, with about 0.0061 nm
unresolved on each side. Run `node tests/fiberband.cjs` for direct
cutoff wavelengths, independent geometry corners, a dispersion maximum
inside a linear segment and a temperature maximum confirmed by the
TE01 and TM01 solver.

## 中文

采用直线圆形阶跃光纤、无限包层、均温无损模型。只判断是否支持高阶模，
实际激励与损耗需另算。source 记录几何、热系数及公差来源。真空波长和温度
采用闭区间 [下限,上限]，允许两端相等。valid_nm、valid_K 限定联合模型，
参考温度也必须在范围内。参考折射率可用实数或各至多 256 行的带来源材料表，
工作范围内拒绝损耗和外推。解析色散需先独立制表并计入插值误差。

上式中芯和包层共用同一温度。折射率斜率和径向相对膨胀系数均以每 K 计，
零值也需显式提供。可选 core_index_error、clad_index_error、radius_error_nm
分别给出独立对称的绝对折射率误差与参考半径误差，默认零。整个范围内必须
保持正半径和 n>m>0。不涉及应力、温度梯度或概率分布。

对每个波长，single_mode 表示所有允许情形都低于截止，higher_modes 表示
都高于截止，mixed 表示两种情形都能实现，unresolved 表示靠近截止或细分
不足。分别取折射率反差和半径的上下极限，在材料结点分段。因 log(a²DS)
分别对温度及倒波长为凹函数，下界可取角点。上界枚举 D、S 的不同波长端点，
始终保持同温，通过对数导数求温度最大值。只有当两个允许情形在整个小区间内
分别低于和高于截止才标为 mixed，否则按需细分。

V_bounds 为实数模型包络，数值保护量考虑折射率相消，未采用定向舍入。
resolution_nm 默认 0.01，合并同类相邻区间后宽度可更大，超过 4096 次
分割报错。midpoint_min 与 midpoint_max 是合并段中心波长的代表情形，
在 V ≤ 5 时可直接传给 fiberhigher。合成例的混合区约为 1547.205 至
1552.802 nm，左右各有约 0.0061 nm 未判定。测试含解析截止、制造公差、
单段线性色散内极值和温度内点极值。
