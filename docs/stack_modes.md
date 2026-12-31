# Guided multilayer poles / 多层导模

~~~python
from os_photonics import solve
job = solve({"task":"guide","model":"stack_modes"})["example"]
print(solve(job)["result"]["modes"])
~~~

Use transparent, nonmagnetic layers with real host_n on the observation side
(default air) and rear_n ≥ host_n opposite (default host_n), vacuum wavelength_nm and exp(−iωt).
Give positive thickness_nm, transverse index n and optional axial n_z
along the normal. Both indices must be at least host_n and both must
exceed rear_n in at least one layer. Order layers from the observation
face toward the opposite cladding. Thicknesses may differ. The same
list in array_patch support.support_layers with support.n=rear_n
activates guided power, pole subtraction and cubepolar.focus_guided.
See [the focus geometry](array_patch.md).

q is tangential wave number divided by host k, effective_n = q host_n,
and u = √(q²−1) is the exterior decay rate divided by host k. For
TE use transverse electric field U and for TM transverse magnetic U.
The input-face reflection of U has principal part residue/(u−u_mode).
This coefficient depends on which face you probe. It is not a power.
order counts from zero in decreasing q per polarization.

Starting with the decaying exit solution (U,V)=(1,v) for TE and (1,v/m²) for TM,
where m=rear_n/host_n and v=√(1+u²−m²), transport the
real state toward the input. V is the field conjugate divided by i
in the stack transfer convention. Unwrap atan2(−V,U) through steps
of optical depth at most one. The entrance condition V+uU=0 selects
integer multiples of π after subtracting atan(u). Sturm comparison
for the positive-index TE/TM equations orders the crossings. Bisect
each branch. Differentiate that same transfer with respect to u for
the residue. Equal rescaling of state and derivative leaves the
residue ratio at the pole unchanged. The focused solver retains its
analytic one-layer limit. Near cutoff, poorly resolved poles and very
large optical depths may be rejected. Each polarization limits the sum
of k times layer thickness times transverse/axial index ratio (one for
TE) times maximum exterior decay parameter to 64. Check conditioning
and quadrature separately, particularly for nearly degenerate modes.

两端透明介质，后端折射率不低于前端，沿观察面向另一面依次给层厚和折射率。光轴垂直界面。
两折射率均不能低于前端，至少一层二者都要高于后端。按偏振分别从零
编号，有效折射率递减。沿厚度展开实场相角，逐支二分并解析求留数。
留数相对观察面，不是导波功率。单板保留解析解。近截止、厚层或近简并
需检查极点条件和积分加密。未包括耗尽、吸收或泄漏模。

Run `python -I tests/stack_modes.py` after installation. A synthetic
150 nm / 80 nm / 120 nm stack (indices 1.6, 1, 1.7) gives four modes.
The test uses independent traveling waves, translates the reference
plane, splits a uniaxial slab, and compares sector sums to total guided
power. 合成 532 nm、1 mW 输入导波约 4.314 nW，逐模式另核行波边界条件、
参考面平移、单轴板拆层和扇区求和。数值平衡不能证明器件精度。

An asymmetric guide can be below cutoff. In that case modes is empty.
For the focused problem, only the evanescent integral above both light
lines is replaced when poles exist. The interval between the two light
lines still contributes radiated power. Use a quadratic change of
variable at the rear threshold in the first pole interval.

Run `python -I tests/stack_asymmetric.py`. Single cores agree with aslab
at zero, one and multiple guided branches (analytic threshold checks
and effective indices). The two-core stack above with rear_n=1.35 has
two modes. At 1 mW the coarse pupil remains illumination_unresolved.
Increasing radial from 16 to 24 at the same tolerance gives 0.474134 nW
guided power. 薄芯可无导模，两个光线之间仍计辐射。仅在有极点时替换
双侧倏逝区积分。粗入瞳原未决保留，独立加密径向节点后再检查近场和功率。
