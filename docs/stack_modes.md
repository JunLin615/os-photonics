# Guided multilayer poles / 多层导模

~~~python
from os_photonics import solve
job = solve({"task":"guide","model":"stack_modes"})["example"]
print(solve(job)["result"]["modes"])
~~~

Use transparent, nonmagnetic layers between identical real host_n
half spaces (default air), vacuum wavelength_nm and exp(−iωt).
Give positive thickness_nm, transverse index n and optional axial n_z
along the normal. Both indices must be at least host_n and both must
exceed it in at least one layer. Order layers from the observation
face toward the opposite cladding. Thicknesses may differ. The same
list in array_patch support.support_layers with a matched pupil medium
activates guided power, pole subtraction and cubepolar.focus_guided.
See [the focus geometry](array_patch.md).

q is tangential wave number divided by host k, effective_n = q host_n,
and u = √(q²−1) is the exterior decay rate divided by host k. For
TE use transverse electric field U and for TM transverse magnetic U.
The input-face reflection of U has principal part residue/(u−u_mode).
This coefficient depends on which face you probe. It is not a power.
order counts from zero in decreasing q per polarization.

Starting with the decaying exit solution (U,V)=(1,u), transport the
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

两端相同透明介质，沿观察面向另一面依次给层厚和折射率。光轴垂直界面。
两折射率均不能低于包层，至少一层二者都要高于包层。按偏振分别从零
编号，有效折射率递减。沿厚度展开实场相角，逐支二分并解析求留数。
留数相对观察面，不是导波功率。单板保留解析解。近截止、厚层或近简并
需检查极点条件和积分加密。未包括耗尽、吸收及不等包层导模。

Run `python -I tests/stack_modes.py` after installation. A synthetic
150 nm / 80 nm / 120 nm stack (indices 1.6, 1, 1.7) gives four modes.
The test uses independent traveling waves, translates the reference
plane, splits a uniaxial slab, and compares sector sums to total guided
power. 合成 532 nm、1 mW 输入导波约 4.314 nW，逐模式另核行波边界条件、
参考面平移、单轴板拆层和扇区求和。数值平衡不能证明器件精度。
