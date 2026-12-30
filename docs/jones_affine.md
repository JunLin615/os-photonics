# Several phase steps without a mirror / 无镜射约束的多帧校准

Run `python -m os_photonics --python-example jones_affine | python -m os_photonics.jones_affine`
or `os_photonics.jones_affine.solve(**case)`. Standard library only.
Use the same source, channel fields and inner search limits as
[jones_steps](jones_interval.md). Every observation is [step, reading, absolute error]. Use exact
quarter turns 0 to 3 or supply a known mean phasor as described below. The initial phase is unknown and shared. Use a
separate calibration for each quantity in axial_N, torque_Nm, net_W and
other_W. The four values and nonnegative errors are at 0, π/2, π, 3π/2
in that order. Calibrations stay fixed during the observations.

For any linear two-field response with fixed amplitudes, a quadratic
observable has form M+A cos φ+B sin φ. Each reading gives one slab in
(M,A,B). At a given phase every four slabs must intersect, which by
Helly's theorem in three dimensions is sufficient for a joint fit.
For a rank-three quadruple the four reading values must have zero dot
product with the signed three-row minors. Check whether the 16 corners
of the reading box bracket zero in that projection. Each minor is
affine in cos φ and sin φ because the cross product of two directions
rotating together is constant.

When a four-row subset has lower rank, all its minors vanish.
Any minimal infeasible subset of rank r contains at most r+1 rows by
Helly's theorem applied in the span of its normals. It can be extended
to rank three using 3−r of the four calibration rows, then padded to
four rows. Thus a lower-rank inconsistency must also fail at least one
rank-three test. This includes coincident phases and collinear means.

Evaluate each corner projection at phases 0, π/2 and π. In rational
half-angle coordinates the resulting quadratic coefficients are
p, 2q−p−r, r for these three samples p, q, r. Use both half circles.
A compatible result supplies a witness cosine and sine as exact fraction
strings. Incompatible requires all boxes excluded. Unresolved can mean
a very narrow intersection, an isolated solution or exhausted limits.
All input numbers are interpreted as their exact Python values.

各通道标定在所有帧固定，允许任意常数项、余弦项和正弦项。已知相对
相移为整数个四分之一周期，起始相位未知且共用。每条读数在三维系数
空间给出一组平行平面之间的区域。由 Helly 定理，逐四行检查相交
即可。用带符号子式对读数盒投影，再用两个有理半圆判定相位。
重合角度下若同向区间冲突，可加两条独立标定行检出。未决不能计为
相容或排除。不适用于未知相移误差或不同曝光采用不同标定的情形。

Run `python -I tests/jones_affine.py` for degenerate phases.
With NumPy and SciPy ≥1.15 also run `python -I tests/jones_affine_lp.py`
and `python benchmarks/jones_affine.py`.
The [registered comparison](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233717619)
agrees with all 48 fixed-phase linear programs, including 24 infeasible
cases. Multiplying a synthetic j=3 angular index perturbation by
1+γz at normalized z, with γ=0, 0.3 or −0.6, gives 12 original and 12
torque-swapped pairs at two error levels. The general fit admits all
originals and excludes all swaps. Imposing z reflection falsely rejects
all four nonzero-gradient originals at unit error. Tenfold errors mask
this violation. These simulated inputs provide no instrument validation.

固定相位与独立线性规划 48/48 一致。合成轴向扰动的 12 个原始输入
均相容，12 个互换转矩的输入均排除。误用 z 镜射约束在基本误差档
错排四个非零梯度原例，十倍误差会掩盖这项模型失配。

## Finite exposures / 有限曝光

For a known phase history with fixed input magnitudes, replace a step
integer by [u,v], the real and imaginary parts of the mean of exp(iδ)
over the exposure. δ is relative to the common unknown phase φ. Use the
same weights that average the observable. For example, replace a single
step by [[0.75,0.25],12.25,0.01] for relative phases 0 and π/2 occupying
75% and 25% of the exposure. A zero phasor measures M. Means must lie
within the unit disk after numeric conversion. Supply actual bounds on
reading error. This model assumes exact mean phasors, no amplitude
changes and no nonlinear detector averaging.

Rotate each supplied point (u,v) by φ before applying the two response
coefficients. The minor test remains affine in sine and cosine because
all points still rotate together. Each distinct step adds a slab. The
number of quadruples grows as the fourth power of the number of distinct
steps. Use small collections and inspect unresolved cases.

Run `python -I tests/jones_plateaus.py`, `python -I tests/jones_affine_lp.py`
and `python -I benchmarks/jones_plateaus.py <a.jsonl`, where a.jsonl is
the output of jones_affine.py above. In the
[registered synthetic check](https://github.com/JunLin615/os-photonics/issues/1110#issuecomment-8233808920)
both the 75/25 and held 62.5/37.5 mixtures admit 12/12 originals
and exclude 12/12 torque swaps. Treating their two readings as
instantaneous rejects every original. The fixed-phase LP comparison
adds 24 matches including a gate with zero mean.

若各束幅度固定，可用曝光期内相对相位复指数的加权均值 [u,v] 代替
整数步数。例 [[0.75,0.25],12.25,0.01] 对应两平台相差四分之一周期，
权重分别 75% 与 25%。均值为零时只观察常数项。均值视为已知，
不包含触发偏差或非线性探测。两种合成曝光各 12 个原始输入相容，
各 12 个转矩互换排除；若误作瞬时读数，全部原始输入都被错排。
