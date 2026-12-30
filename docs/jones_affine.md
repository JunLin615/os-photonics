# Several phase steps without a mirror / 无镜射约束的多帧校准

Run `python -m os_photonics --python-example jones_affine | python -m os_photonics.jones_affine`
or `os_photonics.jones_affine.solve(**case)`. Standard library only.
Use the same source, channels and search limits as
[jones_steps](jones_interval.md). Every observation is [quarter turns,
reading, absolute error] with exact steps 0 to 3. Relative phases
must be known exactly. The initial phase is unknown and shared. Use a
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

Three distinct directions on the unit circle always give full rank.
A rank-deficient quadruple has at most two distinct directions. It can
fail only if two duplicate-direction intervals are disjoint. In that
case adding two independent calibration directions to the offending
pair produces a failing rank-three quadruple. This also covers an
unknown phase exactly coincident with a calibration step.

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
