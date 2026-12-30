# Two-sided film loads / 双侧薄膜热源与力

```python
from os_photonics.film_loads import film_loads
patch = dict(point_m=[.001,0,0], normal=[0,0,-1], tangent=[1,0,0],
             front_W=1, rear_W=1, gamma=[0,1], angle_deg=30,
             wavelength_nm=600, polarization="s",
             layers=[dict(n=[2,.3], thickness_nm=20)])
loads = film_loads(source="synthetic", patches=[patch])
print(loads["heat"], loads["force"])
```

Each patch uses the [filmports](filmports.md) isotropic model in **vacuum
on both sides**, with layers ordered front to rear, exp(−iωt) and fixed
tangential electric basis. At the two outer interfaces let amplitudes
a,b have mean square magnitudes P,Q in integrated watts. Set gamma to
[real,imaginary] of ⟨a* b⟩/√(PQ) in the closed unit disk, or [0,0]
when one side is dark. The two beams share a footprint and signed
tangential wavevector. Distinct patches add incoherently.

Use a right-handed bench frame in metres. For outward front unit normal
n, orthogonal unit tangent t and signed incidence θ, the incoming
directions are t sin θ ∓ n cos θ for front and rear, respectively.
Evaluate two mutually incoherent excitations (√P,γ√Q) and
(0,√Q √(1−|γ|²)), normalizing to total input before calling filmports.
Recover watts by multiplying output fractions by P+Q. For outgoing
front and rear powers L,R and integrated layer dissipation H, momentum
balance on the whole film gives

    F = [n cos θ (Q − P − L + R) + t sin θ H] / c

Use integrated H directly for shear to avoid subtracting large fluxes.
The signed normal force can suffer cancellation. Inspect outgoing_W,
layer_W and the sum of absolute mode balance residuals in samples.
Balance does not certify the direction near zero. Supply run from
os_photonics.session() for repeated solves.

The heat and force blocks share source, frame and points_m. Apply
operation power and force separately on the same receiving triangles
with the returned target_normals and a chosen max_angle_deg. Check
coverage, ambiguous projections, power, force and moment before use.
The entire stack is collapsed to one surface. This assumes local
thermalization, negligible walkoff and thickness relative to the
mechanical lever arm, specular propagation and no lateral coupling.
No per-layer forces, intrinsic optical torque or finite-spot diffraction.

Run `python tests/film_loads.py` after installing Photonics for a
single-slab geometric series and complex covariance check. For exchange,
install [OS Physics c02eef56](https://github.com/JunLin615/os-physics/tree/c02eef56d1c519d8b876d8063dbd834e85165fa2)
in the same environment and run `python examples/film_loads.py`.
Two synthetic spots at x=±1 mm have opposite γ. For γ at +1 mm equal
to i, −i, 0 and i/2, all three receiving nodes retain 0.26245319 W
each. Net force stays +1.31317 nN along x. Moments about y at the
origin are −5.61066, +5.61066, 0 and −2.80533 pN m. Neither total
heating nor resultant force identifies the moment.

两侧均为真空，按前表面至后表面排列各向同性膜层。固定切向电场基，
时间约定 exp(−iωt)，相位分别参考两个最外界面。前后入射功率 P、Q
均为光斑积分瓦数。gamma 为前侧振幅共轭乘后侧振幅的归一化平均值，
用实部和虚部给定，模不超过一。单侧照明可填零。两束光重合且切向
波矢相同，不同光斑之间互不相干。右手 bench 坐标用米，normal 为
前侧外法向，tangent 为与之正交的单位切向，角度带符号。

将两个互不相干的激励分别送入双端口求解，按总功率恢复瓦数。
由逐层耗散 H 求切向力，由入射及前后出射功率 L、R 求法向力。
接近相消时能量闭合不足以证明法向力方向。热源与力共用位置和来源，
在同一三角网格按目标法向映射，分别核对覆盖、重叠、功率、合力及
力矩。假设全部吸收就地转热，膜厚与横向偏移相对力臂可忽略。
不解析分层受力、内禀光学力矩或光斑衍射。上例为合成对照，各节点
热源与合力均相同，改变相干度却能使绕 y 轴的力矩过零反号。

## Heat-conditioned moment / 给定热载荷范围的力矩

```python
from os_photonics import session
from os_photonics.film_window import film_window
spot = {k:v for k,v in patch.items() if k != "gamma"}  # patch above
with session() as run:
    report = film_window(source="synthetic heat window", patches=[spot],
                         axis=[0,1,0], origin_m=[0,0,0], degree=[.75,1],
                         phase_deg=[-150,150], heat_W=[.48,.52], run=run)
if report["status"] == "computed":
    for key in ("minimum","maximum","nearest_zero"):
        sample = report[key]
        print(key, sample["moment_Nm"], sample["heat_W"], sample["heat_violation_W"])
```

Keep each incoming power fixed. Omit gamma from the patches. Their
common coherence has modulus in degree and argument in phase_deg.
Specify ordered bounds, initial angle within ±360° and span at most
360°. Use [320,400] for a sector crossing 360°. A patch can add its own
known phase_offset_deg within ±360° (default 0). Patches share this
control without interfering spatially. Pass an optional interval
heat_W for the sum of layer losses across all patches. Its limits
are model inputs. A measured reading would require a separate account
of calibration, simultaneous exposure and conversion to heat.

Both total heat and the signed component of Σ(point−origin)×force
along the supplied bench unit axis are affine functions a+b x+c y of
the shared coherence x+i y. Evaluate zero and ±1, ±i to recover each
[a,b,c] form. A heat interval clips the annular sector between two
lines. Enumerate arc and ray endpoints, stationary points on circular
arcs, and intersections of heat limits with the arcs and rays. The
objective is linear along each straight segment. For the smallest
absolute moment also intersect its zero line with every boundary.
This matters because the remaining region can be disconnected.

Unconditioned heat limits cover the requested sector. A disjoint
interval gives incompatible, with unresolved near numerical ambiguity.
For computed extrema inspect the directly replayed loads, heat and
moment residuals against the forms and any heat_violation_W outside
the original band. A boundary intersection uses the requested heat
as its target. The numerical consistency check uses 64 machine
epsilons times incident watts, scaled by twice the largest arm over
c for torque. This is a floating point diagnostic. It does not bound
solver or calibration errors, especially at tangencies, nearly
parallel constraints or vanishing modulation. No engineering pass
criterion is applied.

In this synthetic example the signed extrema are ±2.735906 pN m.
The closest magnitude is 1.898149 pN m at degree 0.75. The replay
exceeds 0.52 W by about 1.1×10⁻¹⁶ W on one platform. Lowering the
degree floor to zero admits zero torque. Run
`python tests/film_window.py` for the independent single-slab control
and `python examples/film_loads.py` for nodal replay with the same
pinned Physics checkout. Two symmetric spots with equal phases have
zero net moment even when both individually allow nonzero moments.

每个光斑两侧功率固定，删去 gamma，改用公共相干度模长区间 degree
和展开的相位角区间 phase_deg。起始角在 ±360° 内，跨度不超过一周。
每个光斑可附加已知相位偏移 phase_offset_deg，默认零。各光斑局部
相干度由同一控制量决定，光斑之间仍无空间干涉。heat_W 可选，
限制所有膜层的总耗散功率。若采用实测读数，需另计同步、校准和
热转换误差。

指定单位轴和力矩参考点。热功率和轴向力矩均为公共相干度实虚部的
仿射函数。用热功率上下限截取环扇形，检查圆弧驻点、端点和边界
交点。另求零力矩直线与各边界的交点，以免漏掉可达域内的零。
环扇形截取后可能分成两块。示例中力矩正负均可达，最小绝对值仍有
1.898149 pN m。只有放宽相干度下限后，本例才允许零力矩。

不相交返回 incompatible，数值难以分辨时可能返回 unresolved。
computed 给出各极值直接重算的成对点热源和点力。查看重算残差和
超出原热功率窗口的 heat_violation_W。最近零的边界解曾超出上限
约 1.1×10⁻¹⁶ W。浮点一致性检查不构成物理误差界或工程合格判定。

Use [film_probe](film_probe.md) to compare thermal, force and joint reflected paths.
用[面形联算](film_probe.md)比较热、力及联合载荷下的反射光程。

For resolved spatial densities use [finite patch exchange](patch_loads.md).
已知空间密度时可用[有限光斑交换](patch_loads.md)。
