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
